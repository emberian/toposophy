//! Input-preserving reversible SSA circuits. One clock tick issues one elementary
//! bit gate. Carrier exchanges cost three ticks per bit. Word wiring is free.
use petgraph::graph::{DiGraph, NodeIndex};
use petgraph::visit::EdgeRef;
use petgraph::Direction::Incoming;

pub type Wire = NodeIndex;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Op {
    Input,
    Const(u64),
    Xor,
    And,
    Or,
    Not,
    Rotr32(u32),
    Shr32(u32),
    AddMod32,
    Mul8x8To16,
    SignExtend16,
    Add16,
    Mux,
    EqZero,
}

#[derive(Clone, Copy, Debug)]
pub struct Node {
    pub op: Op,
    pub bits: usize,
}

/// Append-only construction makes insertion order a topological order. Edge
/// weights are operand positions (including repeated uses of the same wire).
#[derive(Default, Clone)]
pub struct CircuitDag {
    graph: DiGraph<Node, usize>,
    outputs: Vec<Wire>,
}

fn mask(w: usize) -> u64 {
    u64::MAX >> (64 - w)
}

impl CircuitDag {
    pub fn graph(&self) -> &DiGraph<Node, usize> {
        &self.graph
    }
    pub fn outputs(&self) -> &[Wire] {
        &self.outputs
    }
    pub fn node(&mut self, op: Op, bits: usize, args: &[Wire]) -> Wire {
        use Op::*;
        assert!([1, 8, 16, 32, 64].contains(&bits));
        let widths: Vec<_> = args.iter().map(|&a| self.graph[a].bits).collect();
        assert!(
            match op {
                Input | Const(_) => widths.is_empty(),
                Xor | And | Or => widths == [bits, bits],
                Not => widths == [bits],
                Rotr32(r) | Shr32(r) => bits == 32 && widths == [32] && r < 32,
                AddMod32 => bits == 32 && widths == [32, 32],
                Add16 => bits == 16 && widths == [16, 16],
                Mul8x8To16 => bits == 16 && widths == [8, 8],
                SignExtend16 => bits == 32 && widths == [16],
                Mux => widths == [1, bits, bits],
                EqZero => bits == 1 && widths.len() == 1,
            },
            "operand widths {widths:?} for {op:?} -> {bits}"
        );
        let id = self.graph.add_node(Node { op, bits });
        for (k, &a) in args.iter().enumerate() {
            self.graph.add_edge(a, id, k);
        }
        id
    }
    pub fn set_outputs(&mut self, outputs: &[Wire]) {
        assert!(outputs.iter().all(|&o| self.graph.node_weight(o).is_some()));
        self.outputs = outputs.to_vec();
    }
    fn args(&self, i: Wire) -> Vec<usize> {
        let mut a: Vec<_> = self
            .graph
            .edges_directed(i, Incoming)
            .map(|e| (*e.weight(), e.source().index()))
            .collect();
        a.sort_unstable();
        a.into_iter().map(|(_, i)| i).collect()
    }
    pub fn evaluate(&self, inputs: &[u64]) -> Reference {
        use Op::*;
        let mut v = Vec::<u64>::new();
        let mut inputs = inputs.iter();
        let mut useful_ops = 0;
        let mut overwritten_bits = 0;
        for i in self.graph.node_indices() {
            let Node { op, bits } = self.graph[i];
            let args = self.args(i);
            let a = |k: usize| v[args[k]];
            let y = match op {
                Input => *inputs.next().expect("missing input"),
                Const(x) => x,
                Xor => a(0) ^ a(1),
                And => a(0) & a(1),
                Or => a(0) | a(1),
                Not => !a(0),
                Rotr32(k) => (a(0) as u32).rotate_right(k) as u64,
                Shr32(k) => a(0) >> k,
                AddMod32 | Add16 => a(0).wrapping_add(a(1)),
                Mul8x8To16 => ((a(0) as i8 as i16) * (a(1) as i8 as i16)) as u64,
                SignExtend16 => a(0) as i16 as i32 as u64,
                Mux => {
                    if a(0) != 0 {
                        a(1)
                    } else {
                        a(2)
                    }
                }
                EqZero => u64::from(a(0) == 0),
            };
            if !matches!(op, Input | Const(_)) {
                useful_ops += 1;
                overwritten_bits += bits;
            }
            v.push(y & mask(bits));
        }
        assert!(inputs.next().is_none(), "extra inputs");
        Reference {
            outputs: self.outputs.iter().map(|x| v[x.index()]).collect(),
            useful_ops,
            overwritten_bits,
        }
    }
}

pub struct Reference {
    pub outputs: Vec<u64>,
    pub useful_ops: usize,
    /// Width of useful destination writes on a conventional overwriting ALU.
    /// SSA names are immutable; this counts traffic, not information entropy.
    pub overwritten_bits: usize,
}

#[derive(Clone, Debug)]
pub enum Gate {
    X(usize),
    Cnot(usize, usize),
    Toffoli(usize, usize, usize),
    Fredkin(usize, usize, usize),
    ConveyorSwapBit(usize, usize),
    ConveyorSwapWord(Vec<usize>, usize),
}

impl Gate {
    fn cycles(&self) -> usize {
        match self {
            Self::ConveyorSwapBit(..) => 3,
            Self::ConveyorSwapWord(w, _) => 3 * w.len(),
            _ => 1,
        }
    }
    fn tick(&self, bits: &mut [u8], tape: &mut [u8], cycle: usize) {
        let swap_pulse = |reg: &mut u8, carrier: &mut u8| {
            if cycle % 3 == 1 {
                *reg ^= *carrier;
            } else {
                *carrier ^= *reg;
            }
        };
        match *self {
            Self::X(a) => bits[a] ^= 1,
            Self::Cnot(a, b) => bits[b] ^= bits[a],
            Self::Toffoli(a, b, c) => bits[c] ^= bits[a] & bits[b],
            Self::Fredkin(c, a, b) => {
                if bits[c] != 0 {
                    bits.swap(a, b)
                }
            }
            Self::ConveyorSwapBit(a, t) => swap_pulse(&mut bits[a], &mut tape[t]),
            Self::ConveyorSwapWord(ref w, t) => {
                let i = cycle / 3;
                swap_pulse(&mut bits[w[i]], &mut tape[t + i]);
            }
        }
    }
}

fn xor(g: &mut Vec<Gate>, a: &[usize], b: &[usize]) {
    assert_eq!(a.len(), b.len());
    for (&x, &y) in a.iter().zip(b) {
        g.push(Gate::Cnot(x, y));
    }
}

fn cc(g: &mut Vec<Gate>, a: usize, b: usize, d: usize) {
    if a == b {
        g.push(Gate::Cnot(a, d));
    } else {
        g.push(Gate::Toffoli(a, b, d));
    }
}

/// Cuccaro MAJ/UMA, modulo 2^n. The high carry is discarded by omitting
/// its calculation. A single clean carry and the temporarily changed addend
/// are restored. Subtraction reverses this same gate list.
fn add(g: &mut Vec<Gate>, a: &[usize], b: &[usize], carry: usize, subtract: bool) {
    let start = g.len();
    let n = a.len();
    assert_eq!(n, b.len());
    let prev = |i: usize| if i == 0 { carry } else { a[i - 1] };
    for i in 0..n - 1 {
        g.extend([
            Gate::Cnot(a[i], b[i]),
            Gate::Cnot(a[i], prev(i)),
            Gate::Toffoli(prev(i), b[i], a[i]),
        ]);
    }
    g.extend([
        Gate::Cnot(a[n - 1], b[n - 1]),
        Gate::Cnot(prev(n - 1), b[n - 1]),
    ]);
    for i in (0..n - 1).rev() {
        g.extend([
            Gate::Toffoli(prev(i), b[i], a[i]),
            Gate::Cnot(a[i], prev(i)),
            Gate::Cnot(prev(i), b[i]),
        ]);
    }
    if subtract {
        g[start..].reverse();
    }
}

fn scratch(op: Op, aw: usize) -> usize {
    match op {
        Op::Mul8x8To16 => 17,
        Op::AddMod32 | Op::Add16 => 1,
        Op::EqZero => aw.saturating_sub(2),
        _ => 0,
    }
}

fn lower(op: Op, args: &[&[usize]], d: &[usize], s: &[usize], g: &mut Vec<Gate>) {
    use Op::*;
    let n = d.len();
    match op {
        Input => unreachable!(),
        Const(x) => {
            for (i, &y) in d.iter().enumerate() {
                if x >> i & 1 != 0 {
                    g.push(Gate::X(y));
                }
            }
        }
        Not | Xor | And | Or => {
            for (i, &y) in d.iter().enumerate() {
                let a = args[0][i];
                match op {
                    Not => g.extend([Gate::X(y), Gate::Cnot(a, y)]),
                    Xor => g.extend([Gate::Cnot(a, y), Gate::Cnot(args[1][i], y)]),
                    And => cc(g, a, args[1][i], y),
                    Or => {
                        let b = args[1][i];
                        g.extend([Gate::Cnot(a, y), Gate::Cnot(b, y)]);
                        cc(g, a, b, y);
                    }
                    _ => unreachable!(),
                }
            }
        }
        Rotr32(r) | Shr32(r) => {
            for (i, &y) in d.iter().enumerate() {
                let j = i + r as usize;
                if j < 32 || matches!(op, Rotr32(_)) {
                    g.push(Gate::Cnot(args[0][j % 32], y));
                }
            }
        }
        AddMod32 | Add16 => {
            xor(g, args[0], d);
            add(g, args[1], d, s[0], false);
        }
        SignExtend16 => {
            for (i, &y) in d.iter().enumerate() {
                g.push(Gate::Cnot(args[0][i.min(15)], y));
            }
        }
        Mul8x8To16 => {
            for j in 0..8 {
                let row = &s[..16 - j];
                let start = g.len();
                for (i, &r) in row.iter().enumerate() {
                    cc(g, args[0][i.min(7)], args[1][j], r);
                }
                let end = g.len();
                add(g, row, &d[j..], s[16], j == 7);
                for k in (start..end).rev() {
                    g.push(g[k].clone());
                }
            }
        }
        Mux => {
            for (i, &y) in d.iter().enumerate() {
                let (c, a, b) = (args[0][0], args[1][i], args[2][i]);
                if a == b {
                    g.push(Gate::Cnot(a, y));
                } else if c == a || c == b {
                    g.push(Gate::Cnot(b, y));
                    cc(g, c, a, y);
                    cc(g, c, b, y);
                } else {
                    g.extend([
                        Gate::Fredkin(c, a, b),
                        Gate::Cnot(b, y),
                        Gate::Fredkin(c, a, b),
                    ]);
                }
            }
        }
        EqZero => {
            let a = args[0];
            for &x in a {
                g.push(Gate::X(x));
            }
            if a.len() == 1 {
                g.push(Gate::Cnot(a[0], d[0]));
            } else {
                let start = g.len();
                let mut p = a[0];
                for (&x, &r) in a[1..a.len() - 1].iter().zip(s) {
                    cc(g, p, x, r);
                    p = r;
                }
                let end = g.len();
                cc(g, p, a[a.len() - 1], d[0]);
                for k in (start..end).rev() {
                    g.push(g[k].clone());
                }
            }
            for &x in a {
                g.push(Gate::X(x));
            }
        }
    }
    debug_assert!(n > 0);
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Scheduler {
    Bennett { arity: usize },
    Greedy { export_cycles_per_bit: usize },
}

#[derive(Clone, Copy, Debug)]
enum Step {
    Place(usize),
    Remove(usize),
    Spill(usize),
    Copy(usize, usize),
}
impl Step {
    fn inverse_toggle(self) -> Self {
        match self {
            Self::Place(i) => Self::Remove(i),
            Self::Remove(i) => Self::Place(i),
            _ => unreachable!(),
        }
    }
    fn node(self) -> usize {
        match self {
            Self::Place(i) | Self::Remove(i) | Self::Spill(i) | Self::Copy(i, _) => i,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Measurement {
    pub workspace_bits: usize,
    pub peak_bits: usize,
    pub useful_ops: usize,
    pub gate_cycles: usize,
    pub exported_bits: usize,
}
impl Measurement {
    pub fn gates_per_op(self) -> f64 {
        self.gate_cycles as f64 / self.useful_ops as f64
    }
    pub fn bits_per_op(self) -> f64 {
        self.exported_bits as f64 / self.useful_ops as f64
    }
}

pub struct Compiler<'a> {
    dag: &'a CircuitDag,
    args: Vec<Vec<usize>>,
    last: Vec<usize>,
    cost: Vec<usize>,
    width: Vec<usize>,
    dominated: Vec<usize>,
    scratch: usize,
    output_at: Vec<Vec<usize>>,
    useful: usize,
    pub minimum_bits: usize,
    pub full_history_bits: usize,
}
impl<'a> Compiler<'a> {
    pub fn new(dag: &'a CircuitDag) -> Self {
        let nodes = dag.graph.node_count();
        let args: Vec<_> = dag.graph.node_indices().map(|i| dag.args(i)).collect();
        let mut last: Vec<_> = (0..nodes).collect();
        let mut width = Vec::new();
        let mut cost = Vec::new();
        let mut max_scratch = 0;
        let mut useful = 0;
        let mut deaths = vec![0; nodes];
        for (i, a) in args.iter().enumerate() {
            for &p in a {
                last[p] = i;
            }
        }
        for i in dag.graph.node_indices() {
            let Node { op, bits } = dag.graph[i];
            let a = &args[i.index()];
            let aw = a.first().map_or(0, |&p| dag.graph[Wire::new(p)].bits);
            let ns = scratch(op, aw);
            max_scratch = max_scratch.max(ns);
            let mut g = Vec::new();
            if op != Op::Input {
                // Isomorphic operand aliases must also alias in the cost template.
                let operands: Vec<Vec<_>> = a
                    .iter()
                    .map(|&p| {
                        (0..dag.graph[Wire::new(p)].bits)
                            .map(|k| p * 64 + k)
                            .collect()
                    })
                    .collect();
                let refs: Vec<_> = operands.iter().map(Vec::as_slice).collect();
                let d: Vec<_> = (nodes * 64..nodes * 64 + bits).collect();
                let s: Vec<_> = (nodes * 64 + bits..nodes * 64 + bits + ns).collect();
                lower(op, &refs, &d, &s, &mut g);
            }
            let w = if op == Op::Input { 0 } else { bits };
            width.push(w);
            cost.push(g.len());
            deaths[last[i.index()]] += w;
            useful += usize::from(!matches!(op, Op::Input | Op::Const(_)));
        }
        let mut live = 0;
        let mut peak = 0;
        for i in 0..nodes {
            live += width[i];
            peak = peak.max(live);
            live -= deaths[i];
        }
        let mut output_at = vec![vec![]; nodes];
        for (j, o) in dag.outputs.iter().enumerate() {
            output_at[o.index()].push(j);
        }
        // A virtual entry reaches inputs and constants. Accumulate the size of
        // each immediate-dominator subtree in reverse topological order.
        let mut rooted = dag.graph.map(|_, _| (), |_, _| ());
        let root = rooted.add_node(());
        for i in dag.graph.node_indices() {
            if args[i.index()].is_empty() {
                rooted.add_edge(root, i, ());
            }
        }
        let dom = petgraph::algo::dominators::simple_fast(&rooted, root);
        let mut dominated = vec![1; nodes + 1];
        for i in dag.graph.node_indices().rev() {
            let parent = dom.immediate_dominator(i).unwrap();
            dominated[parent.index()] += dominated[i.index()];
        }
        Self {
            dag,
            args,
            last,
            cost,
            dominated,
            minimum_bits: peak + max_scratch,
            full_history_bits: width.iter().sum::<usize>() + max_scratch,
            width,
            scratch: max_scratch,
            output_at,
            useful,
        }
    }
    fn history(&self, lo: usize, hi: usize) -> Vec<Step> {
        let mut seq = Vec::new();
        for i in lo..hi {
            if self.width[i] > 0 {
                seq.push(Step::Place(i));
            }
        }
        for i in (lo..hi).rev() {
            if self.width[i] > 0 && self.last[i] < hi {
                seq.push(Step::Remove(i));
            }
        }
        seq
    }
    fn checkpoint(&self, lo: usize, hi: usize, k: usize) -> Block {
        let flat = self.history(lo, hi);
        let mut children = vec![];
        let mut recursive = vec![];
        if hi - lo > 4 {
            let size = (hi - lo).div_ceil(k);
            for start in (lo..hi).step_by(size) {
                let b = self.checkpoint(start, (start + size).min(hi), k);
                recursive.extend_from_slice(&b.clean);
                children.push(b);
            }
            for b in children.iter().rev().skip(1) {
                for &step in b.clean.iter().rev() {
                    if self.last[step.node()] < hi {
                        recursive.push(step.inverse_toggle());
                    }
                }
            }
        }
        let peak = |seq: &[Step]| {
            let mut live = 0usize;
            let mut peak = 0;
            for &step in seq {
                match step {
                    Step::Place(i) => {
                        live += self.width[i];
                        peak = peak.max(live);
                    }
                    Step::Remove(i) => live -= self.width[i],
                    _ => unreachable!(),
                }
            }
            peak
        };
        let flat_peak = peak(&flat);
        let rec_peak = peak(&recursive);
        let (clean, clean_peak) = if !children.is_empty() && rec_peak < flat_peak {
            (recursive, rec_peak)
        } else {
            (flat.clone(), flat_peak)
        };
        Block {
            lo,
            hi,
            flat,
            flat_peak,
            clean,
            clean_peak,
            children,
        }
    }
    pub fn scheduler(&self, strategy: Scheduler) -> Prepared<'_, 'a> {
        let tree = match strategy {
            Scheduler::Bennett { arity } => {
                assert!(arity >= 2);
                Some(self.checkpoint(0, self.width.len(), arity))
            }
            _ => None,
        };
        Prepared {
            c: self,
            strategy,
            tree,
        }
    }
}

struct Block {
    lo: usize,
    hi: usize,
    flat: Vec<Step>,
    flat_peak: usize,
    clean: Vec<Step>,
    clean_peak: usize,
    children: Vec<Block>,
}
pub struct Prepared<'p, 'a> {
    c: &'p Compiler<'a>,
    strategy: Scheduler,
    tree: Option<Block>,
}

struct Planner<'p, 'a> {
    c: &'p Compiler<'a>,
    budget: usize,
    used: usize,
    peak: usize,
    live: Vec<bool>,
    copied: Vec<bool>,
    steps: Vec<Step>,
    cycles: usize,
    export: usize,
}
impl Planner<'_, '_> {
    fn copy(&mut self, i: usize) {
        if !self.copied[i] {
            self.copied[i] = true;
            for &j in &self.c.output_at[i] {
                self.steps.push(Step::Copy(i, j));
                self.cycles += self.c.dag.graph[Wire::new(i)].bits;
            }
        }
    }
    fn emit(&mut self, step: Step) {
        let i = step.node();
        let w = self.c.width[i];
        match step {
            Step::Place(_) | Step::Remove(_) => {
                debug_assert!(self.c.args[i].iter().all(|&p| self.live[p]));
                self.cycles += self.c.cost[i];
                if matches!(step, Step::Place(_)) {
                    assert!(!self.live[i]);
                    self.used += w;
                    self.peak = self.peak.max(self.used);
                } else {
                    assert!(self.live[i]);
                    self.used -= w;
                }
                self.live[i] = !self.live[i];
            }
            Step::Spill(_) => {
                assert!(self.live[i]);
                self.used -= w;
                self.live[i] = false;
                self.export += w;
                self.cycles += 3 * w;
            }
            Step::Copy(..) => unreachable!(),
        }
        assert!(self.used <= self.budget);
        self.steps.push(step);
        if matches!(step, Step::Place(_)) {
            self.copy(i);
        }
    }
    /// Topologically ordered unique missing ancestors. Shared cone roots are
    /// paid for once. Stop exploring once the gate-price ceiling is exceeded.
    fn cone(&self, i: usize, limit: usize) -> Option<Vec<usize>> {
        fn collect(
            p: &Planner<'_, '_>,
            i: usize,
            seen: &mut std::collections::BTreeSet<usize>,
            cost: &mut usize,
            limit: usize,
        ) -> bool {
            if p.live[i] || !seen.insert(i) {
                return true;
            }
            *cost += 2 * p.c.cost[i];
            *cost <= limit
                && p.c.args[i]
                    .iter()
                    .all(|&j| collect(p, j, seen, cost, limit))
        }
        let mut v = std::collections::BTreeSet::new();
        let mut cost = self.c.cost[i];
        if cost > limit {
            return None;
        }
        if self.c.args[i]
            .iter()
            .all(|&j| collect(self, j, &mut v, &mut cost, limit))
            && self.used + v.iter().map(|&j| self.c.width[j]).sum::<usize>() <= self.budget
        {
            Some(v.into_iter().collect())
        } else {
            None
        }
    }
    fn clear(&mut self, i: usize, cone: &[usize]) {
        for &j in cone {
            self.emit(Step::Place(j));
        }
        self.emit(Step::Remove(i));
        for &j in cone.iter().rev() {
            self.emit(Step::Remove(j));
        }
    }
    fn expired(&self, i: usize, cursor: usize) -> bool {
        self.live[i] && self.c.width[i] > 0 && self.c.last[i] < cursor
    }
    fn room(&mut self, needed: usize, cursor: usize, price: usize) {
        while self.used + needed > self.budget {
            let mut victim = None;
            // Prefer a cheap legal removal. Otherwise export the most costly
            // checkpoint per released bit, with deterministic node-order ties.
            let mut worst = (0, 0);
            for i in (0..cursor).rev().filter(|&i| self.expired(i, cursor)) {
                if let Some(cone) = self.cone(i, price.saturating_mul(self.c.width[i])) {
                    victim = Some((i, Some(cone)));
                    break;
                }
                let mut seen = std::collections::BTreeSet::new();
                let mut stack = self.c.args[i].clone();
                let mut cost = self.c.cost[i];
                while let Some(j) = stack.pop() {
                    if !self.live[j] && seen.insert(j) {
                        cost += 2 * self.c.cost[j];
                        stack.extend(&self.c.args[j]);
                    }
                }
                let score = (cost * 64 / self.c.width[i], self.c.dominated[i]);
                if victim.is_none() || score > worst {
                    worst = score;
                    victim = Some((i, None));
                }
            }
            let (i, cone) = victim.expect("budget below forward live cut");
            if let Some(path) = cone {
                self.clear(i, &path);
            } else {
                self.emit(Step::Spill(i));
            }
        }
    }
    fn bennett(&mut self, b: &Block) {
        if self.used + b.flat_peak <= self.budget {
            for &s in &b.flat {
                self.emit(s);
            }
            return;
        }
        if self.used + b.clean_peak <= self.budget {
            for &s in &b.clean {
                self.emit(s);
            }
            return;
        }
        if !b.children.is_empty() {
            for child in &b.children {
                self.bennett(child);
            }
        } else {
            for i in b.lo..b.hi {
                if self.c.width[i] > 0 {
                    self.room(self.c.width[i], i, 3);
                    self.emit(Step::Place(i));
                }
            }
        }
    }
    fn greedy(&mut self, price: usize) {
        for i in 0..self.c.width.len() {
            if self.c.width[i] == 0 {
                continue;
            }
            self.room(self.c.width[i], i, price);
            self.emit(Step::Place(i));
            // Reference count reaches zero at the last consumer in this order.
            for j in std::iter::once(i).chain(self.c.args[i].iter().copied()) {
                if self.expired(j, i + 1) {
                    if let Some(cone) = self.cone(j, price.saturating_mul(self.c.width[j])) {
                        self.clear(j, &cone);
                    }
                }
            }
        }
    }
}

impl Prepared<'_, '_> {
    fn plan(&self, budget: usize) -> (Measurement, Vec<Step>) {
        let c = self.c;
        assert!(budget >= c.minimum_bits);
        let mut p = Planner {
            c,
            budget: budget - c.scratch,
            used: 0,
            peak: 0,
            live: c.width.iter().map(|&w| w == 0).collect(),
            copied: vec![false; c.width.len()],
            steps: vec![],
            cycles: 0,
            export: 0,
        };
        for i in 0..c.width.len() {
            if c.width[i] == 0 {
                p.copy(i);
            }
        }
        if let Some(tree) = &self.tree {
            p.bennett(tree);
        } else if budget >= c.full_history_bits {
            for s in c.history(0, c.width.len()) {
                p.emit(s);
            }
        } else if let Scheduler::Greedy {
            export_cycles_per_bit,
        } = self.strategy
        {
            p.greedy(export_cycles_per_bit);
        }
        for i in (0..c.width.len()).rev() {
            if p.live[i] && c.width[i] > 0 {
                let price = match self.strategy {
                    Scheduler::Greedy {
                        export_cycles_per_bit,
                    } => export_cycles_per_bit,
                    _ => 3,
                };
                if c.args[i].iter().all(|&j| p.live[j]) {
                    p.emit(Step::Remove(i));
                } else if let Some(cone) = p.cone(i, price.saturating_mul(c.width[i])) {
                    p.clear(i, &cone);
                } else {
                    p.emit(Step::Spill(i));
                }
            }
        }
        (
            Measurement {
                workspace_bits: budget,
                peak_bits: p.peak + c.scratch,
                useful_ops: c.useful,
                gate_cycles: p.cycles,
                exported_bits: p.export,
            },
            p.steps,
        )
    }
    pub fn measure(&self, budget: usize) -> Measurement {
        self.plan(budget).0
    }
    /// Every integer budget between these breakpoints has the same schedule.
    /// Widths are multiples of their GCD and the fixed scratch bank is reserved.
    pub fn curve(&self) -> Vec<Measurement> {
        fn gcd(a: usize, b: usize) -> usize {
            if b == 0 {
                a
            } else {
                gcd(b, a % b)
            }
        }
        let stride = self.c.width.iter().copied().fold(0, gcd).max(1);
        let mut points = vec![];
        for b in (self.c.minimum_bits..=self.c.full_history_bits).step_by(stride) {
            let m = self.measure(b);
            if points.last().is_none_or(|p: &Measurement| {
                (p.gate_cycles, p.exported_bits, p.peak_bits)
                    != (m.gate_cycles, m.exported_bits, m.peak_bits)
            }) {
                points.push(m);
            }
        }
        points
    }
    pub fn compile(&self, budget: usize) -> Program {
        let (stats, steps) = self.plan(budget);
        let c = self.c;
        let mut prog = Program::empty(c.dag, budget, stats);
        let s: Vec<_> = (prog.workspace_start..prog.workspace_start + c.scratch).collect();
        let mut free: Vec<_> = (prog.workspace_start + c.scratch..prog.nbits)
            .rev()
            .collect();
        let mut loc = vec![vec![]; c.width.len()];
        let mut inputs = prog.inputs.iter();
        for (i, &w) in c.width.iter().enumerate() {
            if w == 0 {
                loc[i] = inputs.next().unwrap().clone();
            }
        }
        let mut tape = 0;
        for step in steps {
            let i = step.node();
            let node = c.dag.graph[Wire::new(i)];
            match step {
                Step::Copy(_, j) => xor(&mut prog.gates, &loc[i], &prog.outputs[j]),
                Step::Spill(_) => {
                    let w = loc[i].len();
                    prog.gates.push(if w == 1 {
                        Gate::ConveyorSwapBit(loc[i][0], tape)
                    } else {
                        Gate::ConveyorSwapWord(loc[i].clone(), tape)
                    });
                    tape += w;
                    free.append(&mut loc[i]);
                }
                Step::Place(_) | Step::Remove(_) => {
                    if matches!(step, Step::Place(_)) {
                        loc[i] = (0..node.bits).map(|_| free.pop().unwrap()).collect();
                    }
                    let a: Vec<_> = c.args[i].iter().map(|&p| loc[p].as_slice()).collect();
                    let start = prog.gates.len();
                    lower(node.op, &a, &loc[i], &s, &mut prog.gates);
                    if matches!(step, Step::Remove(_)) {
                        prog.gates[start..].reverse();
                        free.append(&mut loc[i]);
                    }
                }
            }
        }
        assert_eq!(tape, stats.exported_bits);
        assert_eq!(prog.cycles(), stats.gate_cycles);
        prog
    }
}

/// Physical bit addresses comprise input ports, result ports, then exactly B
/// workspace wires. The output tape is one way during forward execution.
pub struct Program {
    pub gates: Vec<Gate>,
    pub stats: Measurement,
    inputs: Vec<Vec<usize>>,
    outputs: Vec<Vec<usize>>,
    workspace_start: usize,
    nbits: usize,
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Machine {
    pub bits: Vec<u8>,
    pub carriers: Vec<u8>,
}
pub struct Tick<'a> {
    pub gate: &'a Gate,
    pub cycle: usize,
}
impl Tick<'_> {
    pub fn apply(self, m: &mut Machine) {
        self.gate.tick(&mut m.bits, &mut m.carriers, self.cycle);
    }
}
impl Program {
    fn empty(d: &CircuitDag, b: usize, stats: Measurement) -> Self {
        let mut next = 0;
        let mut alloc = |w: usize| {
            let base = next;
            next += w;
            (base..next).collect::<Vec<_>>()
        };
        let inputs = d
            .graph
            .node_indices()
            .filter(|&i| d.graph[i].op == Op::Input)
            .map(|i| alloc(d.graph[i].bits))
            .collect();
        let outputs = d.outputs.iter().map(|&i| alloc(d.graph[i].bits)).collect();
        Self {
            gates: vec![],
            stats,
            inputs,
            outputs,
            workspace_start: next,
            nbits: next + b,
        }
    }
    pub fn initial(&self, inputs: &[u64]) -> Machine {
        assert_eq!(inputs.len(), self.inputs.len());
        let mut bits = vec![0; self.nbits];
        for (a, &v) in self.inputs.iter().zip(inputs) {
            for (k, &w) in a.iter().enumerate() {
                bits[w] = ((v >> k) & 1) as u8;
            }
        }
        Machine {
            bits,
            carriers: vec![0; self.stats.exported_bits],
        }
    }
    /// Front-end wiring for independent incoming triples. The logical tape
    /// lane and both syndrome lanes remain available for a microscopic inverse.
    pub fn scrub_intake(&self, m: &mut Machine, syndromes: &mut [[u8; 2]], inverse: bool) {
        assert_eq!(syndromes.len(), m.carriers.len());
        for (a, s) in m.carriers.iter_mut().zip(syndromes) {
            let mut triple = [*a, s[0], s[1]];
            let mut gates = scrub_three();
            if inverse {
                gates.reverse();
            }
            for g in gates {
                g.tick(&mut triple, &mut [], 0);
            }
            *a = triple[0];
            *s = [triple[1], triple[2]];
        }
    }
    /// Each item issues exactly one elementary pulse, including the three
    /// separate CNOTs of a carrier exchange. Reverse iteration inverts time.
    pub fn ticks(&self) -> impl DoubleEndedIterator<Item = Tick<'_>> {
        self.gates
            .iter()
            .flat_map(|gate| (0..gate.cycles()).map(move |cycle| Tick { gate, cycle }))
    }
    pub fn forward(&self, m: &mut Machine) {
        for t in self.ticks() {
            t.apply(m);
        }
    }
    pub fn backward(&self, m: &mut Machine) {
        for t in self.ticks().rev() {
            t.apply(m);
        }
    }
    pub fn results(&self, m: &Machine) -> Vec<u64> {
        self.outputs
            .iter()
            .map(|a| {
                a.iter()
                    .enumerate()
                    .map(|(k, &w)| (m.bits[w] as u64) << k)
                    .sum()
            })
            .collect()
    }
    pub fn workspace_clean(&self, m: &Machine) -> bool {
        m.bits[self.workspace_start..].iter().all(|&b| b == 0)
    }
    pub fn cycles(&self) -> usize {
        self.gates.iter().map(Gate::cycles).sum()
    }
}

const K: [u32; 64] = [
    0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
    0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
    0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
    0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
    0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
    0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
    0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
    0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2,
];

fn sha_mix(d: &mut CircuitDag, x: Wire, r: [u32; 3], shift: bool) -> Wire {
    let [a, b, c] = std::array::from_fn(|i| {
        d.node(
            if i == 2 && shift {
                Op::Shr32(r[i])
            } else {
                Op::Rotr32(r[i])
            },
            32,
            &[x],
        )
    });
    let q = d.node(Op::Xor, 32, &[a, b]);
    d.node(Op::Xor, 32, &[q, c])
}

/// Eight input chaining words then sixteen block words, both in FIPS word
/// order. Includes the eight feed-forward additions, also for truncated runs.
pub fn sha256_compression_steps(rounds: usize) -> CircuitDag {
    use Op::*;
    assert!((1..=64).contains(&rounds));
    let mut d = CircuitDag::default();
    let iv: [Wire; 8] = std::array::from_fn(|_| d.node(Input, 32, &[]));
    let mut w: Vec<_> = (0..16).map(|_| d.node(Input, 32, &[])).collect();
    let mut state = iv;
    for t in 0..rounds {
        if t >= 16 {
            let x = sha_mix(&mut d, w[t - 15], [7, 18, 3], true);
            let y = sha_mix(&mut d, w[t - 2], [17, 19, 10], true);
            let a = d.node(AddMod32, 32, &[w[t - 16], x]);
            let b = d.node(AddMod32, 32, &[w[t - 7], y]);
            w.push(d.node(AddMod32, 32, &[a, b]));
        }
        let [a, b, c, e0, e, f, g, h] = state;
        let s1 = sha_mix(&mut d, e, [6, 11, 25], false);
        let ef = d.node(And, 32, &[e, f]);
        let ne = d.node(Not, 32, &[e]);
        let ng = d.node(And, 32, &[ne, g]);
        let ch = d.node(Xor, 32, &[ef, ng]);
        let k = d.node(Const(K[t] as u64), 32, &[]);
        let mut t1 = h;
        for x in [s1, ch, k, w[t]] {
            t1 = d.node(AddMod32, 32, &[t1, x]);
        }
        let s0 = sha_mix(&mut d, a, [2, 13, 22], false);
        let ab = d.node(And, 32, &[a, b]);
        let ac = d.node(And, 32, &[a, c]);
        let bc = d.node(And, 32, &[b, c]);
        let u = d.node(Xor, 32, &[ab, ac]);
        let maj = d.node(Xor, 32, &[u, bc]);
        let t2 = d.node(AddMod32, 32, &[s0, maj]);
        state = [
            d.node(AddMod32, 32, &[t1, t2]),
            a,
            b,
            c,
            d.node(AddMod32, 32, &[e0, t1]),
            e,
            f,
            g,
        ];
    }
    let out: Vec<_> = state
        .iter()
        .zip(iv)
        .map(|(&x, h)| d.node(AddMod32, 32, &[h, x]))
        .collect();
    d.set_outputs(&out);
    d
}

fn accumulate<F: FnOnce(&mut Vec<Gate>)>(
    g: &mut Vec<Gate>,
    dst: &[usize],
    tmp: &[usize],
    carry: usize,
    fill: F,
) {
    let start = g.len();
    fill(g);
    let end = g.len();
    add(g, tmp, dst, carry, false);
    for i in (start..end).rev() {
        g.push(g[i].clone());
    }
}
fn rotations(g: &mut Vec<Gate>, a: &[usize], tmp: &[usize], r: [usize; 3], shift: bool) {
    for (j, k) in r.into_iter().enumerate() {
        for (i, &y) in tmp.iter().enumerate() {
            if j != 2 || !shift || i + k < 32 {
                g.push(Gate::Cnot(a[(i + k) % 32], y));
            }
        }
    }
}

/// Specialized reversible round. h becomes T1, d absorbs T1, h absorbs T2,
/// then the eight physical register names rotate. Each addition can be undone
/// with its controls still available. W[t-16] is likewise updated in place.
pub fn sha256_feistel(rounds: usize) -> Program {
    let dag = sha256_compression_steps(rounds);
    let budget = 33 + if rounds > 16 { 512 } else { 0 };
    let c = Compiler::new(&dag);
    let stats = Measurement {
        workspace_bits: budget,
        peak_bits: budget,
        useful_ops: c.useful,
        gate_cycles: 0,
        exported_bits: 0,
    };
    let mut p = Program::empty(&dag, budget, stats);
    let tmp: Vec<_> = (p.workspace_start..p.workspace_start + 32).collect();
    let carry = p.workspace_start + 32;
    let mut ring = p.inputs[8..].to_vec();
    let g = &mut p.gates;
    let mut schedule_spans = vec![];
    if rounds > 16 {
        let start = g.len();
        for (i, row) in ring.iter_mut().enumerate() {
            let base = carry + 1 + 32 * i;
            let copy = (base..base + 32).collect::<Vec<_>>();
            xor(g, row, &copy);
            *row = copy;
        }
        schedule_spans.push(start..g.len());
    }
    for i in 0..8 {
        xor(g, &p.inputs[i], &p.outputs[i]);
    }
    let mut state: [usize; 8] = std::array::from_fn(|i| i);
    for (t, &k) in K[..rounds].iter().enumerate() {
        let w = &ring[t % 16];
        if t >= 16 {
            let start = g.len();
            accumulate(g, w, &tmp, carry, |g| {
                rotations(g, &ring[(t - 15) % 16], &tmp, [7, 18, 3], true)
            });
            add(g, &ring[(t - 7) % 16], w, carry, false);
            accumulate(g, w, &tmp, carry, |g| {
                rotations(g, &ring[(t - 2) % 16], &tmp, [17, 19, 10], true)
            });
            schedule_spans.push(start..g.len());
        }
        let [a, b, c, d, e, f, j, h] = state.map(|i| p.outputs[i].as_slice());
        accumulate(g, h, &tmp, carry, |g| {
            rotations(g, e, &tmp, [6, 11, 25], false)
        });
        accumulate(g, h, &tmp, carry, |g| {
            for i in 0..32 {
                g.extend([
                    Gate::Cnot(j[i], tmp[i]),
                    Gate::Toffoli(e[i], j[i], tmp[i]),
                    Gate::Toffoli(e[i], f[i], tmp[i]),
                ]);
            }
        });
        accumulate(g, h, &tmp, carry, |g| {
            for (i, &w) in tmp.iter().enumerate() {
                if k >> i & 1 != 0 {
                    g.push(Gate::X(w));
                }
            }
        });
        add(g, w, h, carry, false);
        add(g, h, d, carry, false);
        accumulate(g, h, &tmp, carry, |g| {
            rotations(g, a, &tmp, [2, 13, 22], false)
        });
        accumulate(g, h, &tmp, carry, |g| {
            for i in 0..32 {
                for (x, y) in [(a, b), (a, c), (b, c)] {
                    cc(g, x[i], y[i], tmp[i]);
                }
            }
        });
        state.rotate_right(1);
    }
    for range in schedule_spans.into_iter().rev() {
        for i in range.rev() {
            g.push(g[i].clone());
        }
    }
    p.outputs = state.map(|i| p.outputs[i].clone()).to_vec();
    for i in 0..8 {
        add(g, &p.inputs[i], &p.outputs[i], carry, false);
    }
    p.stats.gate_cycles = p.cycles();
    p
}

pub fn gemm_int8_4x4() -> CircuitDag {
    let mut d = CircuitDag::default();
    let a: Vec<_> = (0..16).map(|_| d.node(Op::Input, 8, &[])).collect();
    let b: Vec<_> = (0..16).map(|_| d.node(Op::Input, 8, &[])).collect();
    let mut outputs = vec![];
    for i in 0..4 {
        for j in 0..4 {
            let terms: [Wire; 4] = std::array::from_fn(|k| {
                let p = d.node(Op::Mul8x8To16, 16, &[a[i * 4 + k], b[k * 4 + j]]);
                d.node(Op::SignExtend16, 32, &[p])
            });
            let l = d.node(Op::AddMod32, 32, &terms[..2]);
            let r = d.node(Op::AddMod32, 32, &terms[2..]);
            outputs.push(d.node(Op::AddMod32, 32, &[l, r]));
        }
    }
    d.set_outputs(&outputs);
    d
}

/// Branch on the first min(3,vars) variables in ascending mask order.
/// Inputs fix the other variables. Return (satisfiable, first satisfying mask),
/// with mask 255 for no match. Signed literals use one-based DIMACS numbering.
pub fn branching_sat_filter(vars: usize, clauses: &[[i32; 3]]) -> CircuitDag {
    assert!(
        vars > 0
            && clauses
                .iter()
                .flatten()
                .all(|x| x.unsigned_abs() > 0 && x.unsigned_abs() as usize <= vars)
    );
    let mut d = CircuitDag::default();
    let branch = vars.min(3);
    let tail: Vec<_> = (branch..vars).map(|_| d.node(Op::Input, 1, &[])).collect();
    let zero = d.node(Op::Const(0), 1, &[]);
    let one = d.node(Op::Const(1), 1, &[]);
    let invalid = d.node(Op::Const(255), 8, &[]);
    let mut level = vec![];
    for candidate in 0..1 << branch {
        let mut ok = one;
        for clause in clauses {
            let [a, b, c] = clause.map(|lit| {
                let k = lit.unsigned_abs() as usize - 1;
                let v = if k >= branch {
                    tail[k - branch]
                } else if candidate >> k & 1 == 1 {
                    one
                } else {
                    zero
                };
                if lit < 0 {
                    d.node(Op::Not, 1, &[v])
                } else {
                    v
                }
            });
            let l = d.node(Op::Or, 1, &[a, b]);
            let yes = d.node(Op::Or, 1, &[l, c]);
            ok = d.node(Op::And, 1, &[ok, yes]);
        }
        let value = d.node(Op::Const(candidate as u64), 8, &[]);
        let index = d.node(Op::Mux, 8, &[ok, value, invalid]);
        level.push((ok, index));
    }
    while level.len() > 1 {
        level = level
            .chunks_exact(2)
            .map(|v| {
                let [(a, x), (b, y)] = [v[0], v[1]];
                (d.node(Op::Or, 1, &[a, b]), d.node(Op::Mux, 8, &[a, x, y]))
            })
            .collect();
    }
    d.set_outputs(&[level[0].0, level[0].1]);
    d
}

/// Nondominated measurements across schedules, with memory as a third cost.
pub fn pareto(mut points: Vec<Measurement>) -> Vec<Measurement> {
    points.sort_by_key(|p| (p.workspace_bits, p.gate_cycles, p.exported_bits));
    let mut front: Vec<Measurement> = vec![];
    for p in points {
        if !front
            .iter()
            .any(|q| q.gate_cycles <= p.gate_cycles && q.exported_bits <= p.exported_bits)
        {
            front.push(p);
        }
    }
    front
}

/// Three-bit reversible majority compression. The two syndrome rails depart
/// on the conveyor. All three gates are self-inverse in reverse order.
pub fn scrub_three() -> [Gate; 3] {
    [Gate::Cnot(0, 1), Gate::Cnot(0, 2), Gate::Toffoli(1, 2, 0)]
}
pub fn initialization_error(temp_k: f64, gap_j: f64) -> f64 {
    assert!(temp_k > 0. && gap_j >= 0.);
    let q = (-gap_j / (crate::units::consts::KB.val * temp_k)).exp();
    q / (1. + q)
}
pub fn scrubbed_error(e: f64) -> f64 {
    assert!((0.0..=1.0).contains(&e));
    e * e * (3. - 2. * e)
}

/// Example filter shared by the measured curves. Branch variables 1..3,
/// condition on variables 4..6.
pub const FILTER_CLAUSES: [[i32; 3]; 6] = [
    [1, 2, 4],
    [-1, 3, 5],
    [-2, -3, 6],
    [1, -4, -5],
    [2, 5, -6],
    [-1, -2, -4],
];

#[cfg(test)]
mod tests {
    use super::*;
    fn verify(d: &CircuitDag, p: &Program, x: &[u64]) {
        let r = d.evaluate(x);
        assert_eq!(r.useful_ops, p.stats.useful_ops);
        let initial = p.initial(x);
        let mut m = initial.clone();
        p.forward(&mut m);
        assert_eq!(p.results(&m), r.outputs);
        assert!(p.workspace_clean(&m));
        assert_eq!(
            m.bits[..p.inputs.iter().map(Vec::len).sum()],
            initial.bits[..p.inputs.iter().map(Vec::len).sum()]
        );
        p.backward(&mut m);
        assert_eq!(m, initial);
        // A flip on every primary intake rail is corrected by its two partners.
        m.carriers.fill(1);
        let noisy = m.clone();
        let mut side = vec![[0, 0]; m.carriers.len()];
        p.scrub_intake(&mut m, &mut side, false);
        p.forward(&mut m);
        assert_eq!(p.results(&m), r.outputs);
        assert!(p.workspace_clean(&m));
        p.backward(&mut m);
        p.scrub_intake(&mut m, &mut side, true);
        assert_eq!(m, noisy);
        assert!(side.iter().all(|s| *s == [0, 0]));
        // The microscopic permutation also works off the clean-input subspace.
        for (i, b) in m.bits.iter_mut().chain(&mut m.carriers).enumerate() {
            *b = ((i * 17 + i / 3) % 7 < 3) as u8;
        }
        let dirty = m.clone();
        p.forward(&mut m);
        p.backward(&mut m);
        assert_eq!(m, dirty);
    }
    fn inputs(d: &CircuitDag, mut seed: u64) -> Vec<u64> {
        d.graph
            .node_indices()
            .filter(|&i| d.graph[i].op == Op::Input)
            .map(|_| {
                seed ^= seed << 13;
                seed ^= seed >> 7;
                seed ^= seed << 17;
                seed
            })
            .collect()
    }
    #[test]
    fn round_trip_budgets() {
        for d in [
            sha256_compression_steps(4),
            sha256_compression_steps(8),
            sha256_compression_steps(16),
            gemm_int8_4x4(),
            branching_sat_filter(6, &FILTER_CLAUSES),
        ] {
            let c = Compiler::new(&d);
            for s in [
                Scheduler::Bennett { arity: 2 },
                Scheduler::Bennett { arity: 3 },
                Scheduler::Greedy {
                    export_cycles_per_bit: 12,
                },
            ] {
                let planner = c.scheduler(s);
                for budget in [
                    c.minimum_bits,
                    (c.minimum_bits + c.full_history_bits) / 2,
                    c.full_history_bits,
                ] {
                    let p = planner.compile(budget);
                    assert!(p.stats.peak_bits <= budget);
                    if budget == c.full_history_bits {
                        assert_eq!(p.stats.exported_bits, 0);
                    }
                    for seed in [1234, 0xdeadbeef] {
                        verify(&d, &p, &inputs(&d, seed));
                    }
                }
            }
        }
    }
    #[test]
    fn published_sha_and_expanded_schedule() {
        let mut x = vec![
            0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab,
            0x5be0cd19,
        ];
        x.resize(24, 0);
        x[8] = 0x61626380;
        x[23] = 24;
        let hash = [
            0xba7816bf, 0x8f01cfea, 0x414140de, 0x5dae2223, 0xb00361a3, 0x96177a9c, 0xb410ff61,
            0xf20015ad,
        ];
        assert_eq!(sha256_compression_steps(64).evaluate(&x).outputs, hash);
        for n in [4, 8, 16, 17, 64] {
            let d = sha256_compression_steps(n);
            let p = sha256_feistel(n);
            verify(&d, &p, &x);
            verify(&d, &p, &inputs(&d, 324819));
        }
    }
    #[test]
    fn signed_tile_and_filter_semantics() {
        let d = gemm_int8_4x4();
        let mut x = inputs(&d, 2312);
        x[0] = 128;
        x[16] = 128;
        let y = d.evaluate(&x);
        for i in 0..4 {
            for j in 0..4 {
                let dot: i32 = (0..4)
                    .map(|k| (x[4 * i + k] as i8 as i32) * (x[16 + 4 * k + j] as i8 as i32))
                    .sum();
                assert_eq!(y.outputs[4 * i + j], dot as u32 as u64);
            }
        }
        let d = branching_sat_filter(6, &FILTER_CLAUSES);
        for tail in 0..8 {
            let x: Vec<_> = (0..3).map(|i| (tail >> i) & 1).collect();
            let pick = (0..8).find(|&candidate| {
                let assignment = tail << 3 | candidate;
                FILTER_CLAUSES.iter().all(|c| {
                    c.iter().any(|&lit| {
                        ((assignment >> (lit.unsigned_abs() - 1)) & 1 != 0) == (lit > 0)
                    })
                })
            });
            assert_eq!(
                d.evaluate(&x).outputs,
                [u64::from(pick.is_some()), pick.unwrap_or(255)]
            );
        }
    }
    #[test]
    fn arbitrary_width_alias_and_syndrome() {
        let mut d = CircuitDag::default();
        let a = d.node(Op::Input, 64, &[]);
        let b = d.node(Op::EqZero, 1, &[a]);
        let c = d.node(Op::Not, 1, &[b]);
        let v = d.node(Op::Mux, 1, &[b, c, b]);
        let y = d.node(Op::And, 64, &[a, a]);
        let u = d.node(Op::Input, 16, &[]);
        let z = d.node(Op::Add16, 16, &[u, u]);
        d.set_outputs(&[v, y, z, b, a]);
        let comp = Compiler::new(&d);
        let p = comp
            .scheduler(Scheduler::Bennett { arity: 3 })
            .compile(comp.minimum_bits);
        for x in [0, u64::MAX, 0x8000] {
            verify(&d, &p, &[x, 0xfefe]);
        }
        for state in 0u8..8 {
            let mut x = [state & 1, state >> 1 & 1, state >> 2];
            let init = x;
            for g in scrub_three() {
                g.tick(&mut x, &mut [], 0);
            }
            assert_eq!(x[0], u8::from(state.count_ones() >= 2));
            for g in scrub_three().iter().rev() {
                g.tick(&mut x, &mut [], 0);
            }
            assert_eq!(x, init);
        }
    }
}
