# Wave 1 cross-family run: GPT-6.2 Astra, consensus latency and shortcut topologies

_Archived from the supervising session's scratch directory on 2026-11-28 during harvest; local absolute paths rewritten to repo-relative or `paperbin/` form. Content otherwise verbatim._

---

<!-- source: out_astra_consensus_shortcuts.md -->

# How fast can an extended mind agree with itself?

A fresh bit at one pole of a ball of radius $R$ cannot affect the opposite pole in less than $2R/v_s$ seconds. A decision at the centre can use reports from a majority sooner. An attention queue with two competing consumers has a different limit again. The question that determines the bound is **who must know what, by which deadline, with which failures still possible?**

For shortcuts, the decisive cost in the ideal model is reaching the first mouth. With $W$ freely placed pairs in a uniformly occupied three-ball, the optimum worst-case distance and the optimum uniform-traffic mean distance are both $\Theta(R/(W+1)^{1/3})$ metres. A star attains this order. So does any connected graph on comparable numbers of well-placed sites if switches, throats and transfers all cost zero. Their throughputs and failure modes differ substantially. The finite-$W$ construction, constants, locality-dependent law and physical qualifications are derived below.

## 1. What a thought has to wait for

Use a rest frame of the substrate, a static, reciprocal signal metric $d_G(x,y)$ in metres, and a maximum ordinary propagation speed $0<v_s\le c=299\,792\,458\ {\rm m\,s^{-1}}$. Initially $d_G=\|x-y\|$ in the solid ball $B_R$. In the ideal shortcut model, crossing a paired throat costs zero metric length. $D=\sup d_G(x,y)$ is the effective diameter. Physical links with different speeds can instead be given weights in seconds throughout. Assume no time advances or causal loops. All latencies below are elapsed seconds. A lower bound on a **worst-case** operation allows other calls to finish sooner.

* If a fresh unpredictable input at $x$ can change a required answer at $y$, indistinguishability of two values before the first arriving bit gives $T_{x\to y}\ge d_G(x,y)/v_s$. If $x$ must learn $y$'s response to its challenge, $T_{x\to y\to x}\ge 2d_G(x,y)/v_s$. Diameter only enters when the relevant parties can be diametral. This argument survives perfect clocks, speculation and unlimited bandwidth.
* A simultaneous all-input reduction at a fixed decision site $z$ needs at least $e(z)/v_s$, where $e(z)=\sup_x d_G(x,z)$. A fresh decision made **there** from those inputs and returned to every site needs $2e(z)/v_s$. The Euclidean ball minimises $e$ uniquely at its centre with $e(0)=R$. All-to-all exchange of simultaneous inputs can also let everyone compute the same deterministic result by $2R/v_s$ in an ideal full-bandwidth, failure-free ball. A subsequent acknowledgement back to the initiator is a further causal dependency. Everyone learning a result, someone learning a quorum certificate, and everyone learning that everyone has learned it are different completion events.
* Let $L_r,L_w,L_e,L_d$ denote worst-case read, write, enqueue and dequeue response times. Use $d$ **in seconds** for Attiya–Welch's common maximum message delay and $u$ **in seconds** for the width of their admissible interval $[d-u,d]$, $0\le u\le d$. Their links are reliable, clocks have unit rate, local computation costs zero and a client has at most one call outstanding. In a physical network a useful *different* model has direct delays in $[d_G(x,y)/v_s,d_G(x,y)/v_s+u]$ after stabilisation. A large spread of known path lengths is not clock uncertainty. The clock-shift theorems below require the paper's adversarial timing freedom on the participants and their communication, including helpers. Plugging the largest observed jitter on one link into every object would be invalid.

### Operations and consistency

| Contract and object | Lower bounds and attainable cases |
|---|---|
| Linearizable register | With unknown clock offsets and the common delay interval, $L_r\ge u/4$ for two readers and a distinct writer. $L_w\ge u/2$ for two writers and a distinct reader. Independently, if a completed arbitrary write must be visible to a reader at distance $s$ metres, $L_w+L_r\ge s/v_s$. Start the read just after the write returns and compare different values. For diameter endpoints this gives $\max(L_w,L_r)\ge D/(2v_s)$, without saying which operation pays. |
| Sequentially consistent registers | One total legal order preserves each client's program order. For **two** shared registers, $L_r+L_w\ge d$ in the common-delay model. Two clients each write a different register then read the other's. Two old values would require a cycle in the order. Separated clients in a ball give the same inequality with $s/v_s$ by their causal cones. SC alone gives separate infima zero for reads and writes in this problem. In the imperfect-clock paper there are distinct implementations with $(L_r,L_w)\le(0,2d)$ or $(2d,0)$. With perfect clocks and constant delay, $(0,d)$ or $(d,0)$ is attainable even for linearizability. These pairs describe different algorithms. |
| Strict shared FIFO attention | With competing dequeuers, $L_d\ge d$ already under SC, hence also under linearizability, even with perfect clocks. Intuition: remove the last item at one site or the other. If both sites could finish the critical removal before learning of the other, an execution combining their views could return that item twice. The initially empty queue proof arranges the first successful removal by preceding operations. For two consumers separated by $s$ with no faster information path, the corresponding isolation window is $s/v_s$. With two enqueuers and a distinct dequeuer linearizability also requires $L_e\ge u/2$ in the clock-shift model. SC admits $(L_e,L_d)\le(0,2d)$ there. Linearizability admits $(0,d)$ with perfect clocks and constant delays. A single consumer with already-assigned items is a different object. |
| Causal registers and streams | Causal order preserves dependencies and may order independent events differently at different replicas. For a sticky local client, a local read of a causally closed prefix and a locally acknowledged write can each take zero communication time. Worst-case *visibility* of a fresh write at a specified remote node is at least $s/v_s$, and has no finite upper bound during partition. A client that moves with a dependency token must wait for missing predecessors, carry them, or use a replica that has them. An ordinary causal peek or a dequeue from an exclusively owned local shard can be local. Two unrestricted destructive dequeues promising the unique last item require arbitration, exclusive rights acquired in advance, or a weaker return contract. If both clients know of the one remaining item, either must succeed when acting alone, and at most one may succeed when concurrent, indistinguishable solo and joint invocations separated by $s$ force $L_d\ge s/v_s$ even if the surrounding store is causal. A causal merge that lets both take it does not implement that FIFO. |
| Bounded staleness $\Delta$ [s] | Require a read to include, or supersede, every write that completed at least $\Delta$ before its invocation, for a single serially versioned stream. The two-value execution gives $L_w+\Delta+L_r\ge s/v_s$. Thus $L_r\ge [s/v_s-\Delta-L_w]_+$ and symmetrically for $L_w$, with $[a]_+=\max(0,a)$. There is no separate positive lower bound on every cached read or every write. A peek can use the freshness budget. A claim on an unreserved item still needs exclusive ownership. Even two perfectly fresh copies of an item cannot grant it independently. |
| Quorum commitment under any of the above | None of these read contracts specifies a quorum or a number of voting phases. A local causal write and an SC enqueue may acknowledge before replication. If the caller instead demands a fresh, durable certificate of $q$ distinct votes on its proposal, the causal round-trip bound in §2 applies for **each contract**. A later stale read of that certificate may be local. Under a partition with too few reachable votes the wait can be infinite. |

The clock-shift proof moves one process's unobservable real-time history while offsetting its clock and keeping messages admissible. Very short operations would then have identical local observations under two incompatible real-time orders. The separate $u$ constants come from that construction. The $d$ lower bounds use executions with constant delay $d$, which remain admissible in the larger interval. Taking the maximum of applicable lower bounds is valid. Adding them requires a proof that both delays are paid serially in the same execution. A crash-tolerant implementation admitting fault-free executions still faces the fault-free lower bounds. [Attiya and Welch, §§2–4, Theorems 3.1, 3.2, 3.7, 4.1 and 4.4](paperbin/1994-attiya-welch-sequential-consistency-versus-linearizability-tocs94.txt)

**A lease with an actual clock contract.** Let an authority issue signed “complete through $t$” timestamps in a serial stream. A replica with clock error at most $\epsilon$ seconds, like the authority, can serve a $\Delta$-read if $C_{\rm replica}({\rm now})-C_{\rm authority}({\rm through})+2\epsilon\le\Delta$ and it has applied the contiguous prefix. With perfect clocks, refreshes spaced by $H$ seconds and delivered within $\delta$ seconds give maximum age $H+\delta$ in steady state. With imperfect clocks, budget the actual age and the test's conservatism separately (the test can overestimate actual age by up to $4\epsilon$). An exclusive read lease instead forbids conflicting completed writes until revocation or safe expiry. If authority and holder are separated by $s$, a writer just missing a grant with safe residual duration $E$ waits at least $\min(E,2s/v_s)$ if its alternatives are expiry and sending a new acknowledged revocation. Safe transfer needs bounded clocks/drift or a fenced release; a holder's old epoch must be rejected at the actuator. Loss past the freshness limit makes the cache block or report expiry. Expiry alone proves nothing about new data on the other side.

**Partitions.** Run a completed write on one side and then a read on the other, while dropping every crossing message. The reader sees precisely its no-write history. If both sides must return success, real-time atomicity fails. Gilbert–Lynch's availability means eventual response to every request at a non-failing node, already weaker than a deadline. Their timed-loss variant also allows permanent losses. In an eventually synchronous consensus design with unknown stabilisation time there is consequently no finite bound from invocation valid over all allowed pre-stabilisation schedules. Safety can survive waiting. Requiring every member, including a silent failed member, to acknowledge makes termination impossible even when a voting quorum remains healthy. [Gilbert and Lynch, §§2–4](paperbin/gilbert2002-brewers-conjecture-cap.txt)

## 2. Where the votes can be

Let $n$ be the number of equal-weight replicas, $f=\lfloor\alpha n\rfloor$, and consider ordinary threshold quorums drawn from **any** $q$ replicas. Two sets of $q_1,q_2$ can have intersection as small as $\max(0,q_1+q_2-n)$. Crash intersection needs $q_1+q_2>n$ for the relevant conflicting phases; Byzantine intersection needs $q_1+q_2>n+f$ to include an honest voter. These are tight counting inequalities. Honest votes must obey a durable lock/epoch rule across conflicting certificates. Intersection by itself does not implement consensus.

| Symmetric certificate rule | Least safe equal threshold $q$ | Progress despite $f$ silent replicas |
|---|---:|---:|
| Crash, recoveries retain durable promises | $\lfloor n/2\rfloor+1$ | $q\le n-f$, equivalently $n\ge2f+1$ |
| Byzantine, authenticated distinct identities and an honest intersection | $\lfloor(n+f)/2\rfloor+1$ | $q\le n-f$, equivalently $n\ge3f+1$. At $3f+1$, $q=2f+1$. |

For a mixed population with at most $f_b$ Byzantine and $f_c$ additional crash failures, a symmetric honest-intersection certificate needs $2q>n+f_b$ and $q\le n-f_b-f_c$, feasible iff $n\ge3f_b+2f_c+1$. Worst-case collection uses the $(q+f_b+f_c)$-th eligible distance when all such failures withhold.

Flexible phase thresholds or a specified geographic quorum family need only intersect where the protocol requires it. Synchronous signed Byzantine agreement can use different assumptions. These thresholds describe the certificate rule in the table.

For a correct proposer/collector at $z$, sort distances to eligible voters including its own zero-distance vote if applicable. Write $r_k(z)$ for the $k$-th distance, in metres. A certificate returned **at $z$** on a fresh proposal needs
$$
 T_{\rm cert}(z)\ \ge\ 2r_q(z)/v_s .
$$
No vote can attest to an unseen proposal. In the worst placement of $f$ silent/withholding voters, use the $q$-th surviving distance; this is $r_{q+f}(z)$ when the adversary can suppress $f$ of the closer voters (and $q>1$ if the coordinator has a protected vote). In the ideal parallel direct network with zero processing and no jitter, these are exact one-round times. If every leg can independently attain $s/v_s+u$, the maximum for that broadcast-and-collect round is $2r_{q+f}(z)/v_s+2u$. A width $u$ by itself does not impose $2u$ on every run. For a fixed sequence of $k$ fresh certificate rounds at the same collector that all wait for the preceding one, the no-fault floor is $2k r_q(z)/v_s$. The same silent nearest voters force $2k r_{q+f}(z)/v_s$ in the stated case. View changes, signature checks, serialization and client-to-leader-to-client legs are additional where causally required. Learning at a distant actuator costs at least its distance from the certificate site divided by $v_s$ if that site must send the finished certificate. A stable crash leader with a prepared ballot can choose an entry in one accept round. A Byzantine prepare/commit protocol checks locks and may require several rounds. Counting two thirds does not identify the decision event.

### Ball, boundary and shells

For a continuum of uniform voting mass $V=4\pi R^3/3$, set $b=\|z\|$ and $F_b(r)=|B(z,r)\cap B_R|/V$. This is the exact replacement for counting uniformly distributed points. For $0<b\le R$,
$$
 F_b(r)=
 \begin{cases}
 (r/R)^3 &0\le r\le R-b,\\
 \displaystyle{(R+r-b)^2[b^2+2b(r+R)-3(r-R)^2]\over16 b R^3}
       &R-b<r<R+b,\\
 1&r\ge R+b .
 \end{cases}
$$
The middle expression is the sum of two spherical caps, integrating the smaller circular cross-section normal to the centre line. At $b=0$, $F_0(r)=\min(1,(r/R)^3)$. Use $p=q/n$ for the fault-free threshold and $p=(q+f)/n$ to guarantee enough replies with adversarial silences. Then the radius is $r_p(b)=\inf\{r:F_b(r)\ge p\}$, with
$$
 \min_z r_p(\|z\|)=R p^{1/3},\qquad
 \|z\|\le R(1-p^{1/3})\quad\text{for equality}.
$$
The coordinator can sit **anywhere in that inner ball**. Its quorum ball then fits entirely inside the substrate. Only full coverage forces the centre. For crash majority the limiting best no-fault radius is $0.793701R$; for Byzantine $2/3$ it is $0.873580R$. With maximally many silences at the minimal replica counts, $q+f=n$, and the centre must wait out to $R$. A central reachable ball of radius $r$ excludes a shell of mass fraction $1-(r/R)^3$ and thickness $R-r$. Conversely an outer-shell quorum of fraction $p$ extends inward to $R(1-p)^{1/3}$ and has farthest radius $R$. The shell's thickness is not its distance from the collector.

Boundary coordinators pay more. At $b=R$, $F_R(tR)=t^3(8-3t)/16$ for $0\le t\le2$; a half and two thirds require $1.228545R$ and $1.417007R$, respectively. Merely touching two quorum balls gives zero volume of shared witnesses. For equal candidate balls of radius $r$ around antipodal boundary sites, their exact common fraction, **clipped to the substrate**, is zero for $r\le R$, and for $R<r\le2R$ is
$$
 {2\pi\over V}\int_0^{r-R}
 \min\{R^2-z^2,\ r^2-(R+z)^2\}\,dz .
$$
For $r\le\sqrt2 R$ this reduces to $\pi(4r+2R)(2r-2R)^2/(12V)$ in the overlapping case. For larger $r$ the substrate clips the lens. Entire fixed neighbourhoods used as quorums need positive overlap for crash safety and overlap fraction $>\alpha$ for an honest witness in the continuum model. If voters can be omitted, test the **actual allowed responding subsets**. The general cardinality guarantee is $2p-1>0$ or $2p-1>\alpha$, respectively, when $p$ denotes a responding fraction. Redundancy for nonresponse is a separate use of $q+f$. For finite replicas use integer intersection and sorted distances directly. For a shortcut metric use metric balls and their voting masses; its diameter alone does not determine their quantiles.

## 3. A four-layer mind with countable wires

The following is one executable communication design in the sense that every data path, message purpose and update rule is specified. Its rates are parameters because the texts specify no cognitive traffic matrix. Take $n=2m$ sites bisected into $m$ and $m$, one leader on the left, full-duplex straight links and fixed frame sizes **including** identifiers, headers and authentication. Count application frames once per unicast recipient. Rates and capacities are in bit/s, frame sizes in bits, one-way residence times in seconds. In this symmetric layout the following are exact **offered loads on that geometric bisection** for the chosen routings. If a physical bisection capacity means the minimum over balanced cuts, evaluate the same crossing sum on every allowed cut and take the minimum of the installed capacities. Geometry alone assigns no wire density to a plane.

For frames of size $b_j$, sent at rate $\lambda_j\ {\rm s^{-1}}$ on hop $e$, set $F_e=\sum_j\lambda_{je} b_j$. With propagation time $t_e$, **mean bits in flight on all links** are exactly $I=\sum_e F_e t_e$ in steady operation. Integrate the traffic sent in the last $t_e$ seconds on each link to obtain instantaneous occupancy. This is propagation storage, which can be in the electromagnetic field. Replacing $t_e$ by total bit residence time includes queues. Retaining an unacknowledged window for $T_{\rm ack}$ requires a further $\lambda b T_{\rm ack}$ bits on average for that stream if one copy is kept until acknowledgement. Durable state and causal holdback buffers are separate. No finite peak buffer follows from a mean offered load without a burst envelope.

| Layer and update rule | Bisection load $({\to},{\gets})$ | All-link propagation storage and failure |
|---|---|---|
| **Sensory integration.** Each site appends a uniquely identified event at rate $\lambda_s$, carrying a fixed-width $n$-entry version vector; $b_s=b_{\rm payload}+b_{\rm header}+n b_{\rm counter}$. Unicast once to every other replica. Install after all causal predecessors; merge event sets by union; a per-source frontier deduplicates retries. A local query folds the installed prefix. | $(m^2\lambda_s b_s,m^2\lambda_s b_s)$. Every left source sends to all $m$ right sites. | $I_s=\lambda_s b_s\sum_{i\ne j}t_{ij}$. If sites are independently uniform in the ball and links run at $v_s$, its expectation is $\lambda_s b_s n(n-1)36R/(35v_s)$. A missing predecessor stalls dependent updates, a partition makes age and holdback unbounded, and a lying sensor can supply a false yet well-ordered observation. Persistent frontiers, retransmission and authenticated source IDs address different failures. |
| **Working-memory attention.** A single owner serialises a FIFO with a durable head index, append tail and request-ID reply cache. Each site issues $\lambda_e$ enqueue and $\lambda_d$ dequeue calls per second. Request/reply sizes are $b_e,a_e,b_d,a_d$; replies can include the removed item. Mutate and record the reply before answering; replay the recorded result on retry. | Left-to-right $m(\lambda_e a_e+\lambda_d a_d)$. Right-to-left $m(\lambda_e b_e+\lambda_d b_d)$. | $I_a=\sum_{i\ne L}\sum_{j=e,d}\lambda_j(b_jt_{iL}+a_jt_{Li})$. The owner can answer local dequeues quickly. A remote call waits an RPC. Loss of the owner halts attention until safe recovery. Promoting a stale copy can grant the same item twice. Replicate the head and reply cache in the commitment log for failover, adding that traffic for each mutation. Independent local attention queues permit concurrent selection under a different contract. |
| **Irrevocable motor/goal commitment.** A prepared crash leader $L$ proposes an indexed, epoch-tagged log entry of $b_p$ bits, each other voter sends an $a_v$-bit durable vote, the leader publishes a $b_c$-bit decision to every follower after $q$ votes. $\lambda_c$ decisions/s initially at $L$. Actuators persist the last fencing token/command ID and execute an idempotent setpoint. | $(m\lambda_c(b_p+b_c),m\lambda_c a_v)$ when all followers reply, including late replies. | $I_c=\lambda_c\sum_{i\ne L}[(b_p+b_c)t_{Li}+a_vt_{iL}]$. For a Byzantine variant with leader-collected prepared and committed proofs, replace $b_p+b_c$ by the sum of all per-follower outgoing phase frame sizes and $a_v$ by the sum of returned votes; verify distinct signers, prepared locks and safe view-change proofs. For all-to-all vote broadcast add its actual $m^2$ cross terms in each direction per broadcast by every site. Quorum loss halts new commitments. Unfenced leaders can issue divergent commands. For a non-idempotent physical effect, a crash between actuation and recording can leave the effect ambiguous; log agreement alone cannot provide exactly-once actuation. |
| **Delegated reflexes.** Authority $L$ assigns a disjoint actuator domain or a finite escrow allotment with epoch and expiry to each of the $n-1$ delegates. It sends a grant of $g$ bits and receives a cumulative $h$-bit report per delegate every $H$ seconds. Within the domain a durable local state machine consumes credits and acts. | $(mg/H,mh/H)$; local reflexes add zero crossing bits. | $I_f=H^{-1}\sum_{i\ne L}(g t_{Li}+h t_{iL})$. An isolated delegate can act until credit or lease exhaustion. Immediate global revocation is impossible across a cut. Reissuing unreturned rights without expiry/fencing permits double spending. A Byzantine delegate needs independently enforced actuator limits. |

Here $L$ in a subscript denotes the leader site. A fair persistent stream needs $F_e\le C_e$ on each directed link; strict slack is needed to drain bursts. For example, $n=100$, $\lambda_s=10^3\ {\rm s^{-1}}$ and $b_s=4096$ bits give $1.0240\times10^{10}$ bit/s **each way** across the sensory bisection; if each crossing takes $0.010$ s, those crossing signals alone contain $2.0480\times10^8$ bits on average. For independent uniform *unicast destinations* instead of replication, total injected rate $\Lambda$ crosses a diametral plane at $\Lambda/2$ counting both directions, or $\Lambda/4$ each way. With $n$ balanced sites, per-site rate $\lambda$ excluding self, it is $\lambda n^2/[4(n-1)]$ each way. A bisection of area $\pi R^2$ carrying at most $J\ {\rm bit\,s^{-1}m^{-2}}$ per direction therefore requires $B_{\to}\le J\pi R^2+\sum_{\rm bypass}C_e$ for this traffic, with each bypass counted once. For an external supervisor polling $N$ units with a $b$-bit report every $H$ seconds across a single link $C$, $Nb/H\le C$ and a feedback deadline must also cover the causal control path. This gives a mechanism for Find 47's swarm ceiling; a particular “several million” requires the missing $b,H,C$ and task geometry.

### A dimensionless criterion for Find 64

Define the workload by a decision $A$, the agents whose new inputs can affect it, the sites that must be able to use it, and a latest useful completion time $\tau_A>0$ in seconds. Use $\tau_A=\min(\tau_{\rm state},\tau_{\rm environment})$ if those two independent deadlines are specified, or the supplied joint $\tau_{\rm state}$. The relevant mutation is one that can invalidate this decision. A CPU operation rate is not its inverse. For the fault and load regime of interest define
$$
 U_A={T_A^{\rm guaranteed}\over\tau_A},\qquad
 U_A\ \ge\ {\ell_A\over v_s\tau_A}.
$$
Here $\ell_A$ is a proved length of the decision's causal critical path, e.g. $D$ for fresh all-body influence, $2r_q(z)$ for a fresh certificate, or $2k r_{q+f}(z)$ for the specified serial worst-case protocol. A compulsory cut transfer of $b$ new bits across $C$ bit/s also gives $U_A\ge b/(C\tau_A)$. Overlapping work gives a maximum of lower bounds; successive transmissions on a critical path can add. A contract is unified *on its deadline* when it has both safety and $U_A\le1$ (use strict $<$ for positive margin). A lower bound greater than one rules it out, whereas a lower bound below one leaves feasibility open. A set of mandatory decisions uses the worst ratio. One can have $U_{\rm local}<1<U_{\rm global}$. Acting independently then yields a federation on that timescale; waiting yields a slow but consistent agent. Neither outcome diagnoses insanity.

In particular, a Euclidean full-span decision requires $R\le v_s\tau_A/2$. A single fresh central certificate requires $R\le v_s\tau_A/(2p^{1/3})$, using the responding or worst-case reachable fraction as appropriate. For a serial chain of decisions whose proposed values depend on their predecessors' answers, sustained pace cannot exceed the inverse of the chain's mean decision time. Independent decisions can pipeline; a worst-case response bound is a deadline test, not a general upper bound on operations/s.

The table gives the **denominator threshold** for full-span one-way influence. Divide the listed seconds by the level's actual $\tau_S$ to obtain $U_S^{\rm floor}$ at $v_s=c$; multiply by $c/v_s$ for a slower signal. Diameters in these examples are lengths of the chosen communication task, not volumes inferred from a singularity number.

| Level | Span used for illustration | Minimum $\tau_S$ for that influence |
|---|---|---:|
| S0 | Drashner's human $0.15$ m length | $5.0035\times10^{-10}$ s |
| S1 | Framing note's $0.25$ m cube, corner to corner | $1.4444\times10^{-9}$ s |
| S2 | Across a $50$ m support structure if opposite ends participate | $1.6678\times10^{-7}$ s |
| S3 | Across the framing note's $2.00\times10^6$ m moon-brain | $6.6713\times10^{-3}$ s |
| S4 | A spherical Jupiter-sized example, $1.43\times10^8$ m | $0.4770$ s |
| S5 | Farview example. If a loop requires one ordinary outward leg of 50 light-years | $1.57788\times10^9$ s; double for a 100-light-year span |
| S6 | Distributed nodes with an illustrative 2 au participating span, or an actual shortcut distance $D_6$ | $998.01$ s without shortcuts in the example; $D_6/c$ s when $D_6$ is expressed in metres and $c$ in m/s |
| S7 | Hypothetical $10^5$-light-year participating span, or an actual $D_7$ | $3.15576\times10^{12}$ s without shortcuts in the example; $D_7/c$ with them |

The S1–S3 geometries are inputs as reported by the supplied framing note. S4–S7 are explicitly conditional examples. Farview's 50-light-year horizon describes an organisational boundary, and the M'Pire's four S4 disc brains have a different geometry from a sphere. Farview's delegation of daily decisions to fast local minds is a concrete way to increase the **global** $\tau_A$ while preserving short deadlines locally. At a hypothetical $\tau_A=1$ s, full-span optical influence in the spherical Jupiter example meets the propagation test with a floor of 0.477, whereas the unshortened 2 au example misses it by a factor of about 998. Either verdict can change without changing the S-level label. The primary texts give no sequence of eight cognitive deadlines, effective diameters or mandatory consistency contracts. They supply competing hypotheses about S7 and report the silence of a 711-star cluster, which does not measure its internal latency. A numerical, level-only unity or sanity boundary is therefore unidentifiable. [Slow Gods and Fast Gods](https://www.orionsarm.com/eg-article/4d34df9b7611e) · [Supporting Minds in the Red Star M'Pire](https://www.orionsarm.com/eg-article/481148c5462d9) · [Maximum Toposophic Level](https://www.orionsarm.com/eg-article/4e619897717e3) · [Transaturation Ascension](https://www.orionsarm.com/eg-article/57ea653da24c4)

## 4. Reconstructing Drashner's architecture

All dimensions in the arithmetic tables in this section use km and km³ to allow direct comparison to the original ($1\ {\rm km}=10^3$ m, $1\ {\rm km^3}=10^9\ {\rm m^3}$). A wormhole is **one pair**, with two mouths. Drashner explicitly adopts cubical modules through Jupiter scale. The arithmetic also uses a cubical *whole body*. The distinction matters twice, in module counts and in distance. [Archailect Architecture, Moon Brain through Dyson Brains](https://www.orionsarm.com/eg-article/48eb4e4ee73d4)

### The length and volume budget

$0.15\ {\rm m}\times10^6=150\,000\ {\rm m}$. If processing is wholly communication-limited and effective transmission speed has increased by $10^6$, a path of the same shape can be a million times longer with the same latency. A millionfold increase in local operations/s alone does not imply this scaling. The sides 150, 1,500 and 15,000 km cube to 3,375,000, 3,375,000,000 and 3,375,000,000,000 km³, respectively. Their ratios of $1,1/10,1/100$ in rate follow only for homologous paths with travel time proportional to side. The 150 km optical side-crossing time at $c$ is $0.50035$ ms. The diagonal costs $\sqrt3$ times as much.

For a body of width $d_b$, $V_{\rm cube}=d_b^3$, $V_{\rm ball}=\pi d_b^3/6$. A cube of side $d_b$ has maximum point separation $\sqrt3 d_b$, while the ball of diameter $d_b$ has maximum $d_b$. Independent uniform points in that cube have mean distance $0.66170718d_b$, from integrating $\|u\|\prod_{j=1}^3(1-|u_j|)$ over $[-1,1]^3$ and multiplying by $d_b$. In the ball the mean is $18d_b/35$, derived in §5, and the mean distance to the centre is $3d_b/8$.

* **Moon.** $3476^3=41\,999\,034\,176$ km³ explains the quoted $42.0\times10^9$; the sphere is $21\,990\,642\,871$ km³. Dividing the rounded cube volume by $150^3$ gives $12\,444.44$ module-volumes, reasonably reported as 12,400. Doubling the side octuples the volume to $27\,000\,000$ km³ and gives $1\,555.56$, rounded to 1,556. Dividing the latter by 26 and rounding **up** gives 60 cluster-to-switch pairs (120 mouths). The sphere supplies only $6\,515.75$ or $814.47$ module-volumes, respectively. The latter represents 32 groups' worth of ports if rounded up to serve that much computing material. It does not establish that 32 physical clusters fit.
* **Cavity budget.** The two outer layers contain 9 cubes each, the middle layer 8. A cluster of side $3s$ therefore uses $27s^3$ gross volume for $26s^3$ of compute. Fully built, 60 clusters of side 900 km require $43.74\times10^9$ km³ before any external ducts or central switch. At most 57 such full clusters fit the article's volume by volume alone, 30 in the sphere by the same weak test. A concrete stricter test for an axis-aligned intact cube on a centred lattice of pitch $l$ is $\sum_{j=1}^3(|k_j|+1/2)^2\le (R/l)^2,\ k\in\mathbb Z^3$. At $l=900$ km this gives only 7 fully enclosed Moon clusters; a half-cell offset in all axes gives 8. At $l=300$ km the corresponding counts for individual modules are 539 and 528. These are counts for specified grids. Boundary modules, partial clusters and different orientations change the layout. Describing 1,556 full compute cubes as having space left for infrastructure cannot repair the volume shortfall.
* **Jupiter.** $143\,000^3=2\,924\,207\,000\,000\,000$ km³ exactly as quoted. The sphere gives $1\,531\,111\,204\,795\,975$ km³. The following counts distinguish rounding a quotient from enough ports to serve the nominal module load. The sphere columns are volume-equivalents before clipping, support or cavities.

| Side [km], stated slowdown | Quoted modules / pairs | Cube $V/s^3$ | Cube $V/(26s^3)$, ceiling | Sphere $V/s^3$, ceiling of $V/(26s^3)$ |
|---|---:|---:|---:|---:|
| 1,500, $10\times$ | 866,432 / 33,324 | 866,431.70 | 33,324.296 → **33,325** | 453,662.58 / 17,449 |
| 4,500, $30\times$ | 32,090 / 1,234 | 32,090.06 | 1,234.233 → **1,235** | 16,802.32 / 647 |
| 6,000, $40\times$ | 13,538 / 521 | 13,538.00 | 520.692 → 521 | 7,088.48 / 273 |
| 7,500, $50\times$ | 6,932 / 267 | 6,931.45 | 266.594 → 267 | 3,629.30 / 140 |

The slowdowns in that table are side divided by 150 km. The nominal whole counts follow the volume arithmetic to its intended precision; 6,932 rounds the module requirement up. Complete cluster volume is again $27s^3$. In the Jupiter sphere the gross-volume upper limits on fully occupied clusters in those rows are 16,802, 622, 262 and 134. Actual packing also loses boundary space. Unshortened diametral/mean propagation at $c$ is $11.595/5.963$ ms for the Moon sphere and $476.997/245.313$ ms for the Jupiter sphere.

### How far is a Rubik module from its switch?

Put the mouth at the centre of the empty cell and use ordinary straight links. Let $k=1,2,3$ be the number of nonzero coordinates of a module centre in units of $s$. Under a uniform distribution of processors within each module, the unsigned coordinates of a random processor divided by $s$ are independent uniforms on $[1/2,3/2]$ on those $k$ axes and $[0,1/2]$ on the others. Thus the mean distance in the next table is the **integral of the norm over that box divided by its volume**, an exact expression. Nearest and farthest are $\sqrt{k}/2$ and $\sqrt{3+8k}/2$; centre distance is $\sqrt{k}$, all in units of $s$.

| Module relative to cavity | Number | Nearest | Centre | Farthest | Mean straight distance | Mean via fixed nearest face/edge/corner port |
|---|---:|---:|---:|---:|---:|---:|
| Face | 6 | 0.5000 | 1 | 1.65831 | 1.08472 | 1.16731 |
| Edge | 12 | 0.7071 | $\sqrt2$ | 2.17945 | 1.47301 | 1.53155 |
| Corner | 8 | 0.8660 | $\sqrt3$ | 2.59808 | 1.77991 | 1.82662 |

For the last column the designated single port has coordinates $s/2$ on the $k$ outward axes and zero on the rest, with signs chosen for the module. Add $s\sqrt{k}/2$ for port to mouth to the mean norm with coordinate intervals $[0,1]$ on those $k$ axes and $[0,1/2]$ on the rest, scaled by $s$. The corresponding maxima are $s(\sqrt{k}/2+\sqrt{k+(3-k)/4})$. Fibres with Manhattan routing would need yet another length budget.

For a closed-form way of evaluating all the box means, let $I(A,B,C)$ integrate the norm over a positive octant box from the origin. By the divergence theorem $I=\frac14\sum_{\rm cyclic} A J(A;B,C)$. On its face at $x=A$, set $h=\sqrt{A^2+B^2+C^2}$, $K(d,t)=[t\sqrt{d^2+t^2}+d^2\operatorname{asinh}(t/d)]/2$. Integrating the two-dimensional divergence of $(y,z)\sqrt{A^2+y^2+z^2}$ gives
$$
 3J=B K(\sqrt{A^2+B^2},C)+C K(\sqrt{A^2+C^2},B)
 +A^2\left[B\operatorname{asinh}{C\over\sqrt{A^2+B^2}}
 +C\operatorname{asinh}{B\over\sqrt{A^2+C^2}}
 -A\arctan{BC\over Ah}\right].
$$
Take limits on zero faces and use corner inclusion–exclusion for shifted boxes. Equivalently the compute shell is a cube minus its central cell. If $\mu=0.48029598\ldots$ is the mean centre-distance for a unit-side cube, its mean access distance is exactly $s\mu(3^4-1)/(3^3-1)=1.47783378\ldots s$.

For two independently chosen processors in **distinct full clusters** routed through an ideal common switch, the mean length is $2.95566756s$ and the maximum is $3\sqrt3s$. At $s=300$ km these are 886.70 km (2.958 ms at $c$) and 1,558.85 km (5.200 ms). Even a single worst access is 779.42 km. Against a 150 km one-way reference these intercluster slowdowns are **5.91 and 10.39**, before switching. Against a different human cognitive path the ratios change. Same-module direct paths average only $0.66170718s$; same-cluster paths can also use direct fibre. With arbitrary pairs the exact ideal shortest length is the minimum over direct and bus routes in §5. A claimed universal half-to-third human speed, or a whole Moon only 2–3 times slower, does not follow. The central-switch load is calculated in §6.

### Jupiter “hypercubing”

The advertised arithmetic is $267\times5=1\,335$ pairs and $33\,324/1\,335=24.96$, explaining “1/25”. The multiplication attaches five pairs to each **external switch group**. The prose attaches five *internal* pairs to each **7,500 km module**. Under the latter interpretation its own rounded bill is $6\,932\times5+267=\mathbf{34\,927}$ pairs, of which 34,660 are internal. If the five are extra per *group*, retaining the external pairs gives $267(5+1)=1\,602$. Counting five total per group recovers 1,335 but requires a different diagram. Splitting a 7,500 km cube into $5^3=125$ cubes of side 1,500 km hints at $\lceil125/26\rceil=5$; it neither tiles the Cube design with its cavities nor puts five devices in every module for 1,335 pairs.

There is also a geometric obstruction to a uniform 1,500 km **worst-path** claim. Even allowing all ten mouths of five pairs as access sites, ten radius-1,500 km balls cover at most $10(4\pi/3)(1500/7500)^3=0.33511$ of one module's volume. If only five field mouths are accessible, the fraction is at most 0.16756. A processor outside their union has to travel more than the entire target just to enter a shortcut; an ordinary route to a distant enough target also exceeds the budget. Even the uniform mean can be tested. From any source, destinations reachable within length $t$ must lie in eleven balls of radius $t$, one at that source and ten at possible last exits. In a cube of side $l$, integrating $1-11(4\pi/3)t^3/l^3$ up to its zero gives a mean pair-distance floor $(3l/4)[3/(44\pi)]^{1/3}$. At $l=7\,500$ km this is **1,569.02 km** even with arbitrarily fast internal transfers between the ten mouths. This test assumes the five internal pairs are the only shortcuts available for the isolated module. Small fixed numbers of pairs can serve selected ports or a favourable traffic pattern, but these counts cannot establish 10-fold slowdown for every spatially extended operation.

### Dyson rosette

Ten radii $0.1,0.2,\ldots,1.0$ au with 48 nodes each give 480 nodes in one plane, 1,920 in four. There are nine inward steps from 1 au. A tenth full step from 1 au lands at zero. The source's polar and two tilted planes give four planes, at the stated $90^\circ$ and $\pm45^\circ$ relative orientations with appropriate choices of planes. Orbital phases and collision avoidance at shared lines of nodes are unspecified.

| Links in one plane | Source count | Undirected graph actually described |
|---|---:|---:|
| Opposite nodes on each ring | $10\cdot24=240$ | 240 antipodal pairs |
| Around each 48-node ring | $10\cdot24=240$ | A full cycle needs $10\cdot48=480$. Twenty-four neighbour edges can match 48 nodes once each. |
| Between corresponding nodes of consecutive rings | $9\cdot48=432$ | 432 radial pairs |
| Per plane, and four-plane subtotal | 912 and **3,648** | **1,152 and 4,608** for complete cycles |

With the same alternating adjacent matching on every ring, the matching and opposite links form twelve disjoint four-node components per ring, carried along the radial columns. Other choices, including staggered edges between levels, have different connectivity. The text cannot determine a diameter for its 912-pair graph. Four internally connected planes still need **at least three** interplane pairs for wormhole-only connectivity, hence 4,611 for the full-cycle design with a minimal interplane tree. Ordinary optical links always remain possible. None of these subtotals pays for the inside of the J-brains; even the nominal 1,335-pair design in all 1,920 nodes would add 2,563,200 pairs.

For the full-cycle correction the single-plane graph is the Cartesian product of a ten-vertex path and a 48-cycle with antipodal chords. With angular difference $t=\min(|i-j|,48-|i-j|)$, its hop distance is $|k-l|+\min(t,1+24-t)$. Diameter is $9+12=21$ hops; for independent uniform endpoints including self the exact mean is $3.3+311/48=9.7791667$ hops. In the zero-time graph these hops cost zero; with a nonzero per-hop time they matter. In physical space the chord is $\sqrt{r_k^2+r_l^2-2r_kr_l\cos(2\pi(i-j)/48)}$ for aligned rings. At 1 au the adjacent chord is $0.130806$ au and the opposite chord 2 au. Uniform mean on a single ring is $(2r/48)\cot(\pi/96)$. The exact aligned-plane mean is the sum of the preceding chord formula over $k,l=1,\ldots,10$ and angular differences $0,\ldots,47$, divided by 4,800. It is $0.783260$ au or $390.85$ light-seconds, with maximum $998.01$ light-seconds. No corresponding four-plane hop mean is fixed without interplane wiring.

As an additional check on the power argument, Jupiter-radius opaque nodes of radius $7.15\times10^7$ m intercept approximately their projected disks' fraction $\sum_k 192(7.15\times10^7\,{\rm m})^2/(4r_k^2)\simeq0.00170$ of an isotropic star's luminosity, before mutual shadowing ($1\ {\rm au}=149\,597\,870\,700$ m). Collectors could change this. The closing $10^5 L_\odot$ Crab-pulsar comparison is an order-of-magnitude power premise. Its physical check would require the pulsar's moment of inertia $I_\star$, rotation period $P_\star$, and period derivative, giving $4\pi^2 I_\star\dot P_\star/P_\star^3$ watts for spin-down power; radiative or harvestable power also requires an efficiency. The listed materials give none of these measurements or a joule cost per manufactured pair. They cannot establish the investment as cheap.

## 5. Solving shortcut placement on the solid ball

### Exact finite problem and a constructive solution

Let $P=((a_1,b_1),\ldots,(a_W,b_W))\in B_R^{2W}$. Form a complete graph on the $2W$ mouths with ordinary edge lengths $\|p_i-p_j\|$; lower each paired edge to length zero. Let $H^P_{ij}$ be its shortest-path matrix, including $H_{ii}=0$. The induced point-to-point distance is exactly
$$
 d_P(x,y)=\min\!\left(\|x-y\|,\min_{i,j}\{\|x-p_i\|+H^P_{ij}+\|p_j-y\|\}\right).
$$
The first and last mouth account for any number of intervening transfers. A solution restricted to exactly one wormhole hop can miss the best path. For kernel $K$ define the pair law
$$
 \nu_K(dx\,dy)={K(\|x-y\|)\,dx\,dy\over Z},\quad
 Z=\int_{B_R^2}K(\|x-y\|)\,dx\,dy .
$$
The mean optimum is $M_W(K)=\min_P\int d_P\,d\nu_K$, the diameter optimum $H_W=\min_P\sup_{x,y}d_P(x,y)$, both in metres. Optimisers may differ. Uniform traffic is $K=1$. Local traffic weights **point pairs** by $K(r)=r^{-\beta}$, $\beta\ge0$. This boundary convention need not produce a uniformly distributed source near the surface. Sampling the source uniformly then normalising the destination kernel per source is another convention with different finite constants. Dividing a length by $v_s$ gives latency under the ideal model.

Here is an exact limit formula that determines both finite-$W$ optima, including placement to any prescribed additive error. Take an $\varepsilon$-net of the ball and nearest-net cells $C_i$; take $p_i,x,y$ on the net. Enumerate the ordered $2W$ mouths (allow coincidences), minimise the graph formula with a maximum over net endpoints for $H^\varepsilon$ or a sum weighted by the **integrated** cell-pair probabilities $\nu_K(C_i\times C_j)$ for $M^\varepsilon$. A maximum or a weighted sum over endpoints changes by at most $2\varepsilon$ metres at fixed placement. Moving every mouth by at most $\varepsilon$ changes any pair distance by at most $2W\varepsilon$: a simple shortest path uses at most $W$ wormholes, each contributing at most two moved ends to ordinary segments. The reverse comparison uses the perturbed shortest path. Thus for either objective $O$,
$$
 O^\varepsilon-(2W+2)\varepsilon\ \le O_W\le O^\varepsilon+2\varepsilon ,
 \qquad O_W=\lim_{\varepsilon\downarrow0}O^\varepsilon .
$$
An optimizing net configuration evaluated on the continuum is within $(2W+4)\varepsilon$ of optimal. Compactness and continuity give an actual minimizer. This is an exhaustive, expensive solution (at most $m^{2W}$ candidate placements on an $m$-point net), not a claim that a particular regular lattice gives the exact finite optimum. It avoids sampling a singular kernel at $x=y$. The following analytic solution gives tight orders without enumeration.

### Uniform access and the diameter

Fix $x$. Every $y$ reachable in length $t$ lies either in $B(x,t)$ or within $t$ of the last exit mouth. Even overlapping or boundary-clipped balls cover at most the sum of their volumes. For uniform $Y$,
$$
 {\Pr}(d_P(x,Y)\le t)\le \min\{1,(2W+1)(t/R)^3\}.
$$
Full coverage forces $H_W\ge R(2W+1)^{-1/3}$. Integrating the complementary probability from zero to that radius gives $M_W(1)\ge 3R/[4(2W+1)^{1/3}]$. These inequalities apply even if a shortcut graph makes every transfer instantaneous.

Constructively let $k=\lfloor(W+1)^{1/3}\rfloor$, partition the enclosing cube of side $2R$ into $k^3$ equal cubes, and use their centres projected onto the ball for cells meeting the ball. Euclidean projection onto the ball cannot increase the distance to a processor inside. Cover radius $h\le\sqrt3 R/k$. Use one site as the star root and connect each other site to it with one pair, or use any spanning tree, assigning zero local transfer length at each site. At most $k^3-1\le W$ pairs suffice. Unused pairs can be added without increasing distance. For every $x,y$,
$$
 d_P(x,y)\le \min(\|x-y\|,2h),\qquad
 {R\over(2W+1)^{1/3}}\le H_W\le
 \min(2R,2\sqrt3 R/k).
$$
This proves the cube-root law for both objectives, with explicit constants. Conversely a worst one-way deadline $T$ requires $W\ge \max(0,((R/(v_sT))^3-1)/2)$, rounded up. Taking $k=\lceil2\sqrt3 R/(v_sT)\rceil$ and $W=k^3-1$ suffices in the unloaded ideal construction for positive $T$ (no pairs needed if $v_sT\ge2R$). Requiring a fixed *absolute* latency while growing the radius costs order $R^3$ pairs. The source's reduction by clustering changes a constant and the tolerated access distance.

For reference, if $S=\|X-Y\|$ for two independent uniform points, translate one ball by a vector of length $r$. Its overlap with the original is $Vg(r)$, where $g(r)=1-3r/(4R)+r^3/(16R^3)$ for $0\le r\le2R$. Integrating the directions of that vector gives the density $f_0(r)=3r^2g(r)/R^3$ [m$^{-1}$]. Thus $M_0(1)=\int rf_0(r)\,dr=36R/35$, $H_0=2R$. Routing all ordinary traffic via the centre before installing any wormhole would instead give mean $2(3R/4)=3R/2$.

### Locality-biased traffic

The radial law is proportional to $r^{2-\beta}g(r)\,dr$, not $r^{-\beta}dr$. The uncut continuum is a probability law only for $\beta<3$. For $\beta\ge3$ a minimum separation or cell scale is essential. To give the extension explicit content, take $K=r^{-\beta}{\bf1}_{r\ge a_0}$ with microscopic $0<a_0\le R/2$; for the integrable case $a_0=0$ is allowed. Define
$$
 J(b)={\int_{a_0}^{2R}\min(r,b)r^{2-\beta}g(r)\,dr
       \over\int_{a_0}^{2R} r^{2-\beta}g(r)\,dr}.
$$
This ratio is in metres; it is an exact upper bound on $M_W$ at $b=2h$. With no shortcuts replace $\min(r,b)$ by $r$ for the exact direct mean. All these one-dimensional expressions are powers or logarithms, including at the exceptional exponents. For example at $a_0=0,\beta<3$, define $A(t)=1/t-3/[2(t+1)]+1/[2(t+3)]$. Substituting $r=2Ru$ gives $\mathbb E_\beta S=2R\,A(4-\beta)/A(3-\beta)$.

A lower bound is needed because an ingenious layout might otherwise improve the locality exponent. Let $m(X)$ be distance to the first available mouth. Every route costs at least $\min(S,m(X))$. Conditional on a displacement of length $r$ and direction $u$, $X$ is uniform in a lens of volume $Vg(r)$. For $r\le R$, $g(r)\ge5/16$, so
$$
 {\Pr}(m(X)<t\mid S=r)\le {2W(t/R)^3\over g(r)}.
$$
For $W\ge1$ set $t_0=R(5/(64W))^{1/3}$. With probability at least $1/2$ the first mouth is at least $t_0$ away for each $r\le R$. Hence
$$
 \tfrac12\,\mathbb E_\beta[{\bf1}_{S\le R}\min(S,t_0)]
 \ \le M_W(K)\ \le J(2h).
$$
This is a two-sided finite-$W$ estimate. With $s=R/(W+1)^{1/3}$, it gives $M_W(K)=\Theta_\beta(J(s))$: $t_0,2h$ are constant multiples of $s$, and the tail integral from $R$ to $2R$ is bounded by a constant multiple of that on $[R/2,R]$ for fixed $\beta$. For the alternative uniformly chosen source with a destination normalised at each source the same orders hold: up to radii of order $R$, a fixed fraction of the directional shells fits inside the ball even at a boundary source, bounding its normalising integral above and below by constant multiples of the global average (for $a_0\le R/2$). Finite coefficients and optimal placements can change.

For $a_0\ll s\ll R$ the resulting optimal means are as follows. Constants can depend on fixed $\beta$. Split the numerator integral at $s$: its two leading integrals are $\int_{a_0}^s r^{3-\beta}dr$ and $s\int_s^R r^{2-\beta}dr$; divide by $\int_{a_0}^R r^{2-\beta}dr$.

| Locality exponent | Optimal mean distance, in metres |
|---|---|
| $0\le\beta<3$, including no cutoff | $\Theta_\beta(s)$ |
| $\beta=3$ | $\Theta\!\big(s[1+\log(R/s)]/\log(R/a_0)\big)$ |
| $3<\beta<4$ | $\Theta_\beta(a_0^{\beta-3}s^{4-\beta})$ |
| $\beta=4$ | $\Theta\!\big(a_0[1+\log(s/a_0)]\big)$ |
| $\beta>4$ | $\Theta_\beta(a_0)$ |

Once $s\lesssim a_0$, $J(s)$ is of order $s$. If the processors themselves are a **finite lattice** and every active processor gets a mouth, the continuum access lower bound no longer applies. The deadline for an arbitrary far pair still uses $H_W$ in the solid-ball model. Optimising typical local interactions and guaranteeing a deadline for a rare global decision can therefore lead to very different budgets.

For a diametral traffic cut, the same kernel also determines demand exactly. Put $r=\sqrt{u^2+v^2-2uvz}$. The crossing probability is
$$
 p_\times={\int_0^R\!\int_0^R u^2v^2\,du\,dv
                \int_{-1}^1 K(r)(\arccos z/\pi)\,dz
            \over
            \int_0^R\!\int_0^R u^2v^2\,du\,dv
                \int_{-1}^1 K(r)\,dz}.
$$
Indeed, a uniformly oriented plane through the centre separates two radii at angle $\theta$ with probability $\theta/\pi$, and the joint law is isotropic. Hence the bidirectional indispensable cut rate is $\Lambda p_\times$ bit/s for total injection $\Lambda$; symmetry halves it per direction. It reduces to $1/2$ crossing probability at $\beta=0,a_0=0$. A policy that sends even near neighbours across the hub can have higher installed traffic than this information-flow minimum.

## 6. Turning an ideal placement into a network

### A throat has a rate, a size and a cost

In Getchell's speculative **communicable Hayward** model the standoff radius is $a\simeq10^4r_0$, where $r_0$ is the throat radius in metres. The 327 au transition in the same paper belongs to a different, traversable metric. Getchell gives $M\simeq c^2\sqrt{a r_0}/(2G)$ kg. The square root matters and is visible in the typeset original. The examples are $6.73\times10^{30}$ kg at $r_0=100$ m and $6.73\times10^{19}$ kg at $r_0=10^{-9}$ m. Sixty of the latter amount to $4.04\times10^{21}$ kg in the paper's mass convention, even before the switches. Its model requires exotic stress-energy and stabilisation. The separate bus article illustrates twelve mouths near a central point; twelve is an example geometry. [Getchell, *Wormhole Engineering in Orion’s Arm*, “Communicable Wormholes”](https://www.orionsarm.com/fm_store/Wormhole_Engineering_Overview.pdf) · [Wormhole Bus](https://www.orionsarm.com/eg-article/47003b750f81a)

For photon power $P$ watts and emitting area $A\ {\rm m^2}$, the paper's maximum rate is
$$
 C_{\rm H}(A,P)={4\sigma_{\rm SB}^{1/4}\over3k_B\ln2} A^{1/4} P^{3/4}\quad{\rm bit/s},
 \qquad C_{\rm usable}\le C_{\rm H}.
$$
The quoted range is $10^3$–$10^9$ K. For $r_0=1$ nm and $P=10^6$ W, $A=4\pi r_0^2$ reproduces $4.048\times10^{21}$ bit/s and an effective blackbody temperature $(P/(\sigma_{\rm SB}A))^{1/4}\simeq3.44\times10^7$ K. A projected aperture $\pi r_0^2$ gives $2.862\times10^{21}$ bit/s. At fixed area convention the scaling is $r_0^{1/2}P^{3/4}$. This is an upper bound; an implementation also needs an actual link rate, receivers, transfer energy and switching fabric. A $b$-bit frame occupies a link for at least $b/C_{\rm H}$ seconds. Store-and-forward incurs serialization on each hop; cut-through can overlap serializations, leaving a bottleneck serialization and causal first-bit path. Directions sharing one power or aperture budget must share the corresponding rate. With $W$ equal-area throats sharing total power $P_{\rm tot}$, even the sum of their rate ceilings is at most $[4\sigma_{\rm SB}^{1/4}/(3k_B\ln2)]A^{1/4}W^{1/4}P_{\rm tot}^{3/4}$, by concavity. A rate ceiling is neither a measured bit rate nor a proof that a traversable shortcut exists. [Getchell, photon channel equation](https://www.orionsarm.com/fm_store/Wormhole_Engineering_Overview.pdf)

A concrete conservative standoff model is a clear ball $B(p_i,a_i)$ for each mouth, contained in the body, with $\|p_i-p_j\|\ge a_i+a_j$ for distinct mouths and equipment outside the required clear zones. These are **design assumptions** translating the source's flatness scale into a packing rule. A scalar standoff is insufficient to solve gravitational field superposition or ray transit in an exact metric. Necessary packing conditions are $\sum_i a_i^3\le R^3$, and $2Wa^3\le R^3$ for equal mouths. If the centres of $k$ equal mouths lie within distance $H$ of a switch, $k a^3\le(H+a)^3$, hence $H\ge a(k^{1/3}-1)$. If centres instead all lie on a thin spherical shell, area packing gives order $a\sqrt{k}$ radius for large $k$. A central relay cannot transfer arbitrarily many signals with zero physical path. At 1 nm, $a\simeq10^{-5}$ m; one nominal flat-space leg of that length takes $3.34\times10^{-14}$ s at $c$. The actual null transit time or optical path through curved space is a separate input. Large masses, environmental curvature, correlated throat outages and chronology constraints can disallow even a nonoverlapping layout. No exact allowed-host field is supplied.

### Which graph carries the work?

Let $N$ equal-load service sites inject $\lambda$ bit/s per site to independent uniform sites (including self); route self traffic locally. Take symmetric directed usable capacity $C$ per backbone link and let $\eta$ [s] denote a specified per-backbone-hop time including any charged relay latency. First compare the pure backbone for off-site traffic. Ordinary fibre bypasses can carry part of the demand if provisioned. These formulas count that part separately.

| Backbone | Delay beyond last-mile access | Uniform load, failure and cost |
|---|---|---|
| Root star, $N-1$ pairs | For uniform sites the maximum is 2 hops ($N\ge3$), mean $2(N-1)^2/N^2$ including self. With a physically separate central switch and $N$ leaves use $N$ pairs and mean $2(1-1/N)$ hops. Add internal switch travel, service time and queuing. | Each leaf port carries $\lambda(1-1/N)$ each way. All off-site traffic enters a single switch in the separate-switch design, requiring $\lambda(N-1)$ bit/s of fabric forwarding, twice that if summing ingress and egress port bits. At 60 equally loaded Moon clusters this is $59\lambda$ forwarded, even with zero throat transit. One switch outage removes all cross-cluster shortcut routes. |
| Balanced $b$-ary tree | $N_{\rm vertices}-1$ pairs, height $h_t$ and at most $2h_t$ hops between leaves. $h_t=\log_b N$ for a full equal-depth tree of $N=b^{h_t}$ leaves. Its exact uniform mean hops is $2\sum_{j=1}^{h_t}(1-b^{-j})$, by counting edges on either endpoint's rootward path until their common ancestor. Bounded degree permits $O(a)$ switch beds. | A directed edge separating $s'$ service sites from $N-s'$ carries exactly $\lambda s'(N-s')/N$ bit/s in **each** direction. A binary root split needs $\lambda N/4$ each way on a single link. Losing an edge partitions the backbone. Spatial grouping and routing nearby pairs directly improve the load when traffic is local. |
| Fixed degree $k\ge3$ expander | $kN/2$ pairs if regular. A $j$-hop ball contains at most $1+k[(k-1)^j-1]/(k-2)$ sites. Constant edge expansion gives $O(\log N)$ diameter by neighbourhood growth; mean distance under uniform traffic is also $\Theta(\log N)$. A random-regular design should be checked for expansion, actual distances and cuts; the degree count alone permits disconnected examples. | A balanced cut has $\Theta(N)$ links for fixed positive expansion, so no single root uplink is obligatory. Nevertheless $N\lambda\bar h\le kNC$, where $\bar h$ is the mean number of directed hops actually used per offered packet, including self. Thus per-site injection is $O(kC/\log N)$ under uniform all-to-all routed on this backbone. Multiple routes tolerate some faults, but removing all links at one site isolates it. A shared supply or common-mode metric failure can defeat graph redundancy. |

For a fixed-gap regular expander the uniform throughput order is also achievable in the ideal splittable-flow model. Use a lazy symmetric random walk of $L=O(\log N)$ steps, long enough that each entry of its transition matrix to that power is at least $1/(2N)$ (spectral contraction of the nonconstant part ensures this). From every source distribute equal injected rate over those walks, scaled by at most two and thinned separately for each destination to give exactly its requested $1/N$ share. The unthinned system is stationary with uniform sources. Each directed edge then sees $O(\lambda L/k)$ traffic after scaling. Paths can discard loops. This explains both the bisection advantage over a tree and the hop cost relative to a star. A random choice of a handful of isolated wormhole *pairs* with independently scattered mouths does not automatically create such a graph: incident mouths at a vertex need a real transfer path.

For nonuniform demand $F_{ij}$, the exact tree edge load directed from subtree $A$ to its complement is $\sum_{i\in A,j\notin A}F_{ij}$. For any chosen routes on any graph, sum $F_{ij}$ times each directed-edge traversal or its routed fraction. These give exact bisection rates and bandwidth–delay products by §3. They allow a local optical mesh with wormholes reserved for the long tail. A hub-and-spoke optimum in unloaded mean distance need not be feasible at the attention or motor layer's offered rate.

### How standoff changes the scaling

Keeping the standoff rule changes even propagation-limited scaling. Assume equal $a$, ample mass and spare packing volume, straight exterior signal paths at $v_s$, zero throat traversal time, and negligible processing and serialization. Charge the physical length between distinct mouths of the same switch. Treat the mouths as ideal access points with clear zones for siting; service from the exterior can add $O(a)$ per used hub. Let $R/a\gg1$, use $W$ as an upper budget with feasible unused pairs, and use $s=R/(W+1)^{1/3}$. For the uniform mean **and** diameter the optimum propagation length under this model is
$$
 \boxed{\quad \Theta\!\left(\max\{s,\ a\log(1+R/a)\}\right)\ {\rm m}.\quad}
$$
For the traffic kernels in §5, the corresponding optimal mean, up to constants at fixed $\beta$, is
$$
 \Theta_\beta\!\left(
 \mathbb E_\beta[\min(S,s)] + a\,\mathbb E_\beta[\log(1+S/a)]
 \right)\ {\rm m}.
$$
Use the same radial law for both expectations. These refine the zero-standoff answer. They describe a lightly loaded geometric network; arbitrary actual throat delay, bursts, or a specified material keep-out map require the following flow calculation.

**Lower bound.** The last-mouth/first-mouth bounds of §5 still apply. Additionally, tile space by cubes of side $a$. At most one mouth lies in a cube since its diagonal is $<2a$. Replace space by a graph of face-adjacent cubes plus the paired-mouth jumps; maximum degree is seven. A physical path of length $t$ using $j$ distinct jumps has $j\le1+t/(2a)$: between successive jumps it traverses at least $2a$ in ordinary space. A straight segment of length $l$ has endpoints connectible by at most $\sqrt3 l/a+3$ face steps. Thus all reachable endpoints lie in at most $\exp[O(1+t/a)]$ cubes, independently of $W$. Reaching a fixed fraction of $B_R$ needs $t=\Omega(a\log(R/a))$ for $R/a$ large. This proves the uniform mean bound as well as the diameter bound.

For the locality refinement, condition on a source and separation $r\le R$. Directions to allowed targets occupy at least a quarter of the sphere of radius $r$ around the source (at the outer boundary the fraction is $(1-r/(2R))/2$). A reachable cube cuts out at most $O(a^2)$ surface area for $r\gg a$. Hence reaching even half the allowed directions requires $\exp[O(1+t/a)]\,O(a^2)\gtrsim r^2$, or $t=\Omega(a\log(r/a))$ when $r/a$ is large. For $r=O(a)$, the first-mouth bound integrated over sources covers the $a\log(1+r/a)=O(r)$ term, since feasible packing gives $s=\Omega(a)$. Integrate over $r\le R$; the tail comparison from §5 applies to both increasing functions here. The maximum of the two resulting lower bounds controls their sum to a factor two.

**Construction.** Take a cubical grid of leaves of pitch comparable to $s$ with $O(W)$ total leaf and internal sites, spending only a fixed fraction of the budget on leaves. Increase the pitch to a sufficiently large constant times $a$ if needed so that each degree-nine-or-smaller tree switch can place disjoint clear zones in an $O(a)$-radius bed. Reserve separate, spaced locations for the internal switches; their physical coordinates need not follow the hierarchy since parent/child connections are wormholes. There is room with these constant choices. A cube grid maps to the ball with constant distortion by $x\mapsto x\|x\|_\infty/\|x\|_2$ about the origin (and the inverse exchanges the two norms). Radial scaling and its inverse have bounded angular derivatives on each face sector. This gives $O(s)$ leaf access, separated sites and room for a boundary collar. A balanced octree then uses $O(\log(W+1))$ hops in the worst case, each costing $O(a)$ length at the switches. Since packing bounds $W=O((R/a)^3)$, this attains the boxed diameter order. Constants can be handled with direct paths alone for small $W$.

To obtain the traffic mean, keep the physical leaf centres fixed. On their power-of-two grid indices choose a uniform cyclic shift of the dyadic partitions in each coordinate. Leaves with grid distance $d$ in cell units are separated at level $j$ with probability at most $\min(1,O(d/2^j))$, by counting possible partition boundaries. Wrapped blocks need no long ordinary wires; their children attach by wormhole. For points distance $r$ apart, $d=O(1+r/s)$. Summing split probabilities shows an expected $O(1+\log(1+r/s))$ ascent before the least common ancestor. Route the shorter of the direct path and the tree path. The expected length is at most a constant times $\min\{r,s+a[1+\log(1+r/s)]\}$. Averaging over traffic gives a single fixed shift at least as good as this expectation. For $s\gtrsim a$ this matches the two-term mean lower bound within constants. The hierarchy thus earns its place through physical transfer distance and locality, even before comparing its loaded uplinks.

**Capacity-constrained placement.** For a specified channel and demand model this last step is a flow problem as well as a geometric one. Given access cells, candidate sites, standoff radii, allowed host regions and a pair budget, enumerate valid paired mouth placements and size/power choices under the budgets. Include all permitted ordinary links and switch paths. Assign a usable capacity $C_e$ and a propagation/processing time to each directed edge; for a fixed-size store-and-forward packet of $b$ bits include $b/C_e$ in its unloaded edge time. For each source–destination demand $F_{ij}$ enumerate simple paths $\pi$ with unloaded time $T_\pi$. At each placement solve
$$
 f_{ij\pi}\ge0,\qquad
 \sum_\pi f_{ij\pi}=F_{ij},\qquad
 \sum_{ij,\pi\ni e} f_{ij\pi}\le C_e,\qquad
 \min {\sum_{ij\pi} f_{ij\pi}T_\pi\over\sum_{ij}F_{ij}} .
$$
$f$ is in bit/s. Use a shared-resource row for shared throats, fabric or duplex power. For a worst-path deadline $T$, forbid paths with $T_\pi>T$ and find the least feasible $T$ among path times. The minimum over placements is an exact finite-facility solution for these steady, splittable demands and unloaded transit objective. Unsplittable demands use one chosen path per flow. The continuum objective uses integrals over the same pair law; a net **of feasible placements** avoids rounding overlaps into fictitious hardware. §5 gives the explicit convergent finite solution for ideal continuum geometry. Fixed finite commodity flows and fixed capacities independent of link length also admit finite topology enumeration and continuous minimisation over compact admissible coordinates of each topology. If a capacity itself depends on position, retain its physical inequality in the optimisation.

Every cut $A$ must have $F(A,\bar A)\le\sum_{e:A\to\bar A}C_e$. A violation is infeasibility, with a sustained excess of $b'$ bit/s growing backlog by at least $b't$ bits after $t$ seconds. Feasible average rates alone give no deterministic worst-case queueing delay. For example an unbounded burst across a finite throat has unbounded tail delay even at very low mean rate. With explicit bursts, link schedulers and replication phases, charge their actual service/queue times in the decision's causal path. Both ideal scaling laws are then floors; they are attained as propagation scalings only while the extra terms fit the same budget. No power per site, global offered bit rate, admissible burst, useful decision deadline or curved-space transfer profile is fixed by $W,R,\beta$ or the S-level. Two systems with identical values of those symbols can realise the propagation law or accumulate an unbounded queue.

For Find 43 the operative unit is consequently a **specific decision per second**. For Find 4 the cube-root law prices access to that decision; the cut and flow equations price conducting it repeatedly. The Red Star design spends global latency on decisions that can wait and delegates those that cannot. That is a consistent architecture on both timescales.

The problem and numerical examples come from the supplied [project framing](README.md), [starting question](START.md), [terminal brief](TERMINAL.md) and [finds 4, 43, 47 and 64](sources/47-claude-orions-arm.md). The latency constants above use the original Attiya–Welch model. The geometry, counts, traffic costs and placement bounds are derived here from the stated assumptions.

---

<!-- source: astra_consensus.last.md -->

[Read the complete derivation and numerical audit](<session-scratch/xfam/out_astra_consensus_shortcuts.md>).

The report derives the latency and quorum bounds, audits the Moon, Jupiter and Dyson counts, and solves the shortcut-placement problem for uniform and locality-biased traffic. Two results depend on explicit assumptions: the S0–S7 unity test requires a decision deadline at each level, and the physical placement law models Hayward standoff as nonoverlapping clear zones. Only the requested file was written.
