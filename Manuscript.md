# Optimal adversarial fault tolerance on a square grid with fixed links

Qiwei Zhang, Weijian Liu

## Abstract

Long-range links let quantum information bypass a damaged region of a processor. Yet a fixed set of links must also carry the traffic needed for error correction. Here, we determine how many adversarial faults a square grid of $N$ qubits can tolerate after every gate layer when at most $s$ additional pairs are wired in advance. For exact storage with a common recovery rule over arbitrarily long finite times, the optimal budget is $\Theta(\sqrt N+s)$ faults per layer. A moving cut through the circuit gives the upper bound even for one logical qubit and adaptively reconfigured pairs. A fixed matching attains this order for positive-rate storage and for universal computation on encoded inputs, even against coherent attacks with memory. The construction routes each error-correction step in $O(N/(\sqrt N+s))$ layers and corrects between successive moves of a logical gate. For any fixed $\varepsilon>0$, we use $O_\varepsilon(k^{1+\varepsilon})$ physical qubits for serial access to $k$ logical qubits or $O_\varepsilon(k^{3/2+\varepsilon})$ for parallel layers. A periodic circuit protects newly prepared blocks while a classical decoder computes their corrections. Consequently, finite feedback delays increase the running time without reducing the tolerable fault count.

## I. Introduction

An adversary erases the leftmost column of a square quantum processor. At each subsequent tick it erases the next column and its predecessor. The overlap between consecutive erasures closes the route back into the part of the grid already swept. In a nearest-neighbor circuit this attack eventually destroys all entanglement with an external reference. Now install a long-range link across the strip. A qubit can escape in a single gate, but the adversary can also block that gate at the cost of one more endpoint. Only the links crossing the strip add to the cost of this attack.

The distance of a stabilizer code is the minimum weight of a Pauli operator that acts nontrivially on the encoded information without changing the syndrome [1–3]. On a two-dimensional array, geometrically local commuting checks constrain the distance and the number of encoded qubits, and exceeding the local tradeoff for stabilizer codes requires long interactions [4, 5]. In a circuit, the encoding can change after each measurement. A register can be discarded while its information survives elsewhere. Bounds on the depth of syndrome measurement [6], layouts that partition the couplings into planar layers [7], and bounds on the overhead of geometric correction modules [8] leave open how much information can cross a moving region of damage when the protocol itself chooses which checks to measure.

Threshold theorems control fault histories through assumptions on their probabilities or on the strength of the noise [9–12]. Under local stochastic noise one can compile circuits into geometrically local operations and even store quantum information at positive rate on a line [13, 14]. An adversary with a per-layer allowance can spend the entire budget on the same part of a code at every step. Breuckmann, Golowich, and Vazirani [15] showed that quantum computation can withstand almost linearly many such faults per layer with unrestricted connectivity. They asked how spatial locality constrains that budget when the encoding evolves. Fixed couplers bring a further constraint into this question. For example, Sundaresan *et al.* [16] used four links between two superconducting processors and generated Bell pairs simultaneously on two of them. Once the endpoints are chosen, syndrome extraction and logical gates must share them.

*Can a single wiring pattern protect a computation as well as a processor that can choose new long-range pairs after every layer?*

Here, we show that the two architectures have the same asymptotic fault budget. On an $m\times m$ square with $N=m^2$ qubits and at most $s$ extra pairs, the largest sustainable number of faults per layer for exact storage is

$$
b_{\mathrm{sus}}(N,s,k)=\Theta(\sqrt N+s),
 \qquad 1\le k\le \rho N, \tag{1}
$$

for a constant $\rho>0$. The upper bound holds for every nonzero logical width. The lower bound uses one fixed matching, chosen before the program is known. The same layout supports universal computation at this fault count, with the widths given in Table II. For example, $N^{3/4}$ links suffice to tolerate order $N^{3/4}$ faults per layer and to complete a correction cycle in $O(N^{1/4})$ layers.

The two sides of Eq. (1) meet at a particular time scale (Fig. 1). On a fixed graph, a sweep with a budget of order $\sqrt N+s$ can traverse the square in $O(N/(\sqrt N+s))$ ticks. Our circuit uses that same time scale for one round of correction on a block of linear distance. When $s$ is proportional to $N$, this leaves only a constant number of layers. Even with an optimal matching, some permutations of a linear number of qubits require $\Omega(\log N)$ layers of SWAPs. Only a restricted set of permutations is needed *between corrections*. We group qubits so that each group interacts with a bounded number of others. A long code permutation then becomes a sequence of short moves, each ending in a code space where correction can resume.

![A cut across a grid, the link budget and the duration of a correction cycle.](figures/figure1.svg)

**FIG. 1. Geometry of the fault budget.** (a) The shaded region has been swept. Orange sites on its inner boundary and the circled endpoint of a blue link must be guarded as the cut advances. (b) The solid curve gives the boundary scale $P=\min\{N,\sqrt N+s\}$ and the dashed curve the routing scale $d=\min\{\sqrt N,N/\max\{1,s\}\}$ for $N=2^{20}$. The vertical line marks $s=\sqrt N$. The horizontal axis gives the allowed budget, which can exceed the maximum matching size $N/2$. (c) A permutation of the code is split into generating moves. Correction after each move bounds the time during which faults accumulate. The curves show the geometric factors in the bounds, with no fitted threshold constants.

After specifying the noise and recovery criterion in Sec. II, we derive the budget from the moving cut and routing cost in Sec. III. Section IV examines finite storage times, link placement, and feedback delays. We construct addressed gates and parallel layers in Sec. V and discuss the gap between storage and computation in Sec. VI. The proofs separate the code construction (Appendices A–D), fault correction (E), the two converses (F and G), and logical access (H and I). Appendices J–L give the fixed layout and its timing. Appendices M and N implement the reference computation and memory whose general grid bounds are collected in Appendix O.

## II. Model and accuracy

### II.A. Geometry and clock

Table I summarizes the notation. The square has one qubit per site. An ordinary two-qubit gate acts on horizontal or vertical neighbors. A matching of at most $s$ additional pairs is installed once. We take $0\le s\le N$, with disjoint endpoints limiting the number installed to $\lfloor N/2\rfloor$. A tick consists of a disjoint layer of gates, including idles, followed by one fault slot. The last layer has a fault slot as well. Every installed pair can operate in either direction in one tick, and all disjoint gates can run simultaneously. The $N$ wires include data, meters, ancillas, scratch space, and unused sites. All quantum information held by the processor passes through these wires.

The physical gates are $\mathsf H$, $X$, $Z$, $\operatorname{diag}(1,e^{\pm i\pi/4})$, controlled NOT (CNOT), SWAP, reset to zero, and computational-basis measurement. The controlled-controlled-$Z$ (CCZ) and Toffoli gates used below have constant-size decompositions over this set (Sec. O.1).

For computation the classical controller is reliable. Write $\Delta$ for an upper bound in ticks on collecting and processing a record, distributing the response, and scheduling the next step. A check site can retain one classical bit and use it repeatedly to control a one-qubit gate at that site in one tick. The quantum circuit remains exposed throughout a wait. The storage circuit uses gates and resets on a fixed clock and needs no classical controller.

**TABLE I. Parameters of the physical and logical circuits.** Times count physical gate layers unless specified otherwise. Letters used locally for the arithmetic construction are defined anew in the appendices.

| Symbol | Meaning |
|:--|:--|
| $m,N$ | Side length and number of physical qubits on the square, $N=m^2$ |
| $s,b$ | Maximum number of additional pairs and number of adversarial faults allowed per tick |
| $P,d$ | Boundary scale and time available for routing a correction step, defined in Eq. (4) |
| $k,L$ | Logical width and maximum logical depth over all branches |
| $T,\Delta$ | Length of a physical time window and maximum delay per classical response |
| $t,\tau$ | Correctable deviation radius at a computational boundary and its fraction of $N$ |
| $\rho,\kappa$ | Storage rate and prefactor in the computational width bound |
| $\varepsilon,C$ | Fixed slack in the space exponent and exponent in the parallel depth bound |
| $p,F_{\mathrm e}$ | Inner boundary size of a wire order and entanglement fidelity after recovery |

### II.B. Faults after each layer

The adversary may act jointly on any $b$ wires and a private quantum memory after each layer. The affected sites carry no flags. All schedules, physical outcomes, and control decisions in the construction may be public. The adversary can use this information and its own earlier outcomes. Its memory is initially independent of the input and any private coins of the controller.

We prove achievability for the larger class of fault instruments with Kraus operators

$$
E_{\nu j}=\sum_{\operatorname{wt}(P')\le b}P'\otimes B_{\nu jP'},
 \qquad \sum_{\nu,j} E_{\nu j}^{\dagger}E_{\nu j}=I. \tag{2}
$$

Here $P'$ ranges over phase-free Pauli words, $\operatorname{wt}$ counts their nonidentity factors, and $B_{\nu jP'}$ acts on the adversary's memory. The adversary observes $\nu$, and $j$ indexes Kraus operators for that outcome. The weight bound applies separately to each term. The union of their supports may cover the array. Our upper bounds need only a sequence of Pauli words chosen before the run.

In the support convention of Ref. [15], a term in the channel expansion of Eq. (2) has a Pauli word on the ket and another on the bra. Their joint support contains at most $2b$ wires. Thus the termwise comparison on a common circuit costs at most a factor of two in the support bound (Ref. [15], Definitions 3.21 and 3.29 and Lemma 3.30). The support of a whole Kraus operator may still span the array.

### II.C. Logical operations and recovery

A program on $k$ positions supplies a disjoint layer before it is executed and may choose the next layer from earlier logical outcomes. Each branch has at most $L$ layers. We allow $\mathsf H,X,Z,\mathrm{CNOT}$, and Toffoli at arbitrary addresses, preparation in the computational or Hadamard basis, computational-basis measurement, reset, and discard. Hadamard and Toffoli give computational universality by real-amplitude simulation [17, 18]. We implement the listed operations exactly on arbitrary complex inputs.

An unknown input arrives encoded and may be entangled with an external reference $E$. The input embedding $\mathcal E_{\rm in}$ and a common mathematical output recovery $\mathcal D_{\rm out}$ are fixed by the prescribed ports and width. The recovery can use the clock and classical record. It is independent of the requested program. These are the only uncharged quantum interfaces. The circuit prepares all internal states from noisy resets.

Let $\mathcal U$ be the ideal instrument, including a classical register for requested outcomes, and $\mathcal P_{\mathcal U}^{\mathcal A}$ the physical simulation under attack $\mathcal A$. Exactness means that for every input state $\omega$,

$$
\big[(\mathcal D_{\rm out}\circ\mathcal P_{\mathcal U}^{\mathcal A}
       \circ\mathcal E_{\rm in})\otimes{\rm id}_E\big](\omega)
     =(\mathcal U\otimes{\rm id}_E)(\omega). \tag{3}
$$

Tracing out the private memory and unrequested records leaves the same unnormalized output for each requested outcome. Thus Eq. (3) fixes both the probability of an outcome and its conditional quantum state.

For an encoding isometry $V$ the radius-$t$ deviation space is the span of $P'V|\psi\rangle$ over all allowed logical vectors and Pauli words of weight at most $t$ on the active wires in total. Unused logical positions start at zero. Appendix E constructs a common decoder on this span, including coherences between error sectors. An input already in this space is allowed, with $\omega$ in Eq. (3) interpreted as its decoded marginal and $\mathcal E_{\rm in}$ omitted. At the output the active memory again lies within radius $t$. A compatible computation can therefore continue directly, taking the existing deviation as its input error. The syndrome, auxiliary systems, and adversary may be correlated at this join.

## III. Fault tolerance with fixed links

### III.A. A common layout for memory and computation

Define the geometric scales

$$
P=\min\{N,\sqrt N+s\},\qquad
 d=\min\{\sqrt N,N/\max\{1,s\}\}=\Theta(N/P). \tag{4}
$$

For storage, $b_{\mathrm{sus}}$ denotes the maximum integer budget for which one layout and one schedule work at every finite horizon, with a prescribed recovery rule. The schedule may be interrupted after any tick.

**Theorem 1 (fixed links).** Fix $\varepsilon>0$. For every sufficiently large square $N$ and every integer $0\le s\le N$, a public matching of at most $s$ extra pairs supports each mode in Table II. The matching depends only on $N,s,\varepsilon$. There exist positive constants $c,\kappa,\rho,\tau,C$, independent of $N,s,\Delta,L$ and the storage time, for which all three modes tolerate $b=\lfloor cP\rfloor$ faults after every layer in the sense of Eq. (2) and initial deviations of radius $t=\lfloor\tau N\rfloor$. Computation obeys Eq. (3).

**TABLE II. Achievable widths and running times on one square.** Each row charges the full array, including inactive sites. The two per-operation computation costs refer to initialized registers. The last column includes initialization and output processing for a program of logical depth $L$.

| Mode | Logical width | Physical ticks per operation | Total ticks |
|:--|:--|:--|:--|
| Storage | $k\le \rho N$ | $O(d)$ per period | Any prescribed $T$ |
| Serial access | $k\le\kappa N^{1/(1+\varepsilon)}$ | $O((d+\Delta)\log^2 N)$ per addressed gate | $O((L+1)k(d+\Delta)\log^2 N)$ |
| Parallel access | $k\le\kappa N^{1/(3/2+\varepsilon)}$ | $O((d+\Delta)\log^C N)$ per disjoint layer | $O((L+1)(d+\Delta)\log^C N)$ |

Conversely, exact preservation of $k>0$ unknown qubits through $T\ge1$ ticks requires

$$
b\le\min\left\{\frac{N-k}{4},\quad
 \frac{N-k}{4T}+2\left(1-\frac1T\right)(5\sqrt N+s)\right\}. \tag{5}
$$

This bound holds even if the processor chooses up to $s$ new distant pairs at each tick using instantaneous classical feedback. It also applies to every $T$-tick window reached with positive probability on the fault-free maximally mixed input during a bounded-duration exact implementation of a logical unitary.

The construction uses separate regions of the square for the three modes, one mode at a time. The adversary may concentrate the entire fault budget on the active region. Choosing the square just large enough for width $k$ gives $O_\varepsilon(k^{1+\varepsilon})$ physical qubits for serial access and $O_\varepsilon(k^{3/2+\varepsilon})$ for parallel access. Constants can depend on $\varepsilon$. If $s\le N^{1-\xi}$ for fixed $\xi>0$, the serial cost falls to $O_\xi((d+\Delta)\log N)$ per addressed gate, with constants allowed to depend also on $\xi$.

Preprocessing and global classical work per logical layer are deterministic and polynomial in $N$ for fixed construction parameters. This count excludes the logical program's own classical computation and repetitions of a preinstalled local schedule. Waits can be fixed in advance or chosen from delivered records, with any finite common upper bound over the branches of a given program.

### III.B. How a cut through the circuit bounds the fault count

To see why the duration enters Eq. (5), order the wires by columns. At any prefix ending $j$ sites into a column, at most $j$ sites in that column and $m-j$ in its predecessor touch the complement. The inner boundary therefore contains at most $m$ sites. Extra links add at most one endpoint each. An adversary that repeatedly erases the boundary can spend its remaining budget on advancing the cut.

Consider first a fixed graph. Completely depolarize the old boundary and each newly swept wire. On a refined measurement history, a depolarized wire can be split into a bra and a ket. After the sweep, if only $u$ wires remain across the cut, the map from the input to the output factors through a space of dimension at most $2^u$. Its entanglement fidelity on $k$ qubits is at most $\min\{1,2^{u-k}\}$ [19]. Averaging over histories preserves this inequality. Since complete depolarization is a Pauli mixture, at least one predetermined Pauli pattern does as much damage. Appendix F derives the resulting bound for approximate recovery.

Exact recovery gives a stronger conclusion. Fix a nonzero fault-free trajectory through the window. For each allowed Pauli pattern $E$, let $K_E$ be the unnormalized map to the end of that window on the same trajectory. After undoing the target unitary, the recovered identity channel has a rank-one Choi matrix [20]. Every positive branch contribution lies on its ray. For every pair of admissible patterns $E,F$, the common suffix of the computation therefore gives

$$
K_F^\dagger K_E\in\mathbb C I. \tag{6}
$$

This is the Knill–Laflamme condition [2] on the selected trajectory. In particular, the argument can use the actual gates on that trajectory even though each physical attack is fixed in advance.

Four regions now advance through the wire order (Fig. 2). Guarding both sides of every mismatched gate leaves a separate set of quantum indices entering each region. In Eq. (6), one pattern acts on the indices entering one region and the other acts on those entering a second region. The two regions together form a correctable erasure. Repeating the argument for the remaining pair and applying the entropy proof of the quantum Singleton bound [21] gives Eq. (5). The factor of four comes from pairing two fault patterns in the error condition and using two disjoint correctable erasures. Appendix G treats arbitrary adaptive instruments and variable numbers of links. At $T=1$ the result reduces to $k+4b\le N$, as expected for correction of $b$ arbitrary errors. Circuit versions of the Singleton bound also arise for stabilizer circuits [22]. Here each slot has its own support constraint.

![Four advancing regions and a test of guards on the two sides of a crossing.](figures/figure2.svg)

**FIG. 2. Four moving regions in the exact converse.** (a) Each row shows one stage of the proof in wire order. The four shaded regions advance into the uncolored intervals, leaving at most five changes of color. The middle row persists for two ticks because the second tick has no capacity to advance. Regions 1 and 2 form one correctable erasure and regions 3 and 4 the other. (b) A gate crossing a boundary can reconnect the two sides through either incident wire segment at a mismatched operand. The two crosses mark the required cuts. (c) In the 49-wire test, the bars count schedules with a surviving connection among 262,144 schedules. Guarding both segments removes all such connections. The test counts tensor-network paths, independently of gate amplitudes.

### III.C. Which permutations must be fast?

A correction period of duration $O(d)$ accumulates at most $O(db)=O(cN)$ new faults when $b\le cP$. This is a useful estimate only if a fault introduced early in the period has bounded spread. A SWAP transports a Pauli error without increasing its weight. A disjoint gate layer surrounded by SWAPs spreads a one-wire operator to at most two wires over any subinterval. A bounded number of such layers increases support by at most a constant factor, irrespective of the distances traveled.

It is tempting to use a general permutation network for every layer. Routing via matchings, hierarchical architectures, and distributed quantum circuits provide several ways to organize this traffic [23–26]. For a square with a matching of at most $s$ extra links, the optimal worst-case SWAP time on a fixed positive fraction of the sites is

$$
t_{\rm perm}(N,s)=\Theta\!\left(d\,\frac{\log(2N)}{\log(2+d)}\right). \tag{7}
$$

The construction in Appendix J partitions the square into tiles. One endpoint serves an entire column of a tile by reversing the path formed by two columns and their joining link. A second set of links rotates the address bits of the tiles so the first set can be reused. For the lower bound, it suffices to record the local segments between successive traversals of extra edges. Counting these records limits how many permutations a short schedule can realize.

Equation (7) gives $O_\xi(d)$ time for $s\le N^{1-\xi}$, but $\Theta(\log N)$ for $s=\Theta(N)$. At the latter density an uncorrected permutation would exceed the constant time available between refreshes. The distinction between general routing and routing the checks of a particular code also arises in syndrome-extraction circuits [27].

For $s\le\sqrt N$ the ordinary square already meets the routing bound. For $s>\sqrt N$ we use symmetries of the covering space on which the code is defined. Projecting onto a smaller cover groups the physical wires into paths with $O(d)$ slots each. Incidences between faces project to incidences on the smaller cover, so each group has a bounded list of neighbors. For each neighbor we reserve a distinct port along the path. Lemma J.2 routes any matching within groups or between neighboring groups in $O(d)$ ticks. A global symmetry of the cover factors into $O(\log N)$ generators drawn from a bounded list. Each generator preserves the code, so we can refresh all blocks before applying the next one. Appendix L chooses the two cover sizes to fit both the link count and the number of sites. The longest interval without correction is consequently $O(d)$ ticks even at linear link density.

## IV. Storage time, placement, and feedback

### IV.A. The crossover from passive to active storage

For a prescribed horizon $T$ let $b_{\max}(N,s,k,T)$ be the best integer budget over layouts and storage protocols. Uniformly for $1\le k\le\rho N$,

$$
b_{\max}(N,s,k,T)=
 \Theta\!\left(\min\{N,\sqrt N+s+N/T\}\right). \tag{8}
$$

The same scaling holds if every branch runs for exactly $T$ ticks and the only requirement is unconditional entanglement fidelity $F_{\mathrm e}>1/2$ against every attack. Here $F_{\mathrm e}$ is the overlap obtained by encoding, storing, and recovering half of a normalized maximally entangled state, summed over all records and averaged over the protocol's randomness. The fixed-graph bound in Appendix F applies directly to this average.

For short times the processor can remain idle. A positive-rate code with linear distance tolerates a number of faults proportional to $N$ in total, giving the $N/T$ term. For longer times the circuit extracts the syndrome coherently, computes a partial correction reversibly [28], writes it to the data, and resets its workspace. Let $v$ be the minimum weight of an incoming Pauli modulo stabilizers. The ideal decoder contracts the bit-flip and phase-flip sectors separately. Moving only the *new* faults through the remainder of the period gives

$$
v_{\mathrm{next}}\le \tfrac14 v+C_0db, \tag{9}
$$

where $C_0$ bounds the routed duration and propagation factors. Choosing $c$ sufficiently small makes a fixed linear radius invariant. At an intermediate tick the recovery inverts the known ideal prefix of the period before decoding. Appendix N proves both statements, including coherence between Pauli terms. Comparing the passive and active budgets gives the crossover $T\asymp N/P$ in Fig. 3(a).

Positive-rate quantum memories have been studied using expander and sparse-check codes [29, 30], and autonomous local correction has been developed for topological memories [31, 32]. In Eq. (9) the decoder itself occupies faulty wires. This makes a fixed amount of progress on each syndrome sufficient. A bounded number of decoding iterations also underlies single-shot storage with reliable classical processing [33]. Under independent erasures one must account for rare losses of the full register [34]. In Eq. (8) the constraint on each layer makes the geometry of a sequence of smaller losses decisive.

### IV.B. Why placement matters

Concentrating the endpoints can eliminate the long-time gain in Eq. (8). Suppose they all lie in a corner square of side $a=o(m)$ with $u=a^2$ sites. Order the remaining sites by columns and leave the corner last. Before reaching the corner, a prefix has at most $m$ sites on the ordinary column cut and at most $2a$ more beside the corner. No extra link crosses it. With $b\ge2m+2a$ the adversary can erase the old boundary and sweep $m$ new sites per tick, shortening the final step as needed. Within $m$ ticks at most $u$ quantum indices remain. For $k>u$ this gives $F_{\mathrm e}\le2^{u-k}\le1/2$. For example, a corner with $a=\lfloor m^{3/4}\rfloor$ can hold $\Theta(m^{3/2})$ links, yet the sustainable positive-rate budget remains of order $m$.

![Time dependence of the budget and two link placements with identical counts.](figures/figure3.svg)

**FIG. 3. Storage time and endpoint placement.** (a) The solid, dashed, and dotted curves give $\min\{N,\sqrt N+s+N/T\}$ at $N=2^{20}$ for $s=0,2^{14},2^{18}$, respectively. Each falls as $N/T$ before reaching the boundary scale, up to constant factors. (b) In the left grid the extra links cross the cut. In the right grid the same number of links lies inside the shaded corner, which the sweep visits last. The remaining corner can carry at most $a^2$ qubits. The drawings illustrate placement, and the curves are analytic scales from Eq. (8).

### IV.C. Correction while the decoder is still working

An unknown state already close to the code space can wait under Eq. (9). A fresh preparation is harder. Projecting a product state onto check eigenspaces can give a syndrome of linear weight even on a fault-free run. Until a global calculation selects a Pauli correction $F$, applying a decoder designed for small errors about the zero syndrome can change the state.

Single-shot correction uses redundancy in the checks to control the effect of an inaccurate report [35–37]. Single-shot preparation has the additional task of choosing a consistent target sector [38]. We use the stored syndrome of Han and Liu (Ref. [39], Lemmas 4.3 and 6.13). Each site retains its first measured bit. Write $y_0$ for this vector, padded with zeros on the other checks, and $\sigma$ for the syndrome map. During a wait the ideal meter string for a Pauli deviation $P'$ about the pending state is

$$
u=\sigma(P')+e_F,\qquad e_F=\sigma(F)+y_0,\qquad
 \operatorname{wt}(e_F)=O(db). \tag{10}
$$

The sums are binary. The discrepancy $e_F$ is small even when the stored string is inconsistent with every exact syndrome. It recurs in every period. A bounded-depth decoder with bounded fan-out changes at most $O(\operatorname{wt}(e_F))$ output bits in response. Hence the period obeys $v'\le 2\gamma v+C_1db$, where $\gamma<1/2$ is the contraction in each sector and $C_1$ is independent of the delay. Iterating gives a residual at most $(2\gamma)^jv_0+C_1db/(1-2\gamma)$ after $j$ periods. The controller can finish at any point in a period (Fig. 4).

![Acquisition, repeated local correction and the final Pauli write during delayed global processing.](figures/figure4.svg)

**FIG. 4. Protecting a freshly measured block.** The global controller computes $F$ from the first reported syndrome while the quantum circuit repeats a fixed period. Each check site retains its bit of $y_0$ and adds it to the corresponding meter after each fresh extraction. The three periods illustrate the timing. Only quantum scratch is reset. After the response arrives, the circuit finishes the current period, applies $F^\dagger$, and releases the stored bits. All quantum wires, including those used in the final write, face faults at every tick.

A controller using Pauli frames or decoding successive windows may have to keep pace with new reports [40, 41]. Here the waiting periods generate no further global request. Rounding a wait up to a full period adds $O(d)$ ticks, so the cost per response is $O(d+\Delta)$. Appendix K proves the bound on every retained block and establishes Eq. (3) for each requested outcome after summing over unrequested records.

### IV.D. Finite checks of the proof mechanisms

In the four-region test of Fig. 2(c), a path of 49 wires carries at most one extra pair in each of the two layers that can cross a color boundary. We enumerated 512 choices for each layer. Guarding only the incoming segments left a connection in 262,016 of the 262,144 schedules. Guarding only the outgoing segments left one in 252,800. With both guards the count was zero. The smaller three-wire example in Sec. G.2 shows how a single missed segment suffices.

The routing test exhausts 40,320 permutations on eight product slots and 651,698 combinations of port locations and permutations on pairs of paths of up to four sites each. A seven-qubit Steane block [42] gives a separate test of Eq. (10). All 5,120 phase comparisons during the specified waits agreed with the intended logical zero, including 4,096 with an inconsistent stored report. These counts test the cut, the swaps, and the retained bits directly. The distance and expansion estimates for growing blocks enter through Appendices A and E.

## V. Universal gates on protected blocks

### V.A. Selecting an address by a trilinear phase

If $s$ is proportional to $N$, an adversary can corrupt every wire of a small ancillary register in one tick. In particular, an auxiliary register of sublinear size cannot be the sole carrier of an unknown qubit at any tick boundary. We use a bounded number of blocks of length $\Theta(N)$, each with bounded check weight and linear distance.

Asymptotically good quantum low-density parity-check (LDPC) codes combine positive rate with linear distance [43, 44]. Efficient decoders can correct a linear number of adversarial errors [45]. Protecting a block still leaves the problem of addressing the qubits inside it. Our binary Calderbank–Shor–Steane (CSS) blocks [42, 46] use cubical complexes and their covers, building on the expansion and local testability of Refs. [47–49]. The nine directions of the complex index the checks and gates inside a block. The physical processor remains two dimensional.

A code that detects arbitrary single-site errors cannot support a universal set of transversal gates [50], and spatial locality further restricts constant-depth gates on topological stabilizer codes [51]. One can interleave transversal gates with correction [52] or use single-shot code switching [53, 54]. Our starting point is a diagonal three-block phase. The construction uses the projective coordinates and determinant identities of Li *et al.* [55], who obtained parallel addressable non-Clifford gates on good quantum LDPC codes. Addressable transversal $T$ gates are also known [56]. Here the phase must act correctly on the entire superposition produced by a noisy preparation.

To see what this entails, let $W_1,W_2,W_3$ be bounded-dimensional spaces of binary labels prepared inside three large blocks. The operations $D_i$ and $C_j$ add linear images of the first two labels into target blocks. The phase $(-1)^\Phi$ on the targets and the third block obeys

$$
\Phi(D_i x,C_j y,z)=\delta_{ij}\,T_{\rm form}(x,y,z)
 \quad\text{for all }(x,y,z)\in W_1\times W_2\times W_3, \tag{11}
$$

with $T_{\rm form}$ a nonzero binary trilinear form, denoted by $T$ in Appendix H. The Kronecker delta selects the requested address. A uniform coset state absorbs the parts of a label on which the form vanishes. Once each argument has been reduced to a qubit, fixing the third to one turns Eq. (11) into a controlled phase between the memory and an auxiliary qubit. Hadamards convert this into a coherent read. Addition in the opposite direction writes the qubit. Three alternating controlled additions exchange it with the addressed position and leave the other positions untouched (Sec. H.3).

The number of usable addresses follows from a property of the projective line over a field of even order $q$. A projective transformation is determined by the images of three distinct points. There are $q^3-q$ possibilities. Taking $\lfloor q^\alpha\rfloor$ functions at each point gives $\lfloor q^\alpha\rfloor^3$ products. We impose $O(q^2)$ linear constraints on one family so its products vanish on triples with repeated points. This extends the sum over distinct triples to an unrestricted sum. For $2/3<\alpha<1$ the remaining rank is $\Omega(q^{3\alpha})$ in a block of length $\Theta(q^3)$.

One must still prepare the spaces on which Eq. (11) holds. Summing the cover permutations maps the large label space into one pulled back from the fixed base. Over a binary field the square of this sum is zero, since the group has even order. It cannot serve as a projector. Instead we prepare its image by additions and corrected Fourier measurements. The multipliers $D_i,C_j$ make the sum over each fiber equal to $\delta_{ij}$ times the base weight. This recovers the nonzero weighted cup product on the prepared image spaces. Appendices A–D establish the required pairing, and Appendix H proves the identity on every label reached by the preparation.

### V.B. From one address to an entire layer

Serial access uses $O(\log N)$ protected block operations per gate before the generator decomposition of Sec. III.C. To apply disjoint gates in parallel we arrange logical positions on a grid of fixed dimension $s_0$. The key operation couples a source line to a target line through a chosen permutation matrix $P_{\rm line}$. For binary arrays $x,y$ the phase is $(-1)^{(P_{\rm line}x)^\top y}$. A Fourier measurement of the source, followed by an outcome-dependent translation and Hadamards on the target, transfers $x$ to $P_{\rm line}x$ coherently.

Every permutation of the logical grid decomposes into $2s_0-1$ stages of line permutations. After aligning operands by role, a coordinatewise gate and the reverse transfers complete the layer. Appendix I constructs the independent line coefficients from several copies of the three-point pairing. For $3s_0+2$ levels with one prime per level, the physical block length grows as $q^{3(3s_0+2)}$ and the number of positions as $q^{2s_0\nu}$, with $\nu<3\alpha$. The space exponent is therefore

$$
\frac{3(3s_0+2)}{2s_0\nu}
 =\frac{9}{2\nu}+\frac{3}{s_0\nu}. \tag{12}
$$

Taking $\alpha$ close to one, $\nu$ close to three, and $s_0$ sufficiently large gives the exponent $3/2+\varepsilon$ in Table II. When a level splits into two factors to fit the layout, the product $Q=q_1q_2$ replaces $q$ in both size estimates (Sec. L.1). The number of block operations per layer is polylogarithmic in $N$. In both modes each generator ends at a protected boundary. Its $O(d+\Delta)$ ticks include routing and any wait for the next instruction. Appendix L combines these estimates on disjoint subsquares of a single array, completing the constructive part of Theorem 1.

### V.C. Comparison at a linear link budget

For $s=\Theta(N)$, Table II gives a constant fraction of adversarial faults per layer. Table III compares parallel circuits on the common encoded unitary task at instantaneous feedback. A bound on faults as a fraction of the array has to be read together with the number of physical qubits used to represent $k$ logical ones.

**TABLE III. Two sufficient resource bounds for parallel circuits.** The rows use their respective physical widths $N$ and a common logical width $k$. The first specializes Theorem 7.1 of Ref. [15] to a qubit alphabet and zero gap parameter. The second uses Theorem 1 with a linear number of links. The support conventions agree up to the constant in Sec. II.B for the termwise comparison. The constant $c'>0$ can depend on the lower bound on $s/N$. Both space bounds hold for any fixed $\varepsilon>0$.

| Construction | Connectivity | Physical width | Tolerated faults per layer | Depth factor per logical layer |
|:--|:--|:--|:--|:--|
| Breuckmann, Golowich, and Vazirani [15] | Unrestricted pairs | $O_\varepsilon(k^{5+\varepsilon})$ | $N\,2^{-O(\sqrt{\log k})}$ | $2^{O(\sqrt{\log k})}$ |
| Theorem 1, parallel mode | Square and a fixed matching | $O_\varepsilon(k^{3/2+\varepsilon})$ | $\lfloor c'N\rfloor$ | $O_\varepsilon(\log^C N)$ |

Under local stochastic noise, constant space overhead and logarithmic or nearly logarithmic time overhead are possible [39, 57]. Concentrated damage changes the cost of an address. In the present construction the auxiliary space for selecting a single position occupies a linear-size block even when all other positions are idle.

### V.D. Classical input and output

**Corollary 1.** A program starting from $|0\rangle^{\otimes k}$ and ending in classical outcomes has its ideal joint output distribution at the costs of Table II, with no ideal quantum interface.

*Proof.* Starting from noisy product resets, prepare the zero memory by successively adding the images in Sec. H.3 or by the zero-fiber construction of Sec. I.3. Load any classical input bits with $X$ gates. Copy the requested output bits into protected zero registers and measure the copies. The instrument identities of Secs. E.6–E.7 and Appendix K give the ideal probability of each decoded history, including the last measurement. Once the outcome is in the reliable record, discarding the remaining quantum state preserves these probabilities through the last fault slot. Initialization and readout are included in the total times in Table II. $\square$

## VI. Discussion and outlook

A square grid imposes a cost on both the adversary and the processor. The adversary has to keep a moving boundary closed. Our construction moves a linear number of qubits through the available connections in one correction period, keeping the accumulated damage within the correctable radius of a block. The resulting bounds have the same dependence on $\sqrt N+s$. In particular, a constant fraction of adversarial faults per layer requires a linear number of additional links, and a matching already suffices.

What matters about a long logical operation is where it can pause for correction. At high link density, the longest SWAP routes take logarithmically many layers. Charging all their faults to one correction round would cost a logarithmic factor in the guaranteed budget. Code symmetries supply intermediate stopping points. The stored syndrome lets the circuit pause immediately after projecting a fresh block. Even an inconsistent report supplies a local reference close to the syndrome of the pending correction.

For $s=o(N)$, independent errors at a fixed nonzero rate typically exceed this count in a single layer. For a hardware comparison, the relevant quantities are the number of disjoint links that can operate concurrently, the duration of those gates relative to a local layer, and the time for which a check site can retain a reliable bit. A direct test of the waiting protocol would vary the response delay at fixed injected faults per period and measure the residual syndrome after the pending correction is applied.

Can one close the gap between positive-rate storage and the parallel width in Table II? Equation (12) locates a concrete cost in our construction. Three levels per logical direction furnish nearly two independent address indices. A pairing with the same line operations and fewer levels would improve the exponent. A second question concerns approximate recovery at low rate. Appendix F obtains the optimal order for private adaptive links at positive rate, but its bound weakens for $k=o(N)$. Controlling the surviving quantum indices of a privately chosen link would extend the one-qubit converse beyond exact recovery.

## Data and code availability

The accompanying repository contains the figure source and eight verification programs. They generate the finite instances and negative controls used in Sec. IV.D and the appendices. No external data files are required.

## Declaration of AI assistance

The authors used OpenAI GPT-6.3 Astra to assist with drafting and editing the manuscript, checking references and mathematical arguments, and preparing the figures and verification materials. The authors take full responsibility for the accuracy, integrity, and originality of the manuscript, including its proofs, citations, and code.

## Appendix A. Nine tree directions and uniform protection

All five block types in Theorem H.1 use the same nine-dimensional cubical complex. A qubit belongs to a degree-three cochain, with checks on two- and four-dimensional faces. This choice leaves the neighboring differentials needed in Sec. E.8 and makes the cup product of three logical labels a top-degree cochain. The latter gives the local phase circuit in Sec. H.8.

We use the arithmetic construction of Chen, Huang, Liu, and Tang (CHLT) [49, Sec. 4.2 and Appendix A] and the coding theorems of Gay and Jeronimo (GJ) [48, Theorems 4.12 and 13.1]. Two features of the cover enter the gate construction. The varying level supplies a projective group acting on the lifts of each cube. A fixed character at a ramified place cancels the scalar acquired by a determinant along an edge in (B1). Lemmas A.1 and A.2 verify the incidence and spectral hypotheses for the cover with both conditions imposed.

### A.1. Code parameters and degree profiles

The number of logical addresses will grow with a field size $q$. We first fix the local code dimensions and the field used to encode physical qubits. Given the integer $d$ of Sec. C.4, choose a multiple $h\ge8$ of four with $2^h\ge72d+24$. For an integer $M_0$ to be fixed below, put

$$
\begin{gathered}
 H=2^h,\qquad \ell=(H-4)/6,\qquad p=H/2-4,\\
 \mu_i=2h(M_0+i),\quad s_i=2^{\mu_i},\quad n_i=s_i+1,\quad
 e_i=\frac{s_i-1}{H+1}\qquad (1\le i\le9).
 \end{gathered}
$$

A **profile** $\mathbf d=(d_i)$ specifies homogeneous degrees $d_i e_i$ in the nine directions. The integer $e_i$ is well defined because $s_i$ is a power of $H^2$. A scalar added to a profile increments every entry. Partition the directions into triples and define

$$
B_a=\{3a-2,3a-1,3a\},\qquad
 b_{ai}=\begin{cases}1&i\in B_a,\\3&i\notin B_a,\end{cases}
 \qquad (\Delta_1,\Delta_2,\Delta_3)=(3d,3d,0).
$$

The source and target profiles of type $a$ are respectively

$$
d^{\rm src}_{ai}=\ell-\Delta_a+b_{ai},\qquad
 d^{\rm tgt}_{ai}=\ell+b_{ai}.
$$

The third source and target coincide. For all five profiles $\ell-3d\le d_i\le\ell+3$, and therefore

$$
0<d_i e_i<s_i-1,\qquad
 \epsilon\le\frac{d_i e_i+1}{n_i}\le1-\epsilon,\quad
 \epsilon=\frac1{12}.
$$

The ratio is the convex combination of $d_i/(H+1)$ and $1/2$ with respective weights $(s_i-1)/(s_i+1)$ and $2/(s_i+1)$. Both $s_9/s_1$ and $n_9/n_1$ are bounded by $\tau=2^{16h}$.

Take $C=C(9,\tau)$ from Sec. 12 and Eq. (13.1) of Ref. [48] and set

$$
\rho=\frac19\left(\frac{\epsilon}{2^9 C\tau}\right)^9,\qquad
 \lambda_0=\lambda_0(9,\rho,\tau)>0,
$$

as in Theorem 4.12 of Ref. [48], with $\lambda_0 L_{\rm GJ}\le1/2$ for the constant denoted $L$ in Sec. 8 of Ref. [48]. These constants are independent of $M_0$. Choose $M_0$ sufficiently large that $2/\sqrt{s_1}\le\lambda_0$, $\mu_9<2\mu_1$, and Appendix D applies. Take nine monic binary irreducibles $p_i(t)$ of degrees $\mu_i$ as in that appendix. In particular the products $P_a=\prod_{i\in B_a}p_i$ satisfy the coprimality used in Sec. B.4.

Put $n_\Delta=\sum_i\mu_i/2$, an even integer. Fix an auxiliary irreducible of even degree $d_{\rm aux}>\max\{\mu_9,4n_\Delta+2\}$. Work in a fixed finite field $\mathbb E$ of characteristic two containing all $\mathbb F_{s_i^2}$, $\mathbb F_{2^{d_{\rm aux}}}$ and the fixed scalars used below. The remaining parameter is the even integer

$$
r>\max\{d_{\rm aux},18\mu_9\},\qquad q=2^r.
$$

Any irreducible over $\mathbb F_2$ of degree $r$ gives the protection proved here. For addressing, choose the minimal polynomial of $\tau_0^2$ for a node $\tau_0\in\mathbb F_q$ satisfying Theorem C.1. The field $\mathbb F_q$ enters the classical construction of the maps. Each physical field coordinate still occupies $[\mathbb E:\mathbb F_2]$ qubits.

### A.2. The fixed character and the principal cover

Set $t=1+y$ in the notation of CHLT. Let $\varphi$ act on $\mathbb F_4(t)$ by squaring the constants and fixing $t$. The quaternion algebra has elements $f+gZ$, $f,g\in\mathbb F_4(t)$, with relations and reduced norm

$$
Z^2=t,\quad Zc=\varphi(c)Z,\quad
 \operatorname{Nrd}(f+gZ)=f\varphi(f)+t g\varphi(g).
$$

At each $p_i$ let $\mathscr T_i$ be the tree of homothety classes of rank-two lattices over the local valuation ring. Its neighbors at a vertex correspond to the $s_i+1$ lines in the reduction of a lattice. Write $\mathscr T=\prod_i\mathscr T_i$. At these even-degree places the integral splitting is

$$
\iota(f+gZ)=
 \begin{pmatrix}f&tg\\ \varphi(g)&\varphi(f)\end{pmatrix}.
$$

If a residue class of $t$ is $z^2$, the reduction of $\operatorname{diag}(1,z)\iota(f+gZ)\operatorname{diag}(1,z)^{-1}$ has off-diagonal entries $zg,z\varphi(g)$. The square root is needed only in the residue field. We specify a further fixed change of basis in Sec. B.1. The algebra is a division algebra. After clearing denominators the two terms of a nonzero norm expression have different degree parities whenever both terms occur.

By Lemma A.4 of Ref. [49, Eqs. (23)–(24)], the projective subgroup $\Gamma$ generated by the norm-$p_i$ elements with monic $f$ acts simply transitively on vertices. Its elements have representatives $f+gZ$ with $f,g\in\mathbb F_4[t]$, $f$ monic, $\deg g<\deg f$, and norm a product of the $p_i$. Write $o$ for the base vertex. Let $\operatorname{col}$ be the vector of the nine norm valuations modulo two, and let $\Gamma^0$ be its kernel. For $w=[f+gZ]$ define

$$
\psi(w)=f(0)\in\mathbb F_4^\times,\qquad
 \chi(wo)=\psi(w)^{-1}.
$$

The value $\psi(w)$ is independent of the representative. The norm is a unit at $t=0$, and scalar changes between two such representatives are binary rational functions of valuation zero there, hence have residue one. The scalar coefficient of a product is $ff'+t g\varphi(g')$, so $\psi$ is multiplicative. Thus a right step $w\mapsto w\alpha$ has $\chi(wo)/\chi(w\alpha o)=\psi(\alpha)$. The character is the residue at the ramified place $t=0$ in the monic normalization.

Let $\pi_r:\Gamma\to\operatorname{PGL}_2(\mathbb F_q)=G=\operatorname{SL}_2(\mathbb F_q)$ denote reduction at the degree-$r$ place, with the unique determinant-one normalization. Define

$$
\Lambda_0=\Gamma^0\cap\ker\psi,\qquad
 \Lambda_r=\Lambda_0\cap\ker\pi_r,\qquad
 X_0=\Lambda_0\backslash\mathscr T,\qquad
 \widehat X_q=\Lambda_r\backslash\mathscr T.
$$

**Lemma A.1 (levels and stars).** The projection $\pi:\widehat X_q\to X_0$ is a regular cover with group $G$. Vertices of the principal cover have coordinates $(\operatorname{col}(w),\psi(w),\pi_r(w))$. The deck action is left multiplication on the last coordinate. For each face, projection to either quotient bijects the cofaces of a lift with the cofaces downstairs. We refer to this as preservation of the upper star. The principal cover is regular in the sense of Definitions 4.1–4.2 of Ref. [48], and its number of cells of direction set $I$ is

$$
3|G|\,2^{9-|I|}\prod_{i\in I} n_i.
$$

*Proof.* Apply Lemma A.2 and Appendix A.4 of Ref. [49] to the norm-one group, leaving any chosen tree place $p_j$ unrestricted. This group is a simply connected inner form of $\operatorname{SL}_2$ and is split and noncompact at $p_j$, as required for strong approximation [58, Theorem 3.1]. In addition to the monic open condition at infinity and the desired reduction at the varying place, prescribe the residue $f(0)=u$ at $t=0$. This is a nonempty open condition on integral norm-one units, since each $u\in\mathbb F_4^\times$ itself has norm one. The varying reduction lifts through the integral splitting by lifting elementary matrices. At the other selected tree places one may simultaneously prescribe any nonempty open sets in their determinant-one groups. Elsewhere impose integrality as in CHLT. The resulting global element belongs to $\Gamma^0$ by the norm-one description following Eq. (24) of Ref. [49].

This proves surjectivity onto $\mathbb F_4^\times\times G$ within $\Gamma^0$. Since the nine generator sets realize all color steps, the three coordinates together are onto and their joint kernel is $\Lambda_r$.

Both subgroups preserve colors and act freely on vertices. A cube has distinct vertex colors, so the action has no cell stabilizers and identifies no two faces of the same cube. To lift a coface of a fixed lifted face, align a vertex of prescribed color. Simple transitivity gives uniqueness, and the colored face inside the coface is unique. This proves the upper-star assertion, also for $X_0$, where distinct cubes may share multiple lower faces. We apply the expansion theorem to the principal cover.

For $\Lambda_r$, Proposition A.5 of Ref. [49] gives injectivity on every vertex ball of radius nine, since $\Lambda_r\subseteq\Gamma^0\cap\ker\pi_r$ and $r>18\mu_9$.

If two cubes meet, lift them through a common vertex. All their vertices are in that ball, so any other common vertex agrees in the two lifts. Any shared face therefore lifts identically, since a face upstairs is determined by its vertices. The intersection upstairs is a single face, whose projection contains every shared face downstairs. Together with the upper stars this verifies both GJ definitions. Finally each fixed vertex color occurs $3|G|$ times. Counting type-$I$ faces at vertices and dividing by $2^{|I|}$ gives the displayed formula. $\square$

The same simultaneous approximation gives surjectivity with any finite list of additional distinct even-degree places away from the selected ones. This permits temporary descent calculations on a common refinement. Appendix C uses an auxiliary level for interpolation and removes it before constructing the blocks. Appendix I retains several varying levels for parallel addressing.

### A.3. The spectrum on each fixed color class

An $I$-face has edges in directions $I$ and fixed vertex colors in the other directions. The $j$-parallel graph joins opposite $I$-faces of a cube of type $I\cup\{j\}$. The spectral estimate must hold with the colors outside $I\cup\{j\}$ fixed, including all values of the character.

**Lemma A.2 (parallel walks).** Fix $I\subsetneq[9]$, $j\notin I$, and all vertex colors outside $I\cup\{j\}$. On the resulting set of $I$-faces the $j$-parallel graph is connected, bipartite and $n_j$-regular. Its normalized adjacency restricted orthogonally to the constant function and the color sign has norm at most $2\sqrt{s_j}/(s_j+1)$.

*Proof.* In the product of the eight other trees fix a transverse face $\tau'$, consisting of an edge oriented from color zero to color one in every direction of $I$ and a vertex of the prescribed color elsewhere. By Lemma A.1 of Ref. [49], the determinant-one groups at those places act transitively on such faces. Each required image is an open condition since cell stabilizers are open. Apply the simultaneous approximation above with $\pi_r=1$, $\psi=1$ and $p_j$ unrestricted. It follows that $\Lambda_r$ is transitive on the transverse faces of the prescribed colors.

Let $\mathcal L$ be the pointwise stabilizer of $\tau'$ in $\Lambda_r$. Every orbit has a representative $\tau'\times v_j$, and two such representatives agree in the quotient exactly when their last coordinates are in the same $\mathcal L$-orbit. The same argument for $\tau'\times e_j$ identifies the parallel graph with $\mathcal L\backslash\mathscr T_j$. Its connectedness follows from the tree, its bipartition from the remaining color and its degree from the upper stars. A vertex stabilizer would fix a product vertex and hence be trivial. The color excludes edge inversions.

To bound the spectrum it suffices to exhibit a principal congruence subgroup of a single-tree lattice contained in $\mathcal L$. Put $K=\mathbb F_2(t)$, let $\mathcal B$ be the quaternion algebra above and put $\mathcal D=\operatorname{PGL}_1(\mathcal B)$. Use the ring

$$
R_j=\{a\in K:\operatorname{ord}_v a\ge0\text{ for every }v\ne p_j\}.
$$

Integrality is required at $t=0$ and at infinity. Away from $p_j$ impose the following compact open conditions in the projective group.

* At the other tree places take the pointwise stabilizers of the corresponding transverse faces. At the varying place take integral units with trivial projective reduction.
* At infinity use Eq. (24) of Ref. [49], with uniformizer $1/(t+1)$ in our notation. At the remaining finite places take projective images of integral units.
* At $t=0$ further require $\psi=1$. The order there is $\mathbb F_4[[t]]\oplus\mathbb F_4[[t]]Z$. Reduction to $f(0)$ is a continuous homomorphism on its units, trivial on central units. Its kernel therefore defines an open subgroup in the projective unit group.

By the local description following Eq. (23) of Ref. [49], rational elements satisfying these conditions belong to $\Gamma$, stabilize $\tau'$ and have trivial character and varying reduction.

It remains to fix the $j$-color. The norm square class of such an element in $K^\times/K^{\times2}$ is $1$ or $p_j$, by the polynomial representatives and the transverse colors. These two classes remain distinct over $K_{t=0}=\mathbb F_2((t))$, since $p_j'\ne0$ whereas a Laurent square has zero derivative. Local squares are closed, as their series have only even powers. The continuous projective norm modulo squares therefore maps a sufficiently small open subgroup at $t=0$ away from the class of $p_j$. Shrinking the local condition to this subgroup forces the last color to be preserved.

To express these local conditions in a single matrix model, use conjugation on the four-dimensional algebra as a faithful linear model of $\mathcal D$. At every finite place $v\ne(t)$ the coefficient order is isomorphic to $M_2(\mathcal O_v)$. For even degree this follows from the displayed integral splitting. For odd degree the constant extension is unramified quadratic. There is a unit of norm $t$ there, by surjectivity of the residue norm and successive lifting using the surjective residue trace. Let $Z$ act by conjugation on that extension followed by multiplication by this unit. Together with scalar multiplication by the extension this realizes the coefficient order as $M_2(\mathcal O_v)$, since modulo the maximal ideal the identity and conjugation are independent over the residue extension, and both modules have rank four. The normalizer of the full matrix order consists of scalar multiples of integral invertible matrices, by elementary divisors. Thus outside a finite set the stipulated compact subgroup is precisely the integral subgroup in this model.

The ring $R_j$ is the coordinate ring of $\mathbb P^1_{\mathbb F_2}\setminus\{p_j\}$, a smooth affine curve. It is Dedekind, with maximal ideals $\mathfrak m_v$ indexed by all $v\ne p_j$, including infinity. Its local ring at $\mathfrak m_v$ has completion $\mathcal O_v$. At each exceptional $v\ne p_j$ choose $a_v\ge1$ so that the local matrix kernel modulo $\mathfrak m_v^{a_v}\mathcal O_v$ lies in the chosen open subgroup. These kernels form a neighborhood basis at the identity. For $\mathfrak a=\prod_v\mathfrak m_v^{a_v}$ over the exceptional places, the Chinese remainder theorem gives

$$
R_j/\mathfrak a\simeq\prod_v\mathcal O_v/\mathfrak m_v^{a_v}\mathcal O_v.
$$

Consequently

$$
\ker\!\left(\mathcal D(R_j)\to\operatorname{GL}_4(R_j/\mathfrak a)\right)
 \ \subseteq\ \mathcal L,
$$

where $\mathcal D(R_j)=\mathcal D(K)\cap\operatorname{GL}_4(R_j)$ in the chosen model. Since $\mathcal B$ is a division algebra over $K$ and splits at $p_j$, these $R_j$-integral points form a cocompact arithmetic lattice in $\mathcal D(K_{p_j})\simeq\operatorname{PGL}_2(K_{p_j})$. The displayed kernel imposes the indicated local congruences at the prime powers dividing $\mathfrak a$ and integrality elsewhere away from $p_j$. Allowing both the finite set of exceptional places and their exponents to vary gives a neighborhood basis at the identity in the adelic integral group. This is the congruence convention in Lemma A.3 of Ref. [49] and Lubotzky, Samuels, and Vishne [58, Sec. 3 and Eq. (3.8)].

Apply Lemma A.3 of Ref. [49] to this principal subgroup. Its tree action is free on vertices without inversions by the inclusion just proved. The lemma uses Theorem 1.2 of Ref. [58] in prime algebra degree two, with nonzero level ideals allowed at ramified places. The positive-characteristic Jacquet–Langlands input is Theorem 3.2 of Ref. [59]. Eigenfunctions on $\mathcal L\backslash\mathscr T_j$ lift to the principal quotient with unchanged eigenvalue. Thus every eigenvalue except $\pm n_j$ has absolute value at most $2\sqrt{s_j}$. Connectedness and bipartiteness make the two exceptional eigenvalues simple. $\square$

This is Definition 4.5 of Ref. [48] with $\lambda=\max_j 2\sqrt{s_j}/(s_j+1)\le\lambda_0$.

### A.4. Local coordinates and the binary CSS blocks

We use the projective evaluation charts of Li, Li, Han, and Liu [55, Eqs. (3.4)–(3.34)]. For $0\le d_i\le H+1$ we define $\mathcal F(\mathbf d)$ on the base and pull it back to the covers. The profiles of Sec. A.1 specify quantum registers. Other profiles describe coefficients of the gate maps and their products.

At a vertex $wo$ of $\mathscr T$ use the lattice frames obtained from $w$. Changing the lift transports both the vertex frame and the incident cubes by the same group element. For each top cube $Q$ of $X_0$ choose in each direction $i$ an adapted pair of frames, lifting $Q$ to the product of trees. With the edge ordered from color zero to color one the frames are $V=(v_1,v_2)$ and $V\operatorname{diag}(1,p_i)$. Use the same pair at all corners with the same $i$-coordinate, and transport these choices to every lift. A frame comparison at a vertex is taken up to homothety, scaled to be integral invertible, reduced, and divided by the square root of its determinant. This removes the scalar ambiguity.

Write $u_i(v,Q)$ for the first column of the adapted frame in the vertex frame at color zero and the second at color one, after this normalization. The selected line is the edge through $v$ in direction $i$. Fix representatives $r_{a_i}$ of the lines and write $u_i(v,Q)=c_i(v,Q)r_{a_i}$.

With $b_i(v)$ the color bit, let

$$
L_v(Q)=\prod_i c_i(v,Q)^{H^{b_i(v)}d_i e_i}.
$$

The stalk $\mathcal F(\mathbf d)(f)$ is the coefficient space at the face $f$. For any $v\in f$, take the functions of incident top cubes $Q\ge f$ given by

$$
L_v(Q)\,P\big((r_{a_i}^{[H^{b_i(v)}]})_{i\notin\operatorname{dir}(f)}\big),
 \qquad
 P\in\bigotimes_{i\notin\operatorname{dir}(f)}\mathbb E[X_i,Y_i]_{d_i e_i}.
$$

Here $\operatorname{dir}(f)$ consists of the occupied directions, and its complement gives the free directions of the polynomial. Bracketed vector powers act entrywise. The subscript on a polynomial space specifies the homogeneous degree. Maps to cofaces are restrictions of functions.

To check independence of $v$, move across an edge of $f$ in direction $j$. In a transverse direction the two vertex frames describe the same lattice up to homothety, so the selected vectors differ by a single invertible matrix independent of $Q$. In a free direction this gives an invertible substitution of forms, with the fixed color Frobenius applied to the matrix. In an occupied transverse direction the line is fixed, so the ratio of scales is constant on the star.

In direction $j$ compare each cube's adapted pair with a reference pair for the edge. At the first endpoint the basis change has lower left entry divisible by $p_j$. At the other endpoint conjugation by $\operatorname{diag}(1,p_j)$ makes the upper right entry divisible by $p_j$. The two selected scale factors after normalization are reciprocal, say $\eta,\eta^{-1}$. Their effect on the ratio of the two charts is $\eta^{(1+H)d_j e_j}=1$. The reference factors are again fixed on the star. This proves independence and also shows that the same coordinates can be used at every lift.

For Definition 4.8 of Ref. [48], choose a single vertex $v\in f$ for the entire upper star of $f$. On each $g\ge f$, divide by the restriction of the same function $L_v$ and identify the result with its polynomial in the remaining free directions. This identification is invertible by injectivity of projective evaluation. In these coordinates a restriction adding direction $j$ is evaluation in just that tensor factor, with the identity on every other factor. This verifies Eq. (4.4) of Ref. [48] simultaneously for all incidences above $f$, even if $L_v$ does not factor as a function of the free labels. The dimensions at both colors are $m_{i,b}=d_i e_i+1$.

For product expansion, the color twist merely permutes the projective points. To compare projective evaluation with the norm-one grid in GJ, choose $\alpha\in\mathbb F_{s_i^2}\setminus\mathbb F_{s_i}$. Consider the map

$$
[x:y]\longmapsto\frac{x+\alpha y}{x+\alpha^{s_i}y}.
$$

It maps the projective line bijectively to the $s_i+1$ roots of $u^{s_i+1}=1$. Indeed the denominator is nonzero, the $s_i$-th power inverts the ratio, and the fractional linear map is injective. The associated invertible substitution of homogeneous forms and the nonzero denominator powers give a monomial equivalence to ordinary Reed–Solomon evaluation of dimension $d_i e_i+1$ on that grid. The distinct powers $s_i$, the bound $s_9/s_1\le\tau$, the common field and the rate interval are exactly the hypotheses of Secs. 12–13 and Theorem 13.1 of Ref. [48]. Thus the same universal $\rho$ applies over every extension to every nonempty subfamily of the free directions, including independent dual choices.

For $X=\widehat X_q$ or $X_0$, denote the set of $j$-faces by $X(j)$. Write $C^j=\bigoplus_{f\in X(j)}\mathcal F(\mathbf d)(f)$ and let $\delta^j:C^j\to C^{j+1}$ sum the restrictions from facets. Then $\delta^{j+1}\delta^j=0$, as every codimension-two incidence occurs twice. On a register block the computational labels form

$$
H^3=\ker\delta^3/\operatorname{im}\delta^2.
$$

Fix bases of all stalks over $\mathbb E$, pulled back from $X_0$, and a basis $\mathfrak b$ of $\mathbb E$ over $\mathbb F_2$. Write $[B]_{\mathfrak b}$ for the matrix of an $\mathbb E$-linear map in the induced binary coordinates. Use

$$
H_Z=[\delta^3]_{\mathfrak b},\qquad
 H_X=[\delta^2]_{\mathfrak b}^{\top}.
$$

This exchanges the two labels in Eq. (4.5) of Ref. [48]. In particular $H_XH_Z^\top=0$.

The two sectors of the decoder use different coordinates. Choose algebraic dual stalk bases for chains and the trace-dual field basis $\mathfrak b^\vee$ on their entries. For vectors $x,y$ in dual spaces,

$$
[x]_{\mathfrak b}^{\top}[y]_{\mathfrak b^\vee}
 =\operatorname{Tr}_{\mathbb E/\mathbb F_2}(x^\top y),\qquad
 [B]_{\mathfrak b}^{\top}=[B^\top]_{\mathfrak b^\vee}.
$$

The second equality follows by moving $B$ across the trace pairing. Equivalently, the trace Gram matrix in $\mathfrak b$ is invertible and converting from dual coordinates to primal coordinates inserts its inverse in each field slot. Thus $H_X$ acts as the chain boundary $\partial_3=(\delta^2)^\top$ in dual coordinates, including on the syndrome. In either convention the binary weight lies between the number of nonzero face blocks and that number times the largest binary stalk dimension, a fixed constant.

Apply Theorem 4.12 of Ref. [48] with dimension nine and degree three. The complexes have regularity by Lemma A.1, a growing vertex count, and the bounds $n_9/n_1\le\tau$ and $\lambda\le\lambda_0$ from Sec. A.1 and Lemma A.2. The single-star coordinates verify compatibility in Definition 4.8, and Theorem 13.1 supplies uniform product expansion for the required primal and dual subfamilies. The distance and soundness conclusions are independent of the rate estimate.

Counting faces gives $n=\Theta(|G|)$ physical qubits per block and $m=\Theta(n)$ checks, retaining all rows. Over the finite list of register profiles there are uniform constants $\delta,\sigma>0$ and $w$ giving distance at least $\delta n$, soundness at least $\sigma$, and check weights and incidences at most $w$.

**Corollary A.3 (all valid syndromes).** For $B=H_X$ or $H_Z$ and every $s\in\operatorname{im}B$ there is $f$ with

$$
Bf=s,\qquad |f|\le C_{\rm fill}|s|,
$$

for a constant $C_{\rm fill}$ independent of the level and block type.

*Proof.* Proposition 10.2, Eq. (10.2) of Ref. [48] gives $|Bx|\ge\alpha_{\rm b}\operatorname{dist}(x,\ker B)$ for the stated binary conventions. For a minimum-weight preimage $x$ the distance equals $|x|$. Take the maximum of $1/\alpha_{\rm b}$ over the register profiles and the two check matrices. $\square$

## Appendix B. A nonzero period in dimension nine

A local phase obtained from a cup product gives a logical gate only if the product survives the sum over cubes. We construct a section $A$ and three degree-three cocycles $\gamma_a$ on $X_0$ for which the weighted sum (B2) is nonzero. Each cocycle is supported on one triple of directions, so the cup product has a single surviving term. The proof adapts the polarized cochains and coefficient extraction of Secs. 3.1–3.2 of Ref. [55]. We first derive the scalar in the edge transport formula (B1). Appendix C will need the same formula for determinants with either parity of the column count.

### B.1. Split coordinates and the cup product

Write $\bar c=\varphi(c)$ for conjugation on the constants, fixing $t$. Choose a root $\theta_i$ of $p_i$ and set

$$
\beta_{i,b}=(\sqrt{\theta_i})^{2^b},\qquad
 E_i^0=\{0\le b<\mu_i:b\bmod 2h<h\},\qquad E_i^1=E_i^0+h.
$$

The sums of $2^b$ over these halves are respectively $e_i$ and $He_i$, by the geometric series. At every selected place use the residue basis in which the normalized coordinate matrix of an integral invertible quaternion $a=f+gZ$ is

$$
\frac{W^{-1}B_a(z)W}{\sqrt{\operatorname{Nrd}(a)}},\qquad
 B_a(z)=\begin{pmatrix}f(t)&zg(t)\\z\bar g(t)&\bar f(t)\end{pmatrix},
 \qquad t=z^2,\qquad
 W=\begin{pmatrix}1&\omega\\1&\omega^2\end{pmatrix}.
$$

Here $\omega^2+\omega+1=0$. At a residue point $t=\theta$ the symmetric split matrix comes from the usual matrix with off-diagonal entries $tg,\bar g$ by conjugating with a diagonal unit using a lift of $\sqrt\theta$, followed by the basis change $W$. The square root is taken in the residue field. We fix the same embedding of $\mathbb F_4$ at the chosen roots.

Let $J$ exchange the two coordinates. Since $W^{[2]}=JW$ and $B_a(z)^{[2]}=J B_a(z^2)J$, the split coordinate action on the $b$-th column $W u^{[2^b]}$ is $B_a(\beta_{i,b})$ with the corresponding determinant normalization. In particular, the two swaps cancel also for odd $b$.

**Sections.** A global assignment of top-cube values determines a zero-cocycle if its restriction to each vertex star belongs to the stalk there. Agreement on edges follows by restriction. Conversely every zero-cocycle gives one such assignment, since vertices of a cube are connected by its edges. At a vertex the test for membership is evaluation of a multihomogeneous form of degrees $d_i e_i$ on the actual vectors $u_i(v,Q)^{[H^{b_i(v)}]}$, with scales included. On a face the occupied lines are frozen, and their scale factors are retained as in Sec. A.4.

Multiplication of arrays adds profiles whenever each sum is at most $H+1$. It commutes with restriction. Thus multiplication by a zero-cocycle $D$ gives a cochain map $m_D$ in every degree.

For a nonempty direction set $B$ we also use assignments whose restrictions to all $B$-faces are in their stalks. Place these restrictions on the $B$-faces and zero on all other faces of degree $|B|$. The result is closed. On a coface of type $B\cup\{j\}$ the two opposite $B$-faces restrict to the same array, and on every other coface all terms vanish.

**Cup product.** Orient each edge from color zero to color one. For three degree-three cocycles use the cubical cup product. On an oriented nine-cube use the sum over ordered partitions of its directions into three triples. In a given term the first face varies in the first triple with all remaining colors zero, the second varies in the second triple with the first triple one and the third zero, and the last varies in the last triple with all preceding colors one. Restrict their values to the cube and multiply.

The diagonal on an interval sends its edge to $0\otimes e+e\otimes1$, where $0,1$ denote the endpoints, and sends each vertex to its tensor square. This is a chain map by taking the boundary. Tensoring it and iterating proves the Leibniz rule for this cup product, since the restrictions commute with multiplication.

For profile $(H+1,\ldots,H+1)$ the sum of a top coboundary over all top cubes vanishes. Each facet contributes the sum of a projective polynomial of degree $s_i-1$ along its missing direction, equal to zero by summing the affine evaluations and the evaluation at infinity. All scale factors in that profile are one. Thus multiplying by a closed weight completing the profile and summing gives a well-defined pairing on cohomology. The calculation uses only individual cube boundaries and upper stars, so it applies to $X_0$ as well as to the principal cover.

### B.2. Transport across a single edge

We compare two determinants assigned to adjacent vertices. A determinant with $\nu$ columns uses the row space

$$
R_\nu=\{(P(t),zQ(t)):\deg_z P(z^2),\deg_z(zQ(z^2))<\nu\}.
$$

Order its basis by $u=0,\ldots,\nu-1$, taking $(z^u,0)$ for even $u$ and $(0,z^u)$ for odd $u$. A column $(z,b)$ with $b\in\overline{\mathbb F}_2^2$ evaluates a row by its product with $b$. Write $\mathcal D$ for the determinant of the resulting square evaluation matrix.

Lift a positively oriented $j$-edge to the trees and identify its endpoints with $v$ and $w=v\alpha$ in $\Gamma$. Write $\alpha=f+gZ$ for the monic generator of norm $p_j$, put $\mu_j=2m$, and use

$$
\mathcal G(z)=\operatorname{adj} B_\alpha(z),\qquad
 \det \mathcal G(z)=p_j(z^2).
$$

Since the norm has degree $\max(2\deg f,2\deg g+1)=2m$, the monic $f$ has degree $m$ and $\deg g<m$. Both $\mathcal G$ and its adjugate have leading term $z^{2m}I$, with every other term of lower degree. The two diagonal entries are even polynomials and the off-diagonal entries are odd. The coordinate change in every transverse direction and at every auxiliary level is $\mathcal G(z)/\sqrt{p_j(z^2)}$ in the indicated split coordinates, because the target frame is the source frame multiplied by $\alpha$.

Write $L,U$ for the sets of roots of $p_j$ with indices in $E_j^0$ and $E_j^1$, respectively, with monic factors $p_L,p_U$. For a root $\theta$ put $z_\theta=\sqrt\theta$. Denote by $a_\theta,b_\theta$ the source and target selected vectors in split coordinates at this root. Then

$$
\mathcal G(z_\theta)=b_\theta a_\theta^{\top} J.
$$

To determine the scalar in this rank-one identity, choose an adapted basis whose source reduction has determinant one, with columns $a,d$ in split coordinates. Its first column is in the kernel of $\mathcal G(z_\theta)$ because the source line is the image of $B_\alpha(z_\theta)$. The target frame change is $\alpha^{-1}V\operatorname{diag}(1,p_j)$, so its selected column reduces to $\mathcal G(z_\theta)d$. Both frame matrices have the same determinant, since $\det\alpha=p_j$. Thus the two determinant normalizations agree. The relation follows from $a^{\top}Jd=1$ and holds at all conjugates by the Frobenius identity above. The adjugate identity at the same point is $\operatorname{adj}\mathcal G(z_\theta)=a_\theta b_\theta^\top J$. Other choices rescale $a,b$ reciprocally.

**Edge transport.** Let $\mathcal D_v$ use the $m$ source columns indexed by $L$ and any remaining columns $(z,b_z)$ off this prime, for a total of $\nu$ columns. Let $\mathcal D_w$ use the $m$ target columns indexed by $U$ and the remaining columns transformed by $\mathcal G/\sqrt{p_j}$. Then

$$
\mathcal D_w=
 f(0)\,\kappa_j
 \prod_{z\ {\rm remaining}}\frac{p_U(z^2)}{\sqrt{p_j(z^2)}}\,\mathcal D_v,
 \qquad
 \kappa_j=\prod_{\theta\in U} p'_j(\theta)z_\theta. \tag{B1}
$$

Exchanging the two components of every column vector replaces $f(0)$ by $f(0)^2$.

*Proof.* First evaluate $R_{2m}$ on the full $2m$ target columns and let its determinant be $B$. A row $r$ annihilating these columns satisfies $r\mathcal G=0$ at all $2m$ roots. The even and odd entries of $r\mathcal G$ are of the form $P(t),zQ(t)$ with both degrees less than $2m$ in $t$. Thus $r\mathcal G=0$ identically and $r=0$. Hence $B\ne0$.

Squaring its entries and reindexing the orbit swaps the components, since $b_\theta^{[2]}=Jb_{\theta^2}$. Multiplying the reindexed columns by $z_\theta$ shifts the row list to $1,\ldots,2m$, and $\prod_\theta z_\theta=1$. The first row of $\operatorname{adj}\mathcal G=B_\alpha$ annihilates every target column, has leading term $(z^{2m},0)$ and constant term $(f(0),0)$. Replacing the last shifted row by this relation gives $B^2=f(0)B$, whence $B=f(0)$.

To handle either parity of $\nu$, enlarge the row space to $R_{\nu+2m}$. Use all $2m$ target columns, one additional column $d'_\theta$ at each $\theta\in L$ with $b_\theta^{\top}Jd'_\theta=1$, and the $\nu-m$ transformed remaining columns. Each of the following row lists differs from the standard one by a unit triangular transformation.

In the first list, $R_{2m}$ followed by $R_\nu\operatorname{adj}\mathcal G$, the second block kills every target column, sends each additional column to $a_\theta$, and contributes $\sqrt{p_j(z^2)}$ on each remaining column. The determinant is

$$
f(0)\mathcal D_v\prod_z\sqrt{p_j(z^2)}.
$$

In the second list, $R_{2m}$ followed by $p_L R_\nu$, the first $2m$ columns can be taken to be the paired columns on $L$. Their determinant on $R_{2m}$ is $\operatorname{Van}(L)^2\prod_{\theta\in L}z_\theta$ by separating the two components. Here $\operatorname{Van}(L)$ is the Vandermonde product in the roots $\theta\in L$. The full determinant becomes

$$
\operatorname{Van}(L)^2\!\prod_{\theta\in L} z_\theta
 \prod_{\theta\in U}p_L(\theta)\,
 \mathcal D_w\prod_z p_L(z^2).
$$

The prefactor before $\mathcal D_w$ is $\prod_{\theta\in L}p'_j(\theta)z_\theta=\kappa_j^{-1}$, since the product over the full orbit is a nonzero binary scalar. Equating the determinants gives (B1). Swapping all columns conjugates $\mathcal G$ by $J$ and replaces the constant term by $\bar f(0)=f(0)^2$. All cancellations involve nonzero scalars independent of $\mathcal D_v$ and $\mathcal D_w$, so (B1) also holds when either determinant vanishes. $\square$

### B.3. Global sections and cocycles supported on triples

For each direction write $p_{i,\varepsilon}(t)=\prod_{b\in E_i^\varepsilon}(t+\theta_i^{2^b})$. At a vertex $v$ with set $O$ of color-one directions, use the $n_\Delta=\sum_i\mu_i/2$ fixed columns

$$
(\beta_{i,b}, W u_i(v,Q)^{[2^b]}),\qquad b\in E_i^{\mathbf 1_{i\in O}}.
$$

For each additional place (fixed auxiliary or varying), use nodes $z$ from the orbit of the square root of its chosen residue of $t$. At a node $z$ append $(z,W L_z u_z)$ with arbitrary parameter $u_z$. Here $L_z$ records the lift of the cube. Let $g_v$ be the determinant-one image of the group representative of vertex $v$ in the $W$ basis at that place. For the first node set $L_z=g_v^{-1}$. For the conjugates set $L_{z^{2^j}}=(g_v^{-1})^{[2^j]}$. A right neighbor step replaces $g_v$ by $g_vg_\alpha$ and $L_z$ by $g_\alpha^{-1}L_z$, giving the transverse action in Sec. B.2.

Take the common refinement recording all required levels (Lemma A.1). Write $S$ for the list of distinct appended nodes and work over a common finite extension until auxiliary descent in Sec. C.1 and coefficient descent in Sec. C.5.

The factor in (B1) apart from the character equals

$$
\begin{aligned}
 k_j(O,S)&=\kappa_j
 \prod_{i\ne j} R_{ji}^{\mathbf 1_{i\in O}}
 \prod_{z\in S}\frac{p_{j,1}(z^2)}{\sqrt{p_j(z^2)}},\\
 R_{ji}^\varepsilon&=
 \prod_{b\in E_i^\varepsilon}
 \frac{p_{j,1}(\theta_i^{2^b})}{\sqrt{p_j(\theta_i^{2^b})}}.
 \end{aligned}
$$

Expanding the resultants as products of differences of roots gives

$$
\left(\frac{R_{ji}^1}{R_{ji}^0}\right)^2=
 \frac{\operatorname{Res}(p_{i,1},p_{j,1})\operatorname{Res}(p_{i,0},p_{j,0})}
 {\operatorname{Res}(p_{i,1},p_{j,0})\operatorname{Res}(p_{i,0},p_{j,1})}.
$$

This expression is symmetric in $i,j$, and squaring is injective. Thus $k_j(O\cup\{i\},S)/k_j(O,S)=k_i(O\cup\{j\},S)/k_i(O,S)$. Starting with $\eta_{\varnothing,S}=1$, set

$$
\eta_{O\cup\{j\},S}=\eta_{O,S}/k_j(O,S)\qquad (j\notin O).
$$

The identity on each square makes $\eta_{O,S}$ independent of the order in which the elements of $O$ are added. Multiply the determinant by $\chi(v)\eta_{O,S}$, where $\chi(v)=\psi(v)^{-1}$ in the vertex coordinates of the arithmetic construction. Since $\chi(v)/\chi(w)=f(0)$ across the step $\alpha=f+gZ$, (B1) gives equality of values at both ends on every containing top cube. For the swapped determinant use $\chi(v)^2\eta_{O,S}$.

Normalize the unswapped determinant further by the scalar

$$
\left(\Delta_S\prod_{z\in S}P(z)\right)^{-1},
 \qquad P(z)=\prod_{i=1}^{9}\prod_{b\in E_i^0}(z+\beta_{i,b}),
$$

where $\Delta_S$ is the Vandermonde product on $S$. Denote the section by $\widehat D_S$ and put $A=\widehat D_\varnothing$. At color one, $2^b=H\cdot 2^{b-h}$, so the degree in each chart variable is $e_i$ at either color. Thus the sections are zero-cocycles of constant profile one. At the all-zero vertex their column scales contribute $\lambda_Q=\prod_i c_i^{e_i}$, where $u_i=c_i r_{a_i}$. Every unswapped determinant carries exactly one factor of $\chi(v)$.

For $a=1,2,3$ call the directions in $B_a$ active. At vertices with all active bits zero, form a new determinant $S_a$ with no appended columns. Replace the lower half by the upper half in each active direction. For $a=2,3$ exchange the two components of every column, including the inactive ones. Across every inactive edge the computation above applies with $O$ replaced by $O\cup B_a$ in $k_j$. Use the corresponding $\eta$ recursion on the inactive directions starting at $1$ for $O=\varnothing$, and character $\chi$ for $a=1$, $\chi^2$ for $a=2,3$. The resulting top-cube assignment is independent of the vertex chosen with active bits zero.

Set $\gamma_a$ to be the cochain supported on type $B_a$ obtained by restriction of $A^2 S_a$. In an inactive direction its chart degree is $3e_i$. In an active direction the projective line is fixed on the star of a $B_a$-face. Its scale has weight $(H+2)e_i\equiv e_i\bmod(s_i-1)$ under rescaling, which is exactly the required frozen-direction factor. Hence the profile of $\gamma_a$ in units of $e_i$ is $b_{ai}=1$ on $B_a$ and $3$ elsewhere. The opposite-face argument on every four-cube proves $\delta\gamma_a=0$. These three cochains and $A$ already live on $X_0$.

### B.4. The fixed-base period

The profile entries of $\gamma_1,\gamma_2,\gamma_3$ sum to seven in each direction. Multiplying by $A^{H-6}$ therefore yields the profile $H+1$ of Sec. B.1. We prove nonvanishing of the period

$$
\beta=\sum_{Q\in X_0(9)}
 A(Q)^{H-6}\,(\gamma_1\smile\gamma_2\smile\gamma_3)(Q). \tag{B2}
$$

**Reduction to a coefficient.** The supports of the $\gamma_a$ force the ordered partition $(B_1,B_2,B_3)$. Evaluate every factor at the all-zero vertex of the cube, using the inactive-edge agreements for the three assignments. Each $\eta$ factor there equals one. The combined character exponent is $(H-6)+3+4+4=H+5$, divisible by three. Each selected-vector scale appears with exponent $(2H+2)e_i=2(s_i-1)$ and disappears. By Lemma A.1 there are three all-zero vertices, one for each character value. Each contributes the same sum over projective labels, so the three contributions give a single copy in characteristic two.

Write $A_0,S_{a,0}$ for the unnormalized determinants in homogeneous line variables $(X_i,Y_i)$ at this color. Swapping both split coordinates is precisely the substitution $(X_i,Y_i)\mapsto(X_i+Y_i,Y_i)$ before applying $W$ and Frobenius. Thus

$$
\beta=\left[\prod_i X_i^{s_i-1}Y_i^{s_i-1}\right]
 A_0^H S_{1,0} S_{2,0} S_{3,0}.
$$

Indeed, summing a homogeneous form of degree $2(s_i-1)$ on $(x,1)$ for $x\in\mathbb F_{s_i}$ retains only the terms of $x$-degree $s_i-1$ and $2(s_i-1)$. The latter cancels the value at $(1,0)$. We give the reduction for triples, following the six-direction calculation in Eqs. (3.90)–(3.107) of Ref. [55].

**Reduction to a square matrix.** Group the half-factors by

$$
a_i=\prod_{j\in B_i}p_{j,0},\qquad b_i=\prod_{j\in B_i}p_{j,1},\qquad
 P_i=a_i b_i=\mathcal A_i^2+t\mathcal B_i^2
 \qquad(1\le i\le3).
$$

Define

$$
\begin{gathered}
 C_{ij}=\mathcal A_i\mathcal A_j+t\mathcal B_i\mathcal B_j,\quad
 D_{ij}=\mathcal A_i\mathcal B_j+\mathcal A_j\mathcal B_i,\\
 (Q_0,Q_1,Q_2,Q_3)=(a_1a_2a_3,a_1b_2b_3,b_1a_2b_3,b_1b_2a_3).
 \end{gathered}
$$

By Appendix D, $\gcd(C_{12},C_{13})=1$. Write $\Pi=P_1P_2P_3$. For $v=0,1,2,3$ let $q_v=\Pi/Q_v$ and let $I_v$ be its set of roots. These are exactly the root sets of the four determinants in order. Indeed $W^{[H]}=W$, and raising $A_0$ to the power $H$ sends each lower half to its upper half, without wrapping a binary exponent. Each $S_{a,0}$ uses the upper half in the three directions of $B_a$ and the lower half elsewhere. Each $I_v$ has $n_\Delta$ roots. Each root of $\Pi$ occurs twice at the same binary weight.

To obtain exponent $s_i-1$ on $X_i$, the number of choices of $X_i$ at each binary position must be one. At the lowest bit the count lies in $\{0,1,2\}$ and is odd. Subtract that bit and divide by two to continue. For a pair of occurrences this extracts the sum of the $XY$ and $YX$ coefficients. The alternating contraction thus obtained is unchanged by the common matrix $W$ since $\det W=1$. The swaps on the last two determinants remain.

Put $(\varepsilon_v)_v=(0,0,1,1)$. In determinant $v$ the coefficient selecting the first coordinate at $S\subset I_v$, $|S|=n_\Delta/2$, is obtained by separating the even and odd rows. It equals

$$
\operatorname{Van}(S)\operatorname{Van}(I_v\setminus S)
 \left(\prod_{x\in S}\sqrt x\right)^{\varepsilon_v}
 \left(\prod_{x\in I_v\setminus S}\sqrt x\right)^{1-\varepsilon_v}.
$$

Equivalently, take the minor on $S$ of the row block

$$
\left(\frac{x^{2j}(\sqrt x)^{2\varepsilon_v-1}}{q_v'(x)}\right)_{0\le j<n_\Delta/2,\ x\in I_v}.
$$

Multiply this minor by the nonzero scalar $\operatorname{Van}(I_v)(\prod_{x\in I_v}\sqrt x)^{1-\varepsilon_v}$. Indeed the denominator product of derivatives gives the squared Vandermonde on $S$ and the cross differences to its complement.

Extend each block by zero to all roots of $\Pi$. Each root belongs to two blocks. Its alternating contraction selects the first coordinate in exactly one of them, so the allowed choices are precisely the ordered column partitions in the Laplace expansion over the four blocks. Up to nonzero scalars the period is therefore the determinant of the stacked blocks.

Multiplying column $x$ by $\sqrt x\,\Pi'(x)$ gives the evaluation matrix of the polynomials

$$
t^{2j+\varepsilon_v}Q_v(t),\qquad 0\le j<n_\Delta/2,\quad 0\le v\le3,
$$

since $\Pi'(x)=q_v'(x)Q_v(x)$ on $I_v$ and $Q_v(x)=0$ off $I_v$ among the roots of $\Pi$. All degrees are less than $2n_\Delta$, so evaluation on the $2n_\Delta$ distinct roots is injective. It suffices to show polynomial row independence.

**Row independence.** Take a relation $\sum_v t^{\varepsilon_v}Q_v U_v^2=0$ with $\deg U_v<n_\Delta/2$. This represents every relation since the field is perfect. Set $V_0=Q_0U_0$, $V_i=a_i U_i$ for $i>0$. Multiplication by $Q_0$ gives

$$
V_0^2+P_2P_3V_1^2+tP_1P_3V_2^2+tP_1P_2V_3^2=0.
$$

Taking the odd coefficients and their square roots gives

$$
D_{23}V_1+C_{13}V_2+C_{12}V_3=0.
$$

Over the rational function field the vector of these three $V_i$ therefore equals

$$
\begin{pmatrix}
 \mathcal A_1&t\mathcal B_1\\
 \mathcal B_2&\mathcal A_2\\
 \mathcal B_3&\mathcal A_3
 \end{pmatrix}
 \binom{W_0}{W_1},
$$

since the three signed minors give the constraint and $C_{12}\ne0$. Solving with the first two rows gives

$$
W_0=\frac{\mathcal A_2V_1+t\mathcal B_1V_2}{C_{12}},
 \qquad W_1=\frac{\mathcal B_2V_1+\mathcal A_1V_2}{C_{12}}.
$$

The first and third rows give denominators dividing $C_{13}$. Coprimality makes $W_0,W_1$ polynomials. Both have degree less than $n_\Delta/2$ because $\deg\mathcal A_i=\deg a_i$, $\deg\mathcal B_i<\deg a_i$ and $\deg C_{12}=\deg a_1+\deg a_2$.

Write $F=W_0^2+tW_1^2$. Squaring the rows modulo their respective $a_i$ gives

$$
0\equiv t\mathcal B_1^2 F\pmod{a_1},\qquad
 0\equiv\mathcal B_i^2 F\pmod{a_i}\quad(i=2,3).
$$

The factors multiplying $F$ are units since $\mathcal B_i^2=P_i'$, each $P_i$ is squarefree and each constant term is one. Thus $a_1a_2a_3$ divides $F$. Its degree is $n_\Delta$ whereas $\deg F<n_\Delta$, forcing $F=0$. Separating even and odd powers gives $W_0=W_1=0$, and then all $U_v=0$. The rows are independent, which proves $\beta\ne0$. $\square$

## Appendix C. Dual projective families at fixed profile cost

**Theorem C.1 (dual projective families).** Fix a rational $0<\alpha<1$. There is an integer $d=d(\alpha)$, chosen before $h$ in Appendix A, with the following property. For every sufficiently large even $r$, all but $o(q)$ nodes $\tau\in\mathbb F_q$, $q=2^r$, have degree $r$ and yield $\lfloor q^\alpha\rfloor$ pairs of profile-$d$ sections as in Sec. H.7. The sections are equivariant in the projective argument, sum to zero over that argument and satisfy (H4). The varying prime is the minimal polynomial of $\tau^2$. The arrays can be computed in time polynomial in $q$.

The projective argument of each section enters as a homogeneous polynomial of degree $q-1$. Its binary exponents give $r$ tensor factors, one for each Frobenius conjugate. The problem is to build a large family of dual tensors while using only a bounded number of determinants. Following Li *et al.* [55, Secs. 3.1 and 3.3, Eqs. (3.191)–(3.204)], we work on separated intervals of a Frobenius orbit. We first put all determinants on a given fiber in the same coordinates. In these coordinates an elementary construction with partial matchings gives the required rank. Section H.7 combines three such pairings to obtain the address labels.

### C.1. Evaluated sections and descent

*Proof.* Retain the matrices $W,J$ of Appendix B. For distinct nonzero nodes $T=(\tau_j)$ and vectors $w_j=(U_j,V_j)^{\top}$, set

$$
\begin{gathered}
 \Delta_T=\prod_{i<j}(\tau_i+\tau_j),\qquad
 p_T(X)=\prod_j(X+\tau_j),\\
 d_T(w)=\Delta_T^{-1}\det\left[\tau_j^a
 \begin{cases} U_j&a\text{ even},\\ V_j&a\text{ odd}\end{cases}\right]_{0\le a<|T|,\,j}.
 \end{gathered}
$$

We use the profile-one sections $\widehat D_S$ of Sec. B.3. By (B1), all unswapped determinants have the same character factor $\chi$ regardless of the number of appended columns. For comparison, see the parity convention in Eq. (3.123) of Ref. [55].

At the all-zero vertex of each top cube the fixed columns are $(\beta_b,v_b)$, $1\le b\le n_\Delta$, with $v_b=W r_{a_i}^{[2^u]}$ for the corresponding index pair $(i,u)$, $u\in E_i^0$. Here $r_{a_i}$ is the standard representative of the projective line. The product of the omitted column scales is $\lambda_Q=\prod_i c_i^{e_i}$, since $\sum_{u\in E_i^0}2^u=e_i$. Define $P(z)=\prod_b(z+\beta_b)$.

For a list $S$ disjoint from the fixed nodes, append the columns $(z,W L_z u_z)$, $z\in S$, to the fixed alternating determinant. Multiply the determinant by

$$
\frac{\lambda_Q\chi}{\Delta_S\prod_{z\in S}P(z)}.
$$

Here $\chi^3=1$ and $L_z$ is the inverse determinant-one level coordinate at that node. Denote the resulting value by $\widehat D_S((u_z))$ and put $A=\widehat D_\varnothing$. The scale $\lambda_Q$, character $\chi$ and fixed columns depend only on the underlying base cube.

In this appendix $\tau$ denotes a square-root node. At the varying place take the complete square-root orbit $T=(\tau^{2^j})_{j=0}^{r-1}$. For $z=\tau^{2^j}$ use $L_z=(g_v^{-1})^{[2^j]}$ with $g_v\in G$ the corresponding level coordinate. At the auxiliary place fixed in Sec. A.1 take the complete square-root orbit $\mathcal S$. Thus $L_{a^2}=L_a^{[2]}$ for $a\in\mathcal S$. Initially work on the refinement recording both levels.

To remove the auxiliary level we contract parameter coordinates bilinearly. For rows $b,c$ write $\langle b,c\rangle=bJc^{\top}$. Write $f_a=\widehat D_{\{a\}}$ as a row in its argument. For $s=a^2\in\mathcal S$, define

$$
K_s=\langle f_a^{[2]},f_s\rangle.
$$

Squaring the first row changes its level matrix to $L_a^{[2]}=L_s$, so the two level matrices cancel by preservation of $J$. Hence $K_s$ descends to a profile-three section on the base. Indeed, its values on top cubes are independent of the auxiliary lift, and the upper stars lift bijectively.

Write $(g^*z)(v)=z(g^{-1}v)$. Multipliers on the varying orbit use $x^{[2^i]}$ at $z_i=\tau^{2^i}$ for each chosen node. The identity $(g^{-1}g_v)^{-1}=g_v^{-1}g$ gives equivariance in $x$. These evaluations lie in $\mathbb E\mathbb F_q$. Section C.5 descends the full arrays to $\mathbb E$.

### C.2. Common coordinates and interpolation

On a fixed top cube where $A\ne0$, write $m=n_\Delta/2$ and $S(z)=\operatorname{diag}(1,z)W$. There is a unique monic matrix polynomial

$$
M(t)=t^m I+\sum_{j<m}M_jt^j,\qquad
 M(\beta_b^2)\operatorname{diag}(1,\beta_b)v_b=0\quad(1\le b\le n_\Delta).
$$

For either row, the coefficient matrix of the $n_\Delta$ linear equations is the transpose of the fixed alternating evaluation matrix, which is invertible since $A\ne0$. The monic determinant $\det M(t)$ has degree $n_\Delta$ and the $n_\Delta$ prescribed roots, so $\det M(z^2)=P(z)^2$. Define

$$
Q(z)=\operatorname{diag}(1,z^{-1})M(z^2)S(z)/P(z).
$$

This matrix has determinant one. For any appended list $S'$ the common frame formula is

$$
\widehat D_{S'}((u_z))=A\,d_{S'}((Q(z)L_z u_z)_z).
$$

Indeed, replace the extra row pairs indexed by $n_\Delta+2j,n_\Delta+2j+1$ by the two rows of $t^j M(t)$ acting on the column $(U,zV)^{\top}$, retaining only the first row for a final unpaired index. This row operation is triangular with unit diagonal. The new rows vanish on the fixed columns. Removing the fixed block gives the displayed formula. The common character cancels in the quotient by $A$.

The second family needs a singleton column with a prescribed coefficient on its second coordinate. To obtain it, we express $A^3$ as a linear combination of the $K_s$ on all cubes, including those where $A=0$. Let $R(X)b$ be the alternating determinant at type zero with the single extra column $(X,Wb)$, multiplied by $\lambda_Q\chi$, with no auxiliary denominator or level matrix. Then $P(a)f_a=R(a)L_a$. Expansion in the last column gives $\deg R\le n_\Delta$ and $[X^{n_\Delta}]R=A(1,\omega)$, since $n_\Delta$ is even. Consequently

$$
\mathcal H(X)=\langle R(X)^{[2]},R(X^2)\rangle,\qquad
 [X^{4n_\Delta}]\mathcal H(X)=A^3,\qquad
 \mathcal H(a)=P(a)^2P(a^2)K_{a^2}.
$$

The leading coefficient follows from $\omega^2+\omega=1$. The square in $R(X)^{[2]}$ doubles the powers of $X$ as well as squaring the coefficients. Fix any $4n_\Delta+1$ nodes $a$ of $\mathcal S$, forming a set $\mathcal A$. For $a\in\mathcal A$ put

$$
c_{a^2}=\frac{P(a)^2P(a^2)}{\prod_{b\in\mathcal A\setminus\{a\}}(a+b)}.
$$

Set the other coefficients to zero. Lagrange interpolation of the leading coefficient gives $\sum_s c_s K_s=A^3$ on every cube. The same coefficients work for all cubes since $P$ uses only the fixed nodes at color zero.

### C.3. Dual tensors from partial matchings

We now construct dual families of binary tensors on a sequence of slots. A term pairs some of the slots and leaves a fixed number free. The order of the slots will let a single determinant realize many pairs at once.

Work over an algebraic closure of $\mathbb F_2$, with $V$ the two-dimensional vector space with basis $e_0,e_1$, alternating pairing $J$ with $[e_0,e_1]=1$, and invariant tensor $c=e_0\otimes e_1+e_1\otimes e_0$. For tensors on any number of slots, contraction means the tensor product of the alternating pairings. We also use the ordinary coefficient dot product, which contracts after bit complementation of the second tensor.

Fix $a\ge1$ and $t=2^j-1\ge a$. Write $s_i$ for the sum of all $t$-bit basis words of weight $i$. The operator $P$ taking every weight-$i$ word to $s_i$ is a self-adjoint projection for either pairing. Indeed every $\binom ti$ is odd by $(1+X)^t=1+X+\cdots+X^t$ in characteristic two. The subspace $D=\operatorname{span}\{s_i\}$ of permutation-invariant tensors has nondegenerate alternating-product pairing with $[s_i,s_j]=\delta_{i+j,t}$. Its orthogonal projection $P$ commutes with $\mathrm{SL}_2$. Every equivariant endomorphism of $D$ is a scalar. Indeed, the diagonal torus has distinct characters on the $s_i$, so an intertwiner is diagonal. Commuting with the substitution $e_0\mapsto e_0+z e_1$ that takes $s_0$ to $\sum_i z^i s_i$ forces all its diagonal entries to agree.

**Permutation expansion.** We need to express $P$ as a binary sum of slot permutations. For $t=3$ it is the sum of the three cyclic permutations. The bracket span used here is the two-dimensional case of the first fundamental theorem for the symplectic group in arbitrary characteristic, due in this generality to De Concini and Procesi [60, Eqs. (6.6)–(6.7)]. See also Hashimoto [61, Theorem 17].

For completeness, identify inputs with duals by $J$. Any equivariant endomorphism of $V^{\otimes t}$ becomes a multilinear invariant of $2t$ vectors. These are spanned by products of brackets on disjoint pairs. To verify this, write $p_{ij}=[v_i,v_j]$ for $i<j$. Where $p_{12}\ne0$, an element of $\mathrm{SL}_2$ sends $v_1,v_2$ to $e_0,p_{12}e_1$ and all other columns to vectors with entries $p_{2i}/p_{12},p_{1i}$. Thus any polynomial invariant has the form $F/p_{12}^m$ with $F$ in the bracket algebra. Bracket products straighten to products with both index rows weakly increasing. Indeed, after sorting upper indices and breaking ties by lower indices, a lower-row inversion $i<k<l<j$ is removed using

$$
p_{ij}p_{kl}=p_{il}p_{kj}+p_{ik}p_{lj}.
$$

In the first term the inversion count decreases, and in the second the sorted upper row increases lexicographically. Both measures range over finite sets. Distinct straightened products have distinct leading monomials for the lexicographic order with all first coordinates in increasing index order before all second coordinates, the leading term of $p_{ij}$ being $x_i y_j$.

If a linear combination of straightened products is divisible in the polynomial ring by $p_{12}$, its largest leading monomial is divisible by $x_1 y_2$, so the corresponding product contains $p_{12}$ since an index below 2 must be 1. Subtract that term and repeat. This cancels all denominators in the bracket algebra. Multidegrees now give the claimed span.

Whenever two inputs are paired, two outputs must also be paired. The same bracket identity replaces this product by the sum of the two possible pairings between inputs and outputs. Repetition leaves only permutations. Elimination over $\mathbb F_2$ suffices since all matrices and $P$ are binary.

**Pairing the paths.** For each $a$-subset $I$ of $2a$ new slots define

$$
F_I:D\longrightarrow D\otimes V^{\otimes 2a}.
$$

In $t$ old slots and these $2a$ new slots place $a$ copies of $c$ between the first $a$ old slots and the new slots $I$ in order. Feed the input's $t$ legs to the remaining $t$ positions in increasing order. Finally apply $P$ to the old slots. These maps intertwine $\mathrm{SL}_2$.

With adjoints for the alternating-product pairings, $F_I^*F_J$ is a scalar on $D$. The scalar is the contraction of $F_I s_0$ and $F_J s_t$. The latter is the complement of $F_J s_0$, so this is the ordinary dot product of the two highest-weight images. In $F_I s_0$ the new word has ones in a subset $U\subseteq I$ and its coefficient in the old slots is $s_{a-|U|}$. The dot product is thus

$$
\sum_{U\subseteq I\cap J}\binom{t}{a-|U|}=2^{|I\cap J|}\pmod 2.
$$

Thus $F_I^*F_J=\mathbf1_{J=I^c}\operatorname{id}_D$.

Iterate these maps $m$ times, each time replacing the current $D$ by the new output and retaining the $2a$ exposed slots. Applied to $s_0$, the $\binom{2a}{a}^m$ paths produce tensors on $l=t+2am$ positions. Applied to $s_t$, they give a second family. Contracting in reverse order gives a permutation matrix, pairing each path with the path of complementary subsets.

Since $P$ is a sum of permutations, each path expands into a binary sum of partial matchings with $t$ unmatched positions carrying $e_0$ on the first side and $e_1$ on the second. The remaining positions are paired by copies of $c$.

Order the positions with the final $t$ old slots first, then the successive batches of $2a$ exposed slots in reverse creation order. In every term at most $t$ pairs cross any boundary between batches, since only $t$ legs run between consecutive operations. Inside a batch at most $t+2a$ pairs cross a cut. Thus each matching can be partitioned into at most $t+2a$ colors so that the paired intervals of the same color are disjoint. Greedily color in order of left endpoints, releasing a color after its right endpoint.

### C.4. Realizing the tensors by alternating determinants

Take a cube with $A\ne0$ and the common frame $Q$ of Sec. C.2. Write $z_i=\tau^{2^i}$, $0\le i<r$. The column at a varying node is $Q(z_i)L_{z_i} x^{[2^i]}=(U_i,V_i)^\top$, where $x\in\mathbb F_q^2$. Use the rescaled variables

$$
(X_i,Y_i)=(U_i,z_i V_i).
$$

An even group $S$ of $2u$ positions contributes the multilinear form

$$
T_S=\sum_{\substack{B\subset S\\|B|=u}}
   \operatorname{Van}(z_B^2)\operatorname{Van}(z_{S\setminus B}^2)
   \prod_{i\in B} X_i\prod_{i\in S\setminus B}Y_i. \tag{C1}
$$

Here $\operatorname{Van}(z_B^2)$ is the Vandermonde product on $(z_i^2)_{i\in B}$. Expansion along the even and odd rows of $\Delta_S d_S$ gives (C1), so $\Delta_S\widehat D_S=A T_S$. For the empty group take $T_\varnothing=1$.

A singleton on the first side is $\widehat D_{\{z\}}$, giving $A X$. For a singleton on the second side use the profile-three section

$$
H_z(x)=\sum_{s\in\mathcal S} c_s(z+s)
   \left\langle f_{\sqrt s}^{[2]},
      \widehat D_{\{z,s\}}\big(x^{[2^i]},\cdot\big)\right\rangle ,
       \qquad z=z_i. \tag{C2}
$$

The factor $z+s$ cancels the two-node Vandermonde normalization of Sec. B.3. The auxiliary level cancels because its two matrices at $s$ agree after squaring the first one. In the common frame the two-column determinant times $z+s$ has expression $A(XsV_s+YU_s)$, with $U_s=f_s/A$ as a row in the auxiliary argument. Hence the coefficient of $Y$ in (C2) equals $\sum_s c_s K_s=A^3$. We will see that the term proportional to $X$ drops out of the pairing.

**Profile cost.** Divide the varying orbit into four consecutive intervals of odd length

$$
l=t+2am,\qquad m=\left\lfloor\frac{r-4t}{8a}\right\rfloor,
$$

and use the remaining $r-4l<8a$ positions as extra singletons. Each interval uses $t+2a$ even groups, one per color in Sec. C.3, and $t$ singletons. Let $g$ be the total number of even groups including empty ones and $u_0$ the total number of singletons. The two products have profiles $g+u_0$ and $g+3u_0$. Pad both by powers of $A$ to the common profile

$$
b=d=4(t+2a)+3(4t+8a)\ge g+3u_0.
$$

The first product is $A^b$ times a multilinear form of $Y$-degree $(r-u_0)/2$. In a full alternating contraction against a second product only the term selecting $Y$ in every second-side singleton can contribute, by total $Y$-degree. It contributes $A^b$ times (C1) on its groups and $Y$ at its singletons. In particular, no other cube-dependent scalar remains.

**Pairing.** The change from the original coordinates to $(X_i,Y_i)$ multiplies the alternating contraction over all slots by $\prod_i z_i=1$ because the determinant of $Q(z_i)L_{z_i}$ is one and the norm of $\tau$ is one. Let $F(x)$ and $G'(y)$ be products from the two families. Each has degree $\sum_{i=0}^{r-1}2^i=q-1$ in its argument. Write $\mathcal N$ for the sum of the pullbacks by inverse deck transformations. For nonzero $x,y$ and $A\ne0$, we claim that

$$
\mathcal N(F(x)G'(y))=(1+\delta_{[x],[y]})A^{2b}\,
                         \langle T_F,T_{G'}\rangle_{\rm slots}. \tag{C3}
$$

Here the first abstract tensor uses $X$ at singletons, and the second uses $Y$.

For independent arguments the projective images range over ordered distinct pairs with odd multiplicity. The full projective sum of either degree-$(q-1)$ form vanishes by affine summation and the point at infinity, leaving the diagonal sum. This equals $\sum_v F(v)G'(v)$ over $\mathbb F_q^2$ since each nonzero projective line contains an odd number of nonzero vectors and both forms vanish at zero. Only exponent $q-1$ on both coordinates survives. Every binary place must contribute precisely one copy of each coordinate by induction from the lowest bit. For dependent arguments each projective image occurs $q(q-1)$ times and the sum is zero. Multiplying both sides of (C3) by $A$ extends the identity to all cubes.

### C.5. Specialization and descent

In one interval make the substitution $z_i=Z^{2^i}$ with indices relative to its beginning. For an even group with ordered indices $i_1<\cdots<i_{2d}$ the lowest coefficient of (C1) in $Z$ is the product of the $d$ alternating tensors joining consecutive pairs $(i_1,i_2),\ldots,(i_{2d-1},i_{2d})$. In the lowest term for any one choice of $B$, the exponent contributed by a column is $2^{i_j+1}$ times the number of later columns of its own kind. The multiset of these counts is two copies of $d-1,\ldots,0$. The minimum places larger counts first since the weights are strictly increasing. This requires one of each kind per consecutive pair and gives leading coefficient one for every such choice.

The interval coloring therefore realizes the prescribed leading matching. Divide each matching product individually by its lowest power of $Z$ and sum as in the path expansion. The resulting polynomial tensors have precisely the binary path tensors as constant terms. The scalar monomials removed here only normalize linear combinations of abstract tensors at nonzero nodes. They do not require division by any section. The determinant of their contraction matrix on this interval is nonzero at zero by Sec. C.3.

Each entry before contraction has degree $O(l2^l)$ by (C1), since a position contributes at most $l$ differences. Thus the nonzero determinant polynomial has degree at most $O(l2^l\binom{2a}{a}^m)=O(l4^l)$. The four intervals use evaluations at $\tau^{2^{jl}}$ for $0\le j<4$. Frobenius is bijective on $\mathbb F_q$, so these exclusions cost only $O(r2^{r/2})$ choices altogether. Discard zero, elements of proper subfields and, if desired, all conjugates of excluded elements, still $o(q)$. The full contraction matrix is the tensor product of the four interval matrices, since each extra singleton contributes one. The resulting rank is at least

$$
\binom{2a}{a}^{4m}=q^{\log_2\binom{2a}{a}/(2a)-o(1)}.
$$

Take $a$ fixed so the exponent exceeds $\alpha$, possible since $\binom{2a}{a}\ge 4^a/(2a+1)$. The small instance $a=2,t=3$ already allows any $\alpha<\log_2(6)/4$.

**Descent to the physical field.** The products constructed above take values in $K=\mathbb E\mathbb F_q$. Include all rotations of the products under $\sigma:x\mapsto x^{|\mathbb E|}$, which cyclically shifts the varying nodes and their input columns and fixes the auxiliary data. A rotation need not preserve interval boundaries. The number of groups and singletons stays fixed, so (C3) holds between any two resulting products from opposite families.

For each product form one vector indexed jointly by all projective arguments and all lifted top cubes. The $K$-span of these arrays is stable under entrywise $\sigma$. Its unique reduced row-echelon basis is fixed by $\sigma$, hence has entries in $\mathbb E$.

The scalar pairing in (C3) after multiplication by $A$ is well defined on these arrays since some cube has $A\ne0$ by (B2), and one can test independent arguments there. Its matrix in the descended bases is over $\mathbb E$, with rank preserved by extension. All descended sections satisfy the zero-cocycle conditions over $\mathbb E$ because the stalks are defined over that field. Elimination gives $\lfloor q^\alpha\rfloor$ dual pairs of arrays. Equivariance and the vanishing projective sums are linear identities on these arrays. For independent arguments, the orbit sum in (C3) counts every ordered distinct pair $q-1$ times, so it equals the diagonal sum by the vanishing projective sums. This gives (H4).

For a deterministic implementation one can enumerate the bounded-color partitions and singleton choices within each interval, and test the pairing rank before descent by elimination. Their number and the number of binary tensor entries are polynomial in $q$. Alternatively use the path expansions, which have at most a fixed constant to the power $r$ terms. Exhaustive search over possible roots, constructing compatible fields, forming the arrays on the one-level cover and the two eliminations are polynomial by Sec. M.3. The exclusions leave enough distinct orbits for any fixed number of axes. Only the fixed field $\mathbb E$ is used in the physical blocks. $\square$

## Appendix D. Choosing the nine tree places

The last step of Sec. B.4 uses coprimality of two minors to turn a rational solution into a polynomial one. We choose the nine tree places so that this condition holds. As in the proof of Proposition 3.10 in Ref. [55, Eqs. (3.108)–(3.114)], we separate small and large irreducible factors. For groups of three primes, randomizing one prime in each of the last two groups suffices.

**Lemma D.1 (prime selection).** Let $\mu_1<\cdots<\mu_9<2\mu_1$ be even integers. For $\mu_1$ sufficiently large there are monic irreducibles $p_i\in\mathbb F_2[t]$ of degrees $\mu_i$ with the following property. Put $P_a=\prod_{i=3a-2}^{3a}p_i$ and, for any binary polynomial $F$, write $F=A_F^2+t B_F^2$. Define $C$ as below. The required property is

$$
C(F,G)=A_F A_G+t B_F B_G,\qquad
 \gcd\big(C(P_1,P_2),C(P_1,P_3)\big)=1.
$$

*Proof.* Fix all primes except $p_6,p_9$ arbitrarily and choose these two independently and uniformly at their prescribed degrees. Multiplication and differentiation give, respectively,

$$
C(F,G)=A_{FG},\qquad A_F^2=F+t F'.
$$

The number $N_m$ of monic irreducibles of degree $m$ satisfies $mN_m=2^m+O(2^{m/2})$, by factoring $t^{2^m}+t$ and bounding the contribution from proper divisors of $m$ by $\sum_{j\le m/2}2^j$.

**Small factors.** Let $g\ne t$ be an irreducible of degree $d\le\sqrt{\mu_1}$, and set $Q=2^d$. For either random prime $p$, write the corresponding divisibility condition as $g\mid A_{Fp}$ with $F$ the product of the five fixed primes in that test. Multiplication by $F$ permutes the units modulo $g^2$. The parity pair $(A,B)$ modulo $g$ parameterizes residues modulo $g^2$ bijectively. Indeed $g^2\mid A^2+tB^2$ implies $g\mid B$ by differentiation and then $g\mid A$. The map is thus injective between sets of size $Q^2$. The pairs with $A=0$ and $B\ne0$ give exactly $Q-1$ unit residues passing the test. The prime $t$ never divides either tested polynomial, by the constant term.

For $g=t+1$ the two unit residues of a random degree-$m$ prime are asymptotically equiprobable. To see this, let $\xi$ be the nontrivial character of the unit group modulo $(t+1)^2$, extended by zero. Its formal series over monic polynomials is $1-u$, since $\xi(t)=-1$ and the residues are balanced in every degree at least two. Taking $u$ times the logarithmic derivative of the Euler product gives

$$
\sum_{j\mid m} j\!\!\sum_{\deg p=j,\ p\ {\rm prime}}\!\!\xi(p)^{m/j}=-1.
$$

The proper divisors contribute $O(2^{m/2})$ as above. Thus the probability that $t+1$ divides both tested polynomials is $1/4+o(1)$.

For $2\le d\le\sqrt{\mu_1}$ we bound the number of primes in one class by a sum of squares. Fix a unit residue $b\bmod g^2$, take $m\in\{\mu_6,\mu_9\}$ and put $L=\lfloor(m-2d)/2\rfloor$. Let $\mathcal D_L$ consist of the monic squarefree polynomials of degree at most $L$ coprime to $g$. Use $|E|=2^{\deg E}$, $\phi(E)=\prod_{p\mid E}(|p|-1)$ on this set, and let $\mu_{\rm Mob}$ be the polynomial Möbius function. Choose real weights $\lambda_D$ indexed by $\mathcal D_L$ with $\lambda_1=1$ and set $y_E=\sum_{E\mid D,\ D\in\mathcal D_L}\lambda_D/|D|$.

A degree-$m$ prime has no divisor in $\mathcal D_L$ other than one, so its contribution to the sum of squares is one. The Chinese remainder theorem gives

$$
\begin{aligned}
 &\#\{p\text{ prime of degree }m:p\equiv b\bmod g^2\}\\
 &\quad\le \sum_{\substack{F\ {\rm monic},\,\deg F=m\\ F\equiv b\bmod g^2}}
 \left(\sum_{D\mid F,\ D\in\mathcal D_L}\lambda_D\right)^2\\
 &\quad=2^{m-2d}\sum_{D,D'\in\mathcal D_L}
 \frac{\lambda_D\lambda_{D'}}{|\operatorname{lcm}(D,D')|}
 =2^{m-2d}\sum_{E\in\mathcal D_L}\phi(E)y_E^2.
\end{aligned}
$$

The count is exact since $2d+2L\le m$. The last equality expands $|\gcd(D,D')|$ as the sum of $\phi$ over its divisors. The triangular change of variables is invertible and $\lambda_1=\sum_E\mu_{\rm Mob}(E)y_E$. Take

$$
G_L=\sum_{E\in\mathcal D_L}\frac1{\phi(E)},\qquad
 y_E=\frac{\mu_{\rm Mob}(E)}{\phi(E)G_L}.
$$

This gives the bound $2^{m-2d}/G_L$. Expanding each $1/\phi(E)$ as the sum of $1/|F|$ over monic $F$ with radical $E$ shows that $G_L$ counts at least the total such weight of all monic $F$ of degree at most $L$ coprime to $g$. At each degree the proportion of polynomials coprime to $g$ is at least $1-Q^{-1}$, giving $G_L\ge (L+1)(1-Q^{-1})$.

Summing over the $Q-1$ passing residues and dividing by $N_m$ gives the uniform estimate

$$
\Pr[g\mid A_{Fp}]
 \le \frac{(Q-1)2^{m-2d}}{N_m(L+1)(1-Q^{-1})}
 =\frac{2+o(1)}{Q},
$$

since $L=m/2+O(\sqrt{\mu_1})$. By independence and a union bound, the probability of a common factor in this degree range is at most

$$
(4+o(1))\sum_{d\ge2}N_d\,4^{-d}
 \ \le\ (4+o(1))\left(\frac1{16}+\frac2{64}
       +\frac14\sum_{d\ge4}2^{-d}\right)
 =\frac12+o(1).
$$

We used $N_2=1$, $N_3=2$ and $N_d\le2^d/d$.

**Large factors.** Condition on $p_6$. The monic polynomial $C(P_1,P_2)$ has degree $O(\mu_1)$, so there are $O(\sqrt{\mu_1})$ candidate irreducible factors $g$ of larger degree $d>\sqrt{\mu_1}$. Write $F=P_1p_7p_8$ and $m=\mu_9$. Since $F$ is squarefree, $A_F,B_F$ cannot both vanish modulo $g$. On monic polynomials $p$ of degree $m$, the test $A_F A_p+tB_F B_p=0\bmod g$ is an affine system of rank at least $\min(d,m/2)$. Indeed either the lower $m/2$ coefficients of $A_p$ or those of $B_p$ vary freely with a nonzero multiplier modulo $g$. Its probability for a random degree-$m$ prime is at most $2m\,2^{-\min(d,m/2)}$ by counting all monic solutions. The union bound in this range is $o(1)$.

The three ranges contribute at most $1/4+1/2+o(1)=3/4+o(1)$ to the failure probability. A suitable pair $p_6,p_9$ therefore exists. $\square$

## Appendix E. A uniform fault budget for adaptive CSS computations

A refresh must correct an unknown state without changing its logical amplitudes. A preparation starts from a known product state but can produce a syndrome of linear weight even in the absence of faults. We give separate correction rules for these tasks and prove a common bound on the residual error. The proof combines the single-shot principle of Campbell [36] with the operator expansion of Breuckmann, Golowich, and Vazirani [15, Secs. 3.3–3.4]. Sections E.1–E.7 apply to general binary CSS blocks under instantaneous classical control. Section E.8 constructs efficient decoders for the blocks of Appendix A. Throughout this appendix $N$ denotes the allocation before routing, called $M$ in Sec. M.1, and $\delta$ is a lower bound on relative CSS distance.

### E.1. Interfaces, schedule and constants

Reserve at most $J$ block slots. Block $i$ has binary length $n_i\in[n_*,R n_*]$, distance $d_i\ge\delta n_i$ and check matrices $H_Z,H_X$ with $H_ZH_X^\top=0$. Both row and column weights are bounded by $w\ge1$. The $H_Z$ sector detects $X$ errors and the $H_X$ sector detects $Z$ errors. For either check matrix $H$, the row space $S_H$ of the other matrix consists of stabilizers of the error type being corrected. The reduced weight is $|v|_{\rm red}=\min_{u\in S_H}|v+u|$. Every vector of weight less than $d_i$ in $\ker H$ belongs to $S_H$.

For each $H$ fix two classical functions $r_H,p_H$ of the reported string $y$. Both are defined on every report. We require the following guarantees with constants $\theta>0$ and $R_{\rm dec}\ge1$ uniform over all blocks.

* **Refresh.** For $y=Hx+e$ and $|x|+|e|\le\theta n_i$, require $|x+r_H(y)|_{\rm red}\le R_{\rm dec}|e|$.
* **Preparation.** If $y=s+e$ for any $s\in\operatorname{im}H$ and $|e|\le\theta n_i$, there must exist $f$ with $Hf=s+Hp_H(y)$ and $|f|\le R_{\rm dec}|e|$. The controller computes $p_H(y)$ from $y$ alone.

Both rules follow from a uniform filling bound on legal syndromes,

$$
\min_{f:Hf=s}|f|\le C_{\rm fill}|s|
 \qquad (s\in\operatorname{im}H). \tag{E1}
$$

Indeed, choose a nearest legal syndrome $\hat s$ to $y$ and a minimum-weight $c$ with $Hc=\hat s$, breaking ties deterministically. Set $p_H(y)=r_H(y)=c$. For the true syndrome $s$ we have $|\hat s+s|\le2|e|$, so (E1) yields the preparation witness $f$ with $R_{\rm dec}=\max\{1,2C_{\rm fill}\}$. For refresh, $s=Hx$ and $H(x+f)=\hat s$, so $|c|\le |x+f|$. It follows that $x+c+f\in\ker H$ has weight at most $2(|x|+R_{\rm dec}|e|)<d_i$ for $\theta=\delta/(4R_{\rm dec})$. Hence $x+c+f\in S_H$, as required. Exhaustive search over the data words takes $2^{O(n_i)}$ time after omitting zero rows. This suffices for the existence claim in Theorem H.3. The simulation below uses only the two guarantees.

**Elementary operations.** A step performs one of three operations and refreshes every retained block, including all spectators. Preparation includes its own refresh. A destructively measured block leaves the active set.

1. Apply a physical unitary circuit of depth at most $g$ and arity at most $a\ge2$ to block wires. The complete circuit must implement the logical unitary on the full input codespace and map it into the output codespace. Intermediate layers may leave the code.
2. Prepare the logical all-zero or all-plus state of a block.
3. Measure a whole block in the logical computational or Fourier basis. Forgetting the result implements discard.

Later steps may depend on earlier decoded outcomes. All data-dependent quantum work registers, including the zero target of a block addition, occupy protected blocks. The unitary primitives act directly on block wires. The syndrome meters and readout pointers are temporary.

**Physical schedule.** Allocate one meter per nonempty check. For $Z$ checks initialize the meters to zero and add the data bits into them by CNOT. For $X$ checks prepare plus states, use the meters as CNOT controls on the data, then apply $\mathsf H$ to the meters. Greedy edge coloring of the incidence graph gives at most $2w-1$ CNOT layers per family. Complete one family before coupling the next. On any simultaneous eigenstate the circuit writes the eigenvalue bits and leaves the data unchanged. By commutation and linearity this implements the joint projective measurement even for dependent checks. Report zero rows as zeros. A preparation starts with product resets and uses one check family (Sec. E.5). Destructive readout measures the data after a basis change if needed (Sec. E.6).

Perform the block unitary before resetting the extraction ancillas. Synchronize disjoint readouts with the meter readouts. One may first copy computational outcomes to separate zero pointers by CNOT, with a fault slot before delivery. Measure into reliable classical storage and apply the prescribed Paulis in two single-qubit layers. With the gates of Sec. II.A, $D_{\rm step}=g+4w+20$ layers suffice, including resets, basis changes, copying, delivery, writes and padding. Charge every idle layer to a step and implement longer waits by additional protected identity steps. Reset released wires before reusing them as fresh workspace.

Each slot reserves its maximum length, with at most $wn_i$ nonempty checks per family and one copy per measured wire. Including inactive slots, meters and pointers, the fixed allocation satisfies

$$
n_*\le N\le B n_*,\qquad B=JR(2+4w).
$$

The schedule and decoder constants are independent of the width and number of steps.

**Lemma E.1 (adaptive simulation).** Define

$$
\begin{aligned}
 S_{\rm prop}&=D_{\rm step} a^{D_{\rm step}},\qquad
 u=\left\lceil(1+R_{\rm dec})S_{\rm prop}\right\rceil,\qquad
 \Lambda=a^{D_{\rm step}} u+(1+R_{\rm dec})S_{\rm prop},\\
 \eta&=\frac{\min\{\delta,\theta\}}{4B\Lambda},\qquad
 \eta_{\rm in}=u\eta.
\end{aligned} \tag{E2}
$$

With $b=\lfloor\eta N\rfloor$ faults per layer as in Eq. (2), every finite adaptive sequence of steps implements the exact ideal instrument. The input may be any joint state in the radius-$t$ deviation space, $t=\lfloor\eta_{\rm in}N\rfloor$. Its decoded marginal, including the external reference, defines the ideal input. After the last fault slot of every step the active state again lies in the radius-$t$ space of the current blocks.

*Proof.* We count support across all active blocks together. The bounds used below are

$$
ub\le t,\qquad a^{D_{\rm step}} t+(1+R_{\rm dec})S_{\rm prop}b
 \le\Lambda\eta N\le \tfrac14\min\{\delta,\theta\}\,n_*. \tag{E3}
$$

The first inequality uses integrality of $u$. Write $d_*=\delta n_*$.

### E.2. Correctable deviations

Write $V$ for the tensor product of the active encoding isometries. For each joint syndrome $\sigma$ of a Pauli of weight at most $t$ choose one such Pauli $P_\sigma$, choosing the identity at zero. Define

$$
J_V\bigl(|\psi\rangle\otimes|\sigma\rangle\bigr)=P_\sigma V|\psi\rangle.
$$

Distinct syndromes have orthogonal images. Two Paulis of weight at most $t$ with the same syndrome differ by a stabilizer up to phase, since their product has weight at most $2t<d_*$. Thus $J_V$ is an isometry onto the span of all weight-at-most-$t$ errors on the code. On this space $J_V^\dagger$ followed by a partial trace over the syndrome gives a common recovery. Measuring the projection onto this space and assigning any fixed output on its orthogonal complement extends the recovery to a channel. We use these coordinates at each boundary without applying a physical recovery there.

The input may have coherence between syndromes and correlations with private memory or inactive wires. In these coordinates the logical and reference marginal is the ideal input. In particular, an initial attack of the form in Eq. (2) with $t$ in place of $b$ preserves this marginal on an encoded input. In the coordinates of $J_V$, each term restricted to the encoded input has the form $I_{\rm log}\otimes L$, where $L$ includes its phase, output syndrome and action on inactive wires and private memory. Summing the terms in each Kraus operator preserves this factorization. Completeness makes the induced auxiliary map trace preserving.

### E.3. Tracking a physical record

Fix the incoming classical history. Refine a step by all classical outcomes and Kraus indices, including private outcomes that determine a later control. For a fixed record, expand each fault operator as in Eq. (2), leaving its coefficients as operators on private memory. We sum terms with this record at the amplitude level before forming an outer product. Inactive wires belong to the auxiliary system. A reset has Kraus maps $|0\rangle\langle j|$, so the previous contents of a reset wire enter only through auxiliary coefficients. One can equivalently retain discarded systems in a dilation. Private information that does not select a classical control can remain in memory.

Use the Pauli order $X(x)Z(z)$ and absorb phases into the coefficients. Start from an incoming syndrome basis vector. Propagate its representative and all faults in the unitary part to the entrance of ideal extraction. Conjugation by one layer maps an operator on $r$ wires to one on at most $ar$ wires, also for non-Clifford gates. Reexpand in Paulis on these wires. Each term now has a data Pauli $P$ satisfying

$$
|\operatorname{supp}P|\le a^{D_{\rm step}} t+S_{\rm prop}b.
$$

Keep $P$ at the input to ideal extraction. Propagate the new extraction faults through the remaining Clifford circuit to the readout. On each retained block the report in either sector is $y=Hx+e$, where $x$ is the component of $P$ tested by $H$ and $e$ records flips of the measured bits. For the fixed report, the extra data Pauli commutes through the feedback Pauli up to phase. Combine it with all write faults, including the final attack, to form $Q$.

Concatenating the report errors over both sectors and all blocks gives

$$
|e|\le S_{\rm prop}b,\qquad |\operatorname{supp}Q|\le S_{\rm prop}b.
$$

Each of the $D_{\rm step}$ layers contributes at most $a^{D_{\rm step}}b$ descendants. A Pauli before a measurement changes the measurement bra only by a bit flip and a phase. For a dephased pointer refine the record by its initial and delivered values. Each change of its value counts as a report error. Once the classical report arrives, the controller evaluates the full feedback on that string. The decoder bounds below account for the effect of a mistaken report even when it prescribes many writes. A subsequent attack on a measured wire can affect the active system only through private memory and the active wires in the attack.

For a fresh block there is no incoming Pauli. Count faults from its initial reset onward in the report error and $Q$. Before reset, operations on inactive wires contribute only to the auxiliary coefficients, with any simultaneous action on active wires counted as usual. All support bounds include waiting layers.

### E.4. Refresh of an unknown block

For each sector of a retained block, (E3) and $R_{\rm dec}\ge1$ give $|x|+|e|\le\theta n_i$. Applying $r_H(y)$ leaves a component $x+r_H(y)=f+v$ with $|f|\le R_{\rm dec}|e|$ and $v\in S_H$. This decomposition can depend on the Pauli term even though the correction depends only on the report.

Move the two stabilizers to the right until they act on the encoded output. Each exchange of $Z(z)$ and $X(x)$ contributes $(-1)^{z\cdot x}$, a scalar independent of the logical labels and reference. The stabilizers then act trivially. Summing the two residual weights across all refreshed blocks bounds their combined support by $R_{\rm dec}$ times the number of report flips on those blocks. The additional Pauli $Q$ is counted separately.

### E.5. Preparation from noisy product resets

For a fresh zero block, reset to $|0^n\rangle$ and measure the $X$ checks. Write $S_X=\operatorname{row}H_X$. For ideal outcome $s$ choose any $z_s$ with $H_X z_s=s$. The unnormalized projected state is

$$
\frac{1}{|S_X|}\sum_{v\in S_X}(-1)^{z_s\cdot v}|v\rangle
= |S_X|^{-1/2} Z(z_s)|\overline{0}\rangle.
$$

The legal syndromes index the characters of $S_X$, and illegal outcomes have zero amplitude. Propagating faults from the reset through ideal Clifford extraction yields $y=s+e$ and an additional data Pauli in $Q$. The controller writes $Z(c)$ with $c=p_{H_X}(y)$. By (E3) the preparation rule supplies $H_X f=s+H_X c$ and $|f|\le R_{\rm dec}|e|$. Thus $z_s+c+f\in\ker H_X=S_X^\perp$, so $Z(z_s+c+f)$ fixes every basis word of the logical zero state. The residual is $Z(f)$ up to $Q$ and a phase. Interchanging $X,Z$ and the check matrices gives the plus preparation in the physical Fourier basis. This use of the entire kernel relies on knowing the state being prepared. On an unknown block a kernel element could implement a logical Pauli, which explains the stronger refresh requirement.

Across retained and fresh blocks, the total outgoing support is at most $(1+R_{\rm dec})S_{\rm prop}b\le ub\le t$ on each term. Different terms may have different supports.

### E.6. Destructive readout of one block

In one block put $D=\ker H_Z$ and $S_X=\operatorname{row}H_X$. The computational basis indexed by $D/S_X$ has encoding $V_i|[x]\rangle=|S_X|^{-1/2}\sum_{s\in S_X}|x+s\rangle$. For a physical word $z$,

$$
\langle z|V_i =
\begin{cases}
|S_X|^{-1/2}\langle[z]|,& z\in D,\\
0,&z\notin D
\end{cases}.
$$

For computational readout, fix a reported word $y$. In each nonzero Pauli term, propagation through the basis change and pointer circuit selects a word $z\in D$ with $|y+z|\le a^{D_{\rm step}}t+S_{\rm prop}b$. In the computational basis the identity $\langle y|X(x)Z(v)=(-1)^{v\cdot(y+x)}\langle y+x|$ gives the phase. With a separate pointer, the unmeasured copy holds the selected word up to a Pauli on that term and can be included in the auxiliary output.

Apply $r_{H_Z}$ to $H_Z y=H_Z(y+z)$ and report the class of $y+r_{H_Z}(H_Zy)$. By (E3), $|y+z|\le\theta n_i$. The refresh guarantee with zero syndrome noise gives $y+z+r_{H_Z}(H_Z y)\in S_X$. The corrected word is therefore legal and has the same class as every $z$ contributing to this record. Extend the class projection linearly to all words to define the rule outside the promise.

For Fourier readout, $\langle z|\mathsf H^{\otimes n_i}V_i|[x]\rangle$ equals $2^{-n_i/2}|S_X|^{1/2}(-1)^{z\cdot x}$ on $\ker H_X$ and vanishes elsewhere. Restriction to $D$ identifies $\ker H_X/\operatorname{row}H_Z$ with the dual of $D/S_X$, since $D^\perp=\operatorname{row}H_Z$. The same correction with $H_X$ therefore selects a unique logical Fourier bra. The spectator blocks undergo refresh, and their deviations may be correlated with the readout.

### E.7. From records to instruments

Include the incoming syndrome, inactive wires and private memory in the auxiliary register. At a fixed incoming classical history, let $K_h$ denote the Kraus operator for a refined record $h$ of the step. In the coordinates of Sec. E.2, the calculations above give

$$
K_h J_{\rm in}=J_{\rm out}\bigl(U_\lambda\otimes L_h\bigr), \tag{E4}
$$

where identities on the reference and auxiliary systems are implicit. The decoded outcome $\lambda=\lambda(h)$ determines $U_\lambda$. For a unitary or preparation there is a single label and $U_\lambda$ is the ideal logical isometry. For a readout it is the decoded bra tensored with the identity on all spectators. For each incoming syndrome every nonzero term has the same logical factor. Its phase, amplitude and outgoing syndrome enter the auxiliary map. Summing the amplitudes and extending linearly over incoming syndromes defines a single $L_h$ and retains all interference terms in the density operator.

At each node of the causal tree of a step the next instrument satisfies $\sum_j B_j^\dagger B_j=I$ for the controls fixed by its past. This holds for resets, pointer delivery, private instruments and feedback, even when later attacks or writes depend on raw outcomes within the step. All classical rules are total. Summing over children from the leaves to the root therefore gives $\sum_h K_h^\dagger K_h=I$. Apply this identity on the full CSS logical input tensored with the syndrome and auxiliary factors, before restricting to the compiler's subspaces. For an isometry, (E4) gives $\sum_h L_h^\dagger L_h=I$. For a readout it gives

$$
\sum_\lambda U_\lambda^\dagger U_\lambda\otimes
\left(\sum_{h:\lambda(h)=\lambda} L_h^\dagger L_h\right)=I.
$$

The logical factors form a resolution of the identity by nonzero orthogonal projectors, so each parenthesis equals $I$. In either case, for any joint input $\omega$ in these coordinates,

$$
\sum_{h:\lambda(h)=\lambda}\operatorname{Tr}_{\rm aux,out}
 \big[(U_\lambda\otimes L_h)\omega(U_\lambda\otimes L_h)^\dagger\big]
 = U_\lambda(\operatorname{Tr}_{\rm aux,in}\omega)U_\lambda^\dagger.
$$

Thus the subnormalized state for each decoded outcome agrees exactly with its ideal value, including the reference, even with initial correlations between the logical state, syndrome and memory. The raw records themselves may have different probabilities from their noiseless counterparts.

Apply this identity at each prior history. The adversary may use the entire history, while the prescribed logical operation depends only on the relevant decoded outcomes. Summing over the remaining records, including internal outcomes of the compiler once they are no longer needed, proves the instrument identity by induction for any finite number of steps. The outgoing radius allows direct continuation. At the final port the common recovery of Sec. E.2 may be followed by the inverse of the designated logical embedding on its image. $\square$

**Coherent choices of support.** The weight bound used throughout the proof applies to the composite attack in a fault slot. Conditional on each past classical history, Eq. (2) allows

$$
A_{\nu j}=\sum_{P:\,|\operatorname{supp}P|\le b} P\otimes B_{\nu j P},
 \qquad \sum_{\nu,j} A_{\nu j}^\dagger A_{\nu j}=I.
$$

Here $P$ ranges over Pauli words on all $N$ wires, $B_{\nu j P}$ acts on private memory, $\nu$ denotes a private outcome and $j$ a Kraus index. Within one $A_{\nu j}$ the supports may cover the whole machine. A private quantum register can, for example, control which subset receives a unitary and later interfere the alternatives.

The estimates in Secs. E.3–E.6 count one Pauli term per layer. Since the decoded bra is common to all terms with the same delivered words, their coherent sum preserves (E4). Completeness concerns the $A_{\nu j}$ themselves. This is why the instrument identity holds after summing unrequested records, without assigning a probability to a choice of $P$. It need not hold after postselection on a raw or private outcome.

### E.8. Efficient decoding of the arithmetic blocks

In dimension nine, placing the qubits in degree three allows two consecutive fillings in either direction. The first removes the part of a report error detected by the next differential. The second controls the remaining error, even when the ideal preparation report has linear weight.

We adapt the adjacent-degree repair of Han and Liu [39, Lemma 6.12]. For parallel cubical decoding and elimination in zero preparation see Nguyen and Pattison [57, Secs. 6.5–6.6] and their Remark 3.22. We use the local filling, walk and duality estimates of Gay and Jeronimo [48] with the conventions of Sec. A.4. The spectral bound used for distance also controls the number of vertices at which a local correction decreases the weight.

**Proposition E.2 (deterministic single-shot decoding).** For the blocks of Appendix A, the maps $r_H,p_H$ exist with uniform $\theta>0$ and $R_{\rm dec}\ge1$. After deterministic polynomial preprocessing, each map on a block of binary length $n$ has a bounded-fan-in Boolean circuit of size $O(n^2)$ and depth $O(\log(2n))$. These bounds include class extraction for destructive readout. All circuits are defined on every record.

*Proof.* Retain all syndrome coordinates, inserting a known zero for each omitted zero row. Table IV specifies the differential $T$ following each check matrix $H$, with $TH=0$. Here $\partial_p=(\delta^{p-1})^*$ is the field-linear boundary in dual stalk bases. Expand cochains in $\mathfrak b$ and chains in $\mathfrak b^\vee$, as in Lemma 10.1 of Ref. [48].

**TABLE IV. Two successive fillings in each CSS sector.** The decoder first fills the report defect under $T$ and then fills the repaired syndrome under $H$. The last column lists output cochain degrees in the order $H,T$, after passage to the dual cosheaf for the $X$ checks.

| Check sector | $H$ | $T$ | Output degrees for $H,T$ |
|---|---|---|---|
| $H_Z$ | $\delta^3$ | $\delta^4$ | $4,5$ for the given cosheaf |
| $H_X$ | $\partial_3$ | $\partial_2$ | $7,8$ for the dual cosheaf |

**Small closed inputs.** For each of the four maps $D$ in the two middle columns, we construct a deterministic $F_D$ with common constants $\mu>0$, $K\ge1$ such that

$$
b\ \text{closed},\quad |b|\le\mu n
   \quad\Longrightarrow\quad D F_D(b)=b,\qquad |F_D(b)|\le K|b|.
$$

A word is closed if the differential following $D$ kills it. For $D=H$ this means $b\in\ker T$. For $D=T$ the next differential is $\delta^5$ in the first row and $\partial_1$ in the second. The small-weight restriction lets us fill closed words without assuming $\ker T=\operatorname{im}H$.

For a cochain output degree $j$ in Table IV, let $Z_j$ count the $j$-faces and let $\|\cdot\|$ count nonzero face blocks. Denote by $A_i$ an upper bound on the number of $i$-faces above one vertex. The parameters $A_i$ are fixed and $Z_j=\Theta(n)$. For either cosheaf, Theorem 8.2 of Ref. [48] excludes nonzero locally minimal cocycles below a fixed fraction of $Z_j$. For the dual cosheaf $\mathcal K$, Lemma 9.3 of Ref. [48] supplies the compatible charts with dual local codes. The monomial equivalences of Sec. A.4 and Theorem 13.1 of Ref. [48] give the same universal expansion constant for every nonempty subfamily in those charts. All four degrees are strictly below nine.

At each vertex $v$ enumerate the $(j-1)$-cochains $u$ supported on faces containing $v$. If adding $\delta u$ strictly decreases the current block weight, perform one such move in a fixed order and accumulate $u$. The test and update use only the star of $v$, of constant size over the fixed field. Each move preserves closedness and decreases the weight by at least one. The local minimality bound therefore forces termination at zero for every sufficiently small closed input. The accumulated filler has block weight at most $A_{j-1}\|b\|$. This is the descent of Sec. 8.2 of Ref. [48]. Even outside the promise there are at most $Z_j$ moves. A sequential queue of improving vertices takes $O(n)$ word operations because only intersecting stars need retesting. The maps $F_D$ use the parallel schedule proved below, which preserves the same weight bound.

For $D=\partial_p$, $p=3,2$, use Proposition 9.5 of Ref. [48]. Its maps $\phi_i:C_i\to C^{9-i}(\mathcal K)$ and $\psi_i$ in the reverse direction commute with the differentials, and

$$
\psi_i\phi_i+I=\partial_{i+1}h_i+h_{i-1}\partial_i.
$$

For $\partial_{p-1}b=0$, the cochain $\phi_{p-1}b$ is closed in degree $10-p$. On small inputs the descent gives $u$ with $\delta_{\mathcal K}u=\phi_{p-1}b$. Return $\psi_p u+h_{p-1}b$. Its boundary is

$$
\psi_{p-1}\delta_{\mathcal K}u+\partial_p h_{p-1}b
 = b+h_{p-2}\partial_{p-1}b=b.
$$

The maps have bounded block norm. To implement them with bounded fan-in as well as bounded fan-out, we also need bounded row incidence. The construction in Sec. 9.3 of Ref. [48] uses local complements that can be fixed by elimination in a prescribed order.

**Endpoint and incidence checks.** The homotopy identity acts in the degree $i=p-1$ of the input chain. The last repair uses $p=2$, $i=1$ and $j=9-i=8$. In these degrees Proposition 9.5 of Ref. [48] gives

$$
\delta_{\mathcal K}\phi_1 b=\phi_0\partial_1 b,\qquad
 \psi_1\phi_1 b+b=\partial_2h_1 b+h_0\partial_1 b.
$$

These identities turn a filling of $\phi_1 b$ in degree eight into a preimage of any sufficiently small cycle $b$ under $\partial_2$. The local inequalities of Theorem 6.1 of Ref. [48] hold for $0\le \ell\le j<9$, including $\ell=j$. Both the walk bound of Theorem 7.1 of Ref. [48] and the locally minimal cocycle bound of Theorem 8.2 of Ref. [48] reach $j=8$. This distinction matters because soundness for arbitrary cochains ends at $j=7$ and the chain analogue in Theorem 9.1 of Ref. [48] starts at $p=2$. The repair uses closed inputs at the endpoint.

For an incident pair $(f,u)$ in Sec. 9.3 of Ref. [48], a predecessor under a horizontal differential replaces $f$ by a facet inside $u$. A vertical predecessor replaces $u$ by an immediate coface above $f$. The numbers of predecessors and successors are bounded. Homotopies internal to a cube or an upper star have the same property. Each contraction series has at most ten terms, so the transfer maps are sums of boundedly many compositions of bounded length. Both row and column weights are therefore bounded, giving linear size and constant depth for these maps.

For explicit uniform bounds, take $M_h\ge1$ bounding the block norms of all three maps, $P$ bounding the number of bits in any stalk, and $A_*=\max_i A_i$. If the cochain routine works through block weight $\xi_{\rm dec} Z_j$, take

$$
\mu\le\frac{\xi_{\rm dec}}{M_h}\min_j\frac{Z_j}{n},
 \qquad K=P(M_h^2 A_*+M_h).
$$

The ratios have a positive uniform lower bound over all profiles and levels by the face counts. The estimates $\|b\|\le |b|\le P\|b\|$ give the stated constants for both direct and transferred fillings.

**Repair and feedback.** Choose $W\ge1$ bounding all column weights of $H,T$. Put

$$
B_e=1+KW,\qquad R_{\rm dec}=K B_e,\qquad
 \theta=\min\left\{\frac{\mu}{B_e},
                      \frac{\delta}{2(1+KW+2R_{\rm dec})}\right\}.
$$

For each $H$ choose pivot columns and extend the resulting section linearly to a binary map $J_H$ with $HJ_Hs=s$ on $\operatorname{im}H$. For every report $y$ compute

$$
z=y+F_T(Ty),\qquad r_H(y)=F_H(z),\qquad p_H(y)=J_H z.
$$

If $y=s+e$, $s\in\operatorname{im}H$ and $|e|\le\theta n$, then $Ty=Te$ is closed with weight at most $W|e|\le\mu n$, since $B_e\ge W$. The first filling gives

$$
T(z+s)=0,\qquad |z+s|\le B_e|e|\le\mu n.
$$

The second filling $f=F_H(z+s)$ satisfies $Hf=z+s$ and $|f|\le R_{\rm dec}|e|$. In particular $z$ is legal and $Hp_H(y)+s=Hf$, proving the preparation guarantee for arbitrary $s$. Only the proof uses $f$ and the unknown $s$.

For refresh let $s=Hx$ and $|x|+|e|\le\theta n$. Now $|z|\le W|x|+B_e|e|\le\mu n$ since $B_e\ge W$. Hence $Hr_H(y)=z$ and $|r_H(y)|\le K|z|$. The vector $x+r_H(y)+f$ lies in $\ker H$ and has weight at most

$$
(1+KW)|x|+2R_{\rm dec}|e|\le \delta n/2.
$$

It therefore belongs to the stabilizer subspace of the error type in question. The residual reduced weight is at most $R_{\rm dec}|e|$. The same argument with $e=0$ corrects the class of a word within $\theta n$ of $\ker H$ by applying $r_H$ to the word's syndrome.

**Parallel depth.** A sweep over a fixed number of vertex colors reduces the weight of a small cocycle by a constant factor. To quantify this decrease, write $L_{\rm GJ}, C_{\rm mix},\kappa,b_{j\ell},W_{j\ell}$ for the constants and walks of Secs. 7–8 of Ref. [48]. We have $\sum_\ell b_{j\ell}\le L_{\rm GJ}$ and $\lambda L_{\rm GJ}\le1/2$ by Sec. A.1 and Sec. 10.3 of Ref. [48]. Let $B$ denote the current support and $U$ the set of vertices admitting a strict decrease.

For every $j$-face $a$ with no vertex in $U$, we claim the pointwise inequality from the proof of Proposition 8.4 of Ref. [48],

$$
{\bf1}_B(a)\le\sum_{\ell=0}^j b_{j\ell}(W_{j\ell}{\bf1}_B)(a).
$$

Indeed for each subface $v\le a$ the restriction above $v$ is minimal modulo local coboundaries. Any improving filler there could be extended by zero and used at a vertex of $v$. Thus Theorem 6.1 of Ref. [48] bounds the local coboundary weight below by $n_1\kappa$ times the number of supported $j$-faces above $v$, where $n_1$ is the smallest directional degree. Each nonzero local output on a $(j+1)$-cube requires, by closedness, a supported facet $g$ not containing $v$. For fixed $v,g$ that cube is unique by the face intersection property. Either $g$ is disjoint from $v$ or $g\cap v$ is a facet of $v$.

Let $H_\ell(a)$ count pairs $(v,g)$ with $v$ an $\ell$-subface of $a$ and $g\in B$ containing $v$. Let $O_\ell(a)$ count such pairs with the containment replaced by disjointness in a common $(j+1)$-cube. In the intersecting exterior case the map $(v,g)\mapsto(v\cap g,g)$ has multiplicity at most $j-\ell+1$, the number of immediate cofaces of $v\cap g$ inside $a$. Hence

$$
n_1\kappa H_\ell(a)\le O_\ell(a)+(j-\ell+1)H_{\ell-1}(a),\qquad H_{-1}(a)=0.
$$

Iterating from $H_j(a)={\bf1}_B(a)$ gives coefficient $(j-\ell)!/(n_1\kappa)^{j-\ell+1}$ on $O_\ell(a)$. Each disjoint pair determines a distinct walk path. Select $v$, cross in the coordinate fixed oppositely by $g$, and finish at $g$ above the translated copy of $v$. By Eq. (7.1) of Ref. [48], the inverse path probability is at most

$$
\binom{j}{\ell}2^{j-\ell}(9-\ell)\binom{9-\ell}{j-\ell}n_9^{j-\ell+1}.
$$

Multiplying this bound by the coefficient of $O_\ell(a)$ and using $n_9/n_1\le\tau$ gives the bound by $b_{j\ell}$. This argument uses minimality only at the vertices of $a$.

At most $A_j|U|$ faces are excluded. Summing over $a\in B$ and applying Theorem 7.1 of Ref. [48] yields

$$
|B|\le A_j|U|+\lambda L_{\rm GJ}|B|
          +C_{\rm mix}L_{\rm GJ}|B|^2/Z_j.
$$

Set $\xi_{\rm dec}=1/(4C_{\rm mix}L_{\rm GJ})$. For $|B|\le\xi_{\rm dec}Z_j$, the preceding estimate gives $|U|\ge|B|/(4A_j)$. Color vertices sharing a top cube differently, using at most $\Delta+1$ colors for constant maximum conflict degree $\Delta$. Visit colors in order and perform one improving move at every currently eligible vertex of that color. The affected stars are disjoint, so the decreases add and each batch can be serialized. Every initially eligible vertex either moves or has an earlier moving neighbor. Since a move accounts for at most $\Delta+1$ such vertices, a sweep lowers the weight by at least $|B|/m_j$, with $m_j=4A_j(\Delta+1)$ integral.

Use $m_j\lceil\log_2(2Z_j)\rceil$ sweeps. Under the promise each group of $m_j$ sweeps multiplies the weight by at most $(1-1/m_j)^{m_j}\le e^{-1}<1/2$. The final integer weight is therefore zero. On every input return the accumulated cochain, applying the same transfer formula in the chain case even if a remainder survives. This fixed schedule requires no estimate of the actual noise level.

Each sweep uses $O(n)$ Boolean gates at constant depth, including the cumulative correction. The sparse part therefore uses $O(n\log(2n))$ gates. Dense linear operations, including $J_H$ and projection onto logical coordinates in the quotient, take $O(n^2)$ gates of logarithmic depth by balanced XOR trees. A chosen linear extension defines the projection even outside the kernel. The circuit family can be generated deterministically from the listed incidence and stalk data by local enumeration, greedy coloring and binary elimination. For example, with random access and charging $O(\log(2n))$ bits per address operation, $O(n^3\log(2n))$ bit operations suffice for preprocessing and $O(n^2\log(2n))$ for online evaluation per block. $\square$

## Appendix F. Moving cuts at finite entanglement fidelity

Let $\Phi$ be the normalized maximally entangled projector between the logical input and a reference of the same dimension. The entanglement fidelity of the recovered channel $\mathcal N$, with any target unitary undone, is

$$
F_{\rm e}=\operatorname{Tr}[\Phi\,(\mathrm{id}\otimes\mathcal N)(\Phi)].
$$

The target is $F_{\rm e}\ge f$ against every attack for fixed $1/2<f<1$. Write $b_{\max}^{(f)}(k,T)$ for the largest integer budget at that target in the indicated circuit class. An average over outcomes can mask a large error on a rare history. We bound the Schmidt rank on each refined history and average only at the end. A second estimate uses the probability that a sampled Pauli pattern meets the separate budget at every tick.

### F.1. A single sweep with adaptive measurements

Order the wires and write $p$ for the maximum size of the inner boundary of a prefix in the ordinary gate graph (Sec. G.1). We use only trace preservation of the recovered channel and the geometry of the gates. The code and the decoder are arbitrary.

**Theorem F.1 (single sweep).** Fix a window of $T$ successive ticks at the same positions on every execution. Allow arbitrary adaptive ordinary gates as in Sec. O.1. Assume $1\le k\le N$. If shortcuts are used, suppose that for each tick a list of at most $s$ possible shortcut pairs is fixed publicly before the run. Any subset and the operations on it may be chosen adaptively. With $s=0$ no schedule need be fixed. If the recovered entanglement fidelity is greater than $1/2$ for every predetermined Pauli pattern, then

$$
\boxed{\quad b\le \frac{N-k}{T}+(1-1/T)(p+2s).\quad} \tag{F1}
$$

In fact for $b\ge h=p+2s$, writing $u=[N-Tb+(T-1)h]_+$ with $[x]_+=\max\{0,x\}$, a predetermined attack gives

$$
F_{\rm e}\le\min\{1,2^{u-k}\}. \tag{F2}
$$

*Proof.* We reserve enough faults to close every crossing of the moving cut. Assume first $b\ge h$. Start with the empty prefix $I_0$. At tick $t$ increase its size, up to $N$, by

$$
b-p\mathbf{1}_{t>1}-s\mathbf{1}_{t>1}-s\mathbf{1}_{t<T}.
$$

Let $C_t$ be the endpoints in $I_{t-1}$ of listed pairs crossing from $I_{t-1}$ to its complement in layer $t$. Thus $C_1$ is empty, and set $C_{T+1}=\varnothing$. Write $\partial I$ for the inner boundary used to define $p$. At slot $t$ completely depolarize each wire in

$$
(I_t\setminus I_{t-1})\ \cup\ \partial I_{t-1}
                    \ \cup\ C_t\ \cup\ C_{t+1}.
$$

The union has at most $b$ members. All supports are fixed independently of the outcomes.

For $T>1$ the increments before saturation are $b-s$, then $b-p-2s$ on the $T-2$ interior ticks, and finally $b-p-s$. Their sum is $Tb-(T-1)(p+2s)$. For $T=1$ the increment is $b$. In either case $N-|I_T|=u$.

Refine each depolarization into rank-one Kraus operators and fix a full classical history. Place the incoming state on the input side of a cut. Assign each gate wholly in $I_{t-1}$ to the output side and every other gate of tick $t$ to the input side. Give all terminal identities to the output side. For an ordinary gate crossing the cut, each operand in the old prefix lies in $\partial I_{t-1}$. Its outgoing link is erased at slot $t$. Its incoming link was erased at slot $t-1$, since for $t\ge2$

$$
\partial I_{t-1}\subseteq (I_{t-1}\setminus I_{t-2})\cup\partial I_{t-2}.
$$

A mismatched operand of a shortcut belongs to $C_t$ and is guarded in both adjacent slots. All newly swept links are erased. Only the $u$ terminal links outside $I_T$ can still connect the two sides.

On each refined branch, expand these remaining links in a product basis. The map through the window factors through a space of dimension $2^u$. Fixing the classical outcomes leaves only scalar weights on classical connections. Applied to a Bell input, the branch therefore has Schmidt rank at most $2^u$ across the reference and the computer, also after a refined suffix and recovery. A normalized vector of Schmidt rank $D'$ has squared overlap at most $D'/2^k$ with the target Bell state, by Cauchy–Schwarz on its Schmidt coefficients. Summing the subnormalized contributions proves (F2). Section G.3 gives the refinement for continuous outcomes. Finally the depolarizations are a mixture of predetermined Pauli sequences. By affinity some such sequence has no greater fidelity.

If $F_{\rm e}>1/2$ is guaranteed, then $k\le u$ by integrality, proving (F1) for $b\ge h$. For any $b$ a single depolarization of $b$ wires in a single slot gives the necessary condition $b\le N-k$ by the same rank argument. When $b<h$ take the convex combination of $N-k$ and $h$ with weights $1/T$ and $1-1/T$. $\square$

**Fixed hardware.** For a fixed graph of at most $s$ extra edges one can incorporate these edges into $G$ and use the theorem with zero additional pairs. Each extra edge increases the inner boundary of any prefix by at most one. Thus one may replace $p+2s$ by $p+s$ in (F1) and (F2), using $p$ for the original grid order. On the box, $p\le2A$. Thus for any fixed target $1/2<f<1$, the order of $1+b_{\max}^{(f)}$ for the protocols of Theorem F.1 is again $B_T$ at every rate covered by Theorem O.3. For achievability, the schedule in Appendix N is public and fixed before the run. The upper bound also holds under causal attacks if the adversary learns the next candidate list before choosing its current attack, since only $C_t,C_{t+1}$ are needed in slot $t$. For private choices we can instead count the surviving shortcut indices.

**Private shortcuts at positive rate.** Allow the processor to choose shortcut pairs adaptively and keep them secret. Retain the fixed window and the requirement $F_{\rm e}>1/2$ against every predetermined Pauli sequence. For any fixed subwindow of length $1\le L\le T$, suppose $b\ge p$. Grow the prefix by $b$ wires in the first layer and $b-p$ thereafter until full. Erase the newly swept wires and the old inner boundary, omitting the shortcut guards. On any fixed trajectory, the old-prefix endpoint of each actual crossing shortcut in layers $2,\ldots,L$ leaves at most its incoming and outgoing links as additional connections. The outside operand has no output-side predecessor, and any link to an output-side successor has just been swept. There is no crossing shortcut in the first layer since the initial prefix is empty. This gives at most $2s(L-1)$ extra binary indices. The rank argument of (F2) now forces

$$
k\le [N-Lb+(L-1)p]_+ +2s(L-1).
$$

The erasures are still predetermined. Only the count uses the realized pairs.

For $s>0$ choose $L=\min\{T,\lceil k/(2s)\rceil\}$. Then $k>2s(L-1)$, and hence

$$
b\le\frac{N-k}{L}+(1-1/L)(p+2s)
     \le \frac{N-k}{T}+p+\frac{2sN}{k}. \tag{F3}
$$

For the last step, when $L<T$ use $1/L\le 2s/k$ and $k\le N$. For $b<p$, the first inequality in (F3) follows by interpolating $b\le N-k$ with $b<p$, just as in Theorem F.1. Thus for every fixed rate $0<\rho'\le\rho$ and $k=\lfloor\rho' N\rfloor\ge\rho'N/2$ for sufficiently large $N$, arbitrary adaptive control of both local gates and shortcuts preserves the order $1+b_{\max}^{(f)}=\Theta_{D,\rho'}(B_T)$ at fixed fidelity above $1/2$. At vanishing rate the last term in (F3) can be much larger than $s$.

### F.2. A binomial bound for the same sweep

In the setting of Theorem F.1, choose deterministic nonnegative integers $a_1,\ldots,a_T$ summing to at most $N$. Define

$$
g_t=p\mathbf 1_{t>1}+s(\mathbf 1_{t>1}+\mathbf 1_{t<T}),\qquad
 P_t=\Pr\{\operatorname{Bin}(a_t,1/2)\le b-g_t\}.
$$

For fixed hardware one can again use the enlarged graph and $s=0$ in this formula.

**Proposition F.2 (binomial bound).** If every predetermined Pauli pattern respecting the budget gives $F_{\rm e}\ge f$, then

$$
\boxed{\quad f\prod_{t=1}^T P_t\le 2^{N-k-\sum_t a_t}.\quad} \tag{F4}
$$

*Proof.* Grow the prefix by exactly $a_t$ wires at tick $t$. Retain the complete depolarizations on $\partial I_{t-1}\cup C_t\cup C_{t+1}$, which cost at most $g_t$ wires. On each newly swept wire apply the channel

$$
\mathcal M(\rho)=\tfrac12\rho+\tfrac16(X\rho X+Y\rho Y+Z\rho Z).
$$

This is the equally weighted mixture of the three nonselective Pauli measurements, since measuring $P$ and forgetting the outcome gives $(\rho+P\rho P)/2$. Each of the six measurement projectors has rank one. On wires receiving both channels, their composition still has a rank-one Kraus representation. The rank argument of (F2) therefore bounds the fidelity of this entire experiment by the right side of (F4).

Alternatively sample all the Pauli operators independently, including the uniform Paulis for the guards. The event that every tick has at most $b-g_t$ nonidentity samples on the newly swept wires has probability $\prod_t P_t$. On this event each realized pattern is admissible, even when the two supports overlap. On its complement the fidelity is nonnegative. The average is the same as in the rank calculation, giving (F4). The rank bound is applied to the unconditioned channel. Conditioning enters only in the lower bound on its fidelity. $\square$

Two consequences illustrate the dependence on $k$. Set $g=\max_t g_t$, $n=\lceil N/T\rceil$ and choose balanced increments $\lfloor N/T\rfloor$ or $n$ summing to $N$. For every $k\ge1$ we have

$$
b<g+\frac n2+\sqrt{\frac n2\ln\frac{4T}{2f-1}}. \tag{F5}
$$

Indeed $\Pr\{\operatorname{Bin}(n,1/2)>n/2+x\}\le\exp(-2x^2/n)$, by applying the exponential moment bound $\cosh(u/2)^n\le\exp(nu^2/8)$ to the centered sum. If (F5) failed, the product in (F4) would be at least $1-(2f-1)/4$, by a union bound. Multiplication by $f$ would give strictly more than $1/2$, contradicting (F4).

For $T=o(N)$ and $b\ge g$, the binary entropy $H_2(x)=-x\log_2x-(1-x)\log_2(1-x)$ gives

$$
\frac{k}{N}\le 1-H_2\!\left(\min\left\{\tfrac12,
                          \frac{(b-g)T}{N}\right\}\right)+o(1). \tag{F6}
$$

To see this put $j_t=\min\{\lfloor a_t/2\rfloor,b-g\}$. The probability $P_t$ is at least $2^{-a_t}\binom{a_t}{j_t}$, and
$\binom{a_t}{j_t}\ge 2^{a_tH_2(j_t/a_t)}/(a_t+1)$ by using the mode of the binomial law with parameter $j_t/a_t$. Uniformly in $t$, $j_t/a_t$ differs from the argument of $H_2$ in (F6) by $O(T/N)$. Apply uniform continuity and $T\log(n+1)=o(N)$ in the base-two logarithm of (F4). For example, at $(b-g)T/N=0.1$ the entropy loss is $H_2(0.1)>0.46$. The estimate applies to arbitrary adaptive ordinary instruments and to a fixed recovery tested at constant fidelity.

## Appendix G. The spacetime Singleton bound

### G.1. General graph formulation

At the beginning of the window the wires may be entangled in an arbitrary encoding. During the window the controller can select even the disjoint gates of a single tick sequentially. We use only predetermined Pauli faults.

Let $G$ be the graph on wires in which the support of each ordinary gate is a clique. We allow additional two-wire gates on arbitrary pairs, at most $s$ per tick. Both kinds of gates may be adaptive. For an order of the wires, write

$$
p=\max_{I\text{ a prefix}}\big|\{v\in I:\exists w\notin I,\ vw\in E(G)\}\big|.
$$

Here and below $p$ is a property of the chosen order. Minimizing over orders gives the vertex separation number, which Kinnersley [62] proved equal to the pathwidth of $G$. All bounds hold for every order.

**Theorem G.1 (four simultaneous sweeps).** Consider a protocol with a finite maximum duration. Suppose the overall channel on $k>0$ qubits is a specified unitary for every permitted attack. Take any window of $T\ge1$ successive physical ticks reached with positive probability on the fault-free maximally mixed input. The trajectory-dependent assertions below hold almost surely on this event, including for standard Borel measurement outcomes. Then, writing $h=5p+s$,

$$
\boxed{\quad b\le \frac{N-k}{4T}+2\left(1-\frac1T\right)h.\quad} \tag{G1}
$$

For the version with variable shortcut counts, let $s_j$ count the actual additional gates of tick $j$ on the chosen trajectory. Set $h_1=h_{T+1}=0$ and $h_j=5p+s_j$ for $2\le j\le T$. If $h_t+h_{t+1}\le b$ for every $1\le t\le T$, then

$$
k+4Tb\le N+8\sum_{j=2}^T h_j. \tag{G2}
$$

The same argument applies to an isometry with an exact left inverse. The encoding may change during the computation.

At $T=1$, (G1) is the ordinary quantum Singleton converse for $b$ arbitrary errors. The term $N/(4T)$ retains the same coefficient for long windows up to an additive cost controlled by the geometry. Exact correction is used to compare pairs of error patterns on a common trajectory. Appendix F treats bounds on average fidelity.

### G.2. Proof of Theorem G.1

The proof turns four moving regions of the circuit into two correctable erasures of the final state. The factor four comes from using two error patterns in the Knill–Laflamme condition, then applying the Singleton entropy argument to two disjoint erased regions. We first explain why the error patterns can be chosen on a common trajectory even when the computer adapts to measurements.

**A common recovery on a fixed history.** Begin with discrete records. Fix a positive-probability trajectory up to and including the window, refining instruments, discards, randomness and the initial encoding into Kraus choices so that its fault-free Kraus operator from the logical input to the $N$ wires is nonzero. Keep the classical records fixed. The controller uses only classical data, so each quantum layer on this trajectory is a tensor product of specified linear maps. Place a terminal identity on each wire immediately after the last attack slot. Use no faults outside the window.

Let $K_E$ be the resulting operator for a specified Pauli pattern $E$ with at most $b$ nonidentities at each tick. The suffix beginning with this classical state, including the recovery and a left inverse of the desired operation, has Kraus operators $D_\alpha$ independent of $E$. Any impossible history contributes a zero operator. Since the entire corrected channel is the identity, each $D_\alpha K_E$ is proportional to the identity by positivity and rank one of the identity channel's Choi matrix. Hence

$$
K_F^\dagger K_E=\sum_\alpha (D_\alpha K_F)^\dagger D_\alpha K_E
                 \ \in\ \mathbb C I. \tag{G3}
$$

Here the controller is defined on every record and the run has a finite maximum duration. Extending any unspecified off-promise action by an arbitrary channel makes the suffix trace preserving, as used in the first equality. Taking both patterns trivial shows that the chosen nonzero fault-free operator is a rescaled isometry, hence $N\ge k$.

For standard Borel records, Sec. G.3 establishes this conclusion outside a common null set.

Equation (G3) is the Knill–Laflamme condition [2] on a fixed classical history. It holds on the linear span of the allowed operators on either side separately. In particular one can insert arbitrary single-wire matrices on a chosen budgeted support at each tick and take linear combinations of the resulting trajectories. After fixing the trajectory, we select from a family of predetermined patterns for which (G3) already holds simultaneously.

**Four regions.** First prove (G2). Put

$$
c_t=b-h_t-h_{t+1},\qquad C=\sum_{t=1}^T c_t.
$$

Partition the wire order into consecutive intervals

$$
R_1,\quad R_0,\quad R_2,\quad R_3,\quad R_4.
$$

Give each $R_i$ for $i>0$ at most $C$ wires, with their sizes summing to $\min\{N,4C\}$. The residual interval $R_0$ has size $(N-4C)_+$, and any interval may be empty. Color all wires zero initially. In $R_1,R_3$ advance from the left, and in $R_2,R_4$ advance from the right. By the end of tick $t$ give color $i$ to the first $\min\{|R_i|,\sum_{u\le t}c_u\}$ wires encountered in that direction in $R_i$, for $i>0$. Other wires retain color zero. Thus each color acquires at most $c_t$ new wires per tick. Write $\ell_t(v)$ for the resulting color.

At all times the runs of colors from left to right, with empty runs omitted, are

$$
1,\quad 0,\quad 2,\quad 3,\quad 0,\quad 4.
$$

The uncolored parts of $R_1,R_2$ join $R_0$. The other two uncolored parts meet between $R_3$ and $R_4$. There are at most five changes of color. The four regions are bookkeeping for four separate uses of the error condition. An attack never needs to corrupt all four advancing fronts in a single tick.

Give each gate in layer $j$ the color $\ell_{j-1}$ of its rightmost operand and give each terminal identity the final color of its wire. Let $L_j$ consist of the operands whose $\ell_{j-1}$ color differs from that of their gate. For each ordinary gate every such operand lies in the inner boundary of a prefix ending at one of the color changes before the rightmost operand. Thus $|L_j|\le5p+s_j$ since each extra pair contributes at most one operand. In particular $L_1=\varnothing$. Put $L_{T+1}=\varnothing$ and let the reserved wires at attack slot $t$ be

$$
G_t=L_t\cup L_{t+1}.
$$

The cost is at most $h_t+h_{t+1}$. Each mismatched operand must be isolated on both sides of its gate.

A three-wire sweep illustrates why one guard can fail. Number the wires $0,1,2$. After an idle layer depolarize wires 0 and 1. In the second layer exchange wires 1 and 2. If the second slot depolarizes only the newly swept wire 2, the original input on wire 2 survives on output 1. Depolarizing the old boundary wire 1 again closes this path. The same two-sided rule applied to the four regions gives Fig. 2(b).

At every reserved link expand $I=|0\rangle\langle0|+|1\rangle\langle1|$. Some joint choice leaves a nonzero trajectory operator $K$, since their sum is the nonzero fault-free operator. Fix this choice. Each such link now consists of a separate bra and ket, so it transmits no quantum index. On any remaining link at slot $t$ the colors of its incident tensors are precisely $\ell_{t-1}(v)$ and $\ell_t(v)$. Consequently every surviving change is from $0$ to some $i>0$. Call these links $J_i$, with at most $c_t$ of them per $i$ at slot $t$. There are no links between two distinct nonzero colors and no return links to color zero.

**From links to output erasures.** Contract all tensors of each color. The result, up to ordering the factors, is

$$
K=(I_{R_0}\otimes B_1\otimes B_2\otimes B_3\otimes B_4) A ,
 \qquad B_i:\mathcal H_{J_i}\longrightarrow \mathcal H_{R_i}.
$$

Here $A$ contains the complete input, including the initial resources, the prefix before the window, the color-zero tensors and the residual outputs. The maps $B_i$ can be singular. With the classical history fixed, all quantum links between these factors have been accounted for.

For a single $i$, replacing $B_i$ by $B_i P_i$ for **any** operator $P_i$ on $\mathcal H_{J_i}$ gives an operator in the span used in (G3). Indeed, expand $P_i$ as a sum of simple tensors over the individual links, including links at different times. In every summand the support in slot $t$ consists of $G_t$ and at most $c_t$ additional wires. Linearity of (G3) permits this sum even when the tensor factors refer to different ticks.

For arbitrary $O_i$ on the terminal region $R_i$, set $M_i=B_i^\dagger B_i$. Since $\operatorname{im} M_i=\operatorname{im} B_i^\dagger$, there exists $P_i$ satisfying

$$
M_i P_i=B_i^\dagger O_i B_i.
$$

For example take $P_i=M_i^+ B_i^\dagger O_i B_i$ using the Moore–Penrose inverse. Taking adjoints of the corresponding equation for $O_j^\dagger$ supplies $Q_j^\dagger M_j=B_j^\dagger O_j B_j$. For $i\ne j$ use the replacement $B_iP_i$ on the ket side of (G3) and $B_j Q_j$ on the bra side. Each side independently pays the guard cost and the cost of just one region. This proves

$$
K^\dagger(O_i\otimes O_j\otimes I_{\rm rest})K\in\mathbb C I.
$$

Also $K^\dagger K$ is a strictly positive multiple of $I$ by (G3) and the choice $K\ne0$. Thus the normalized isometry corrects erasure of either $R_1R_2$ or $R_3R_4$, including all their joint operators by linearity.

For the Singleton entropy argument of Grassl, Huber and Winter [21], apply this isometry to half a maximally entangled state with reference $Z$. Put $X=R_1R_2$, $Y=R_3R_4$. The matrix identities just proved give $\rho_{ZX}=\rho_Z\otimes\rho_X$ and $\rho_{ZY}=\rho_Z\otimes\rho_Y$. Purity and subadditivity in bits imply

$$
k+S(X)=S(YR_0)\le S(Y)+S(R_0),\qquad
 k+S(Y)=S(XR_0)\le S(X)+S(R_0).
$$

Consequently $k\le |R_0|=(N-4C)_+$. As $k>0$, this forces $4C\le N-k$, as asserted in (G2).

**Uniform bound.** If $b\ge 2h$, (G2) gives (G1). If $T=1$ it applies without this assumption. For $T\ge2$ and smaller $b$, the endpoint costs are $h$ and interior costs $2h$. When $h\le b<2h$ one can still use just a two-tick subwindow, for which both costs are at most $h$. This gives $(N-k)/8+h\ge b$. The right side of (G1) is the convex combination of $(N-k)/8+h$ and $2h$ with weights $2/T$ and $1-2/T$. Finally, for $b<h$ the right side already exceeds $b$ whenever $T\ge2$. This completes the proof. $\square$

**Application to the box.** In lexicographic order the inner boundary of a prefix is contained in its last partial slice and the preceding $r$ slices perpendicular to the first axis. Thus $p\le W(r+1)m^{D-1}\le2A$. Applying (G1) to the whole memory and to a one-tick window proves (O2). More generally apply (G1) both to the specified window and to its first tick. This proves the converse in Theorem O.3.

For the square of Sec. II.A one can use the smaller graph with just horizontal and vertical nearest-neighbor edges for ordinary gates. Order by columns, and within each column from top to bottom. In a prefix containing $j$ sites of the current column, at most $m-j$ sites of the preceding column and $j$ of the current one belong to the inner boundary. Hence $p\le m$. Equation (G1) and the one-tick bound give the converse of Theorem 1 with $5m+s$ in place of $10A+s$, even when the extra pairs are chosen anew in each layer. The same ordering gives $p\le m+s$ after including a fixed set of $s$ extra edges in the graph, as used in Appendix F.

**Uniform qudit dimension.** The converse is unchanged for $N$ wires and $k$ logical systems of the same dimension $q\ge2$, even if $q$ varies with $N$. Use products of the $q$-dimensional cyclic shift and phase matrices in place of Paulis. They are an operator basis by trace orthogonality. Expand each reserved identity in $q$ rank-one projectors and take the entropies in base $q$. This extension uses only the argument for the upper bound.

### G.3. General outcome spaces

For discrete records the argument of Sec. G.2 applies to every positive-probability trajectory. For measurable instruments on standard Borel outcome spaces, assume the physical choices are measurable functions or probability kernels of the earlier record. At a given gate and past history $x$, let $J_x(B)$ be the unnormalized Choi matrix of the operation for outcome set $B$ on input dimension $d$. The probability kernel $\mu_x(B)=\operatorname{Tr}J_x(B)/d$ dominates every matrix entry by positivity.

The positive matrix density with respect to $\mu_x$ can be chosen jointly measurable. Indeed take refining finite partitions generated by the first $n$ sets of a countable generator. On each atom $B$ take $J_x(B)/\mu_x(B)$, using zero for a zero denominator. For fixed $x$ these are bounded conditional expectations of the entrywise Radon–Nikodym derivatives, with trace at most $d$. Martingale convergence gives the density almost everywhere. Taking the limit where it exists and zero elsewhere gives the claimed measurable choice. Reshape the columns of its positive square root into a finite Kraus list.

Compose these scalar kernels in time order, taking products over disjoint gates, including classical random choices and counting measure on the finite Kraus indices. Stop this construction at the window end and restrict to records reaching it. The resulting reference measure is common to all precommitted Pauli patterns because the gate chosen at a specified history is the same for all patterns. Each $K_E$ is now a product of Kraus densities in the same circuit diagram.

At a fixed history take a finite measurable Kraus list of the entire trace-preserving suffix channel by the same Choi square-root construction. For each $E$ the integral of the positive Choi contributions of $D_\alpha K_E$ is bounded by the rank-one Choi matrix of the identity, since paths terminating earlier contribute a positive remainder. Projecting onto its orthogonal complement shows proportionality to the identity almost everywhere. There are only finitely many Pauli patterns and suffix indices, so (G3) holds simultaneously outside one null set. The fault-free trajectory law on the maximally mixed input has density $2^{-k}\operatorname{Tr}(K_I^\dagger K_I)$ there. Thus almost every reached trajectory has both the common identity (G3) and a nonzero fault-free operator. Intersecting over the finitely many windows preserves this conclusion. In particular any window reached with positive probability suffices for (G1), and (G2) uses the actual shortcut counts almost surely.

## Appendix H. From a trilinear form to addressable qubits

A block prepared in the all-plus state contains every logical label in superposition. To couple just one qubit to that block, the phase must be controlled on the entire support of the prepared state. Theorem H.1 reduces this task to a factorization on three subspaces of bounded dimension. A nonzero trilinear form on those subspaces gives an auxiliary qubit on each side. The matrix multiplying the form then selects the memory address. In this appendix $s$ counts elementary steps for state preparation.

### H.1. A compilation criterion

For a binary vector space $V$, a block has computational labels $x\in V$ and Fourier labels $\lambda\in V^*$. We use

$$
|S\rangle_{\rm u}=|S|^{-1/2}\sum_{x\in S}|x\rangle,\qquad
 \langle\widehat\lambda|x\rangle=|V|^{-1/2}(-1)^{\lambda(x)}.
$$

Here $S$ can be an affine subspace of $V$. A linear map $F:V\to V'$ is available if we can perform the reversible addition on separate blocks,

$$
\operatorname{ADD}(F)|x,y\rangle=|x,y+Fx\rangle.
$$

This gate is its own inverse even when $F$ has a kernel. We count operations on ideal encoded blocks here. Theorem H.3 and Appendix E specify the physical implementations needed for fault tolerance.

**Theorem H.1 (logical compilation).** Let the three source spaces be $V_1,V_2,V_3$ and the two target spaces be $U_1,U_2$, allowing coincidences. Assume the following operations use a bounded number of blocks. Each primitive takes a constant number of elementary steps unless a cost is specified. Every preparation must succeed on each branch of positive probability.

1. On any type we can prepare $|0\rangle$ and the full uniform state, translate labels, apply phases $Z_\lambda|x\rangle=(-1)^{\lambda(x)}|x\rangle$, add between blocks of the same type, and measure an entire block destructively in either basis.
2. The maps $D_i:V_1\to U_1$ and $C_j:V_2\to U_2$ are available as additions. A diagonal gate applies the phase $(-1)^{\Phi}$ for a binary trilinear form on $U_1\times U_2\times V_3$.
3. There are subspaces $W_a\subseteq V_a$ of dimensions at most a constant $d_0$. Using the above block operations and any other available additions between these types, we can prepare each $|W_a\rangle_{\rm u}$ in at most $s\ge1$ elementary steps with a bounded number of blocks, using classical feedforward. For a nonzero binary trilinear form $T$ on these subspaces and a binary matrix $M$ of rank at least $k$, the phase factors as

$$
\boxed{\ \Phi(D_i x,C_j y,z)=M_{ij}T(x,y,z)
 \quad\text{on }W_1\times W_2\times W_3.\ } \tag{H1}
$$

4. For some $k$ independent rows of $M$, there is a matrix $L_{\rm dual}$ such that the corresponding rows of $M L_{\rm dual}$ form $I_k$. Each addition of $\sum_j (L_{\rm dual})_{jm}C_j$ has constant cost.

Then a fixed subspace of a single $U_1$ block encodes $k$ qubits. At any prescribed distinct addresses we can implement $\mathsf H,X,Z,\mathrm{CNOT},\mathrm{CCX}$, computational measurement, reset and basis preparation in $O(s)$ steps per elementary logical operation. Preparing the entire zero memory costs $O(ks)$ steps. The bounds hold for every measurement record and require only a constant number of blocks, depending on $d_0$ and the primitive implementations. The resulting instruments agree with their ideal counterparts on arbitrary complex inputs entangled with a reference.

*Proof.* Choose any entry of $M$ equal to one. Add the two images into zero target blocks, apply the phase and undo the additions. This implements $(-1)^T$ on the full indicated product and restores the target blocks. We next restrict each argument of this gate to an encoded qubit.

### H.2. Extracting a qubit from a nonzero form

Maintain three subspaces $A,B,C$ initially equal to $W_1,W_2,W_3$, with preparations of their uniform states and with $T$ nonzero on their product. Define the radical $R_A=\{a\in A:T(a,B,C)=0\}$ and define $R_B,R_C$ by permutation. These spaces will be recomputed after every restriction.

**Kernel reduction.** Fix $c\in C$ such that $P=T(-,-,c)$ is nonzero. With the third argument in the known basis state $|c\rangle$, couple the uniform states on $A,B$ by this phase and measure the second block in the Fourier basis of $V_2$. At label $\lambda\in V_2^*$ the coefficient of $|a\rangle$ is proportional to

$$
\sum_{b\in B}(-1)^{P(a,b)+\lambda(b)}
 =|B|\,\mathbf 1_{P(a,-)=\lambda|_B}.
$$

Thus the postmeasurement state is uniform on a coset of the left kernel $K$ of $P$. Translate by one solution to prepare $|K\rangle_{\rm u}$.

If $K$ strictly contains $R_A$, replace $A$ by $K$. This decreases dimension, since $P\ne0$, and preserves a nonzero value of $T$, since $K$ contains a vector outside $R_A$. Test all choices of fixed and measured operands, keeping the physical slots of the gate in their original order.

**Quotient operations.** If no such reduction applies, the left and right kernels of every nonzero contraction are exactly the corresponding radicals. Each contraction therefore induces a perfect pairing of the two quotient spaces. Since the tensor is nonzero, this proves that $A'=A/R_A,B'=B/R_B,C'=C/R_C$ all have the same dimension $d\ge1$. Every nonzero quotient element induces a perfect pairing of the other two quotients.

Encode the label $[a]\in A'$ as $|a+R_A\rangle_{\rm u}$, and likewise on the other sides. Applying the kernel procedure to any nonzero contraction on $A\times B$ prepares $|R_A\rangle_{\rm u}$, the quotient zero. The uniform state on $A$ is already uniform on quotient labels. Same-side addition permutes the two independent radical labels, so it adds the quotient labels coherently. Translations use representatives, and quotient phases extend to linear functionals on the ambient space.

Computational readout refines a quotient outcome by an equally weighted choice in its coset. Fourier readout of a coset state is zero unless the observed functional annihilates its radical. In detail,

$$
\langle\widehat\lambda|a+R_A\rangle_{\rm u}
 =\sqrt{|R_A|/|V_1|}\,(-1)^{\lambda(a)}\mathbf 1_{\lambda|_{R_A}=0}.
$$

Thus the observed functional descends to $\bar\lambda\in(A')^*$ by $\bar\lambda([a])=\lambda(a)$. The amplitude factor is independent of the input label.

Let $P$ now denote any of the perfect pairings, say on $A'\times C'$. Prepare the target uniform on $C'$, apply the pairing phase using a fixed middle argument, and measure the source in the Fourier basis. On label $\lambda$ the target receives, up to an input-independent scalar,

$$
(-1)^{\bar\lambda([a])}F_P|[a]\rangle,\qquad
 F_P|[a]\rangle=2^{-d/2}\sum_{c'\in C'}(-1)^{P([a],c')}|c'\rangle.
$$

Translate the target by the unique $c'_\lambda$ with $P(-,c'_\lambda)=\bar\lambda$. This cancels the sign. Orthogonality of characters gives $F_P^{-1}=F_{P^{\top}}$. Each corrected branch is a scalar times the same isometry, including on a superposition entangled with other registers.

**Reduction by a bilinear product.** Suppose $d>1$. Choose nonzero $a_0\in A'$ and $b_0\in B'$. Identify the first two quotients with $D=(C')^*$ by

$$
\alpha(a)=T(a,b_0,-),\qquad \beta(b)=T(a_0,b,-).
$$

Both are isomorphisms by perfectness. On $D$ define the bilinear product

$$
\mu(x,y)=T(\alpha^{-1}x,\beta^{-1}y,-).
$$

It has two-sided unit $e=\alpha(a_0)=\beta(b_0)$ and no zero divisors. Indeed, fixing a nonzero first argument makes the map in the second argument bijective.

The two transfers from the first and second sides to $C'$ now have exactly the same matrix $2^{-d/2}(-1)^{x(c')}$ in the $D$ labels. Following one by the inverse of the other transfers a label unchanged between the first two sides. Now transfer a separate target $z\in D$ to $C'$, apply the trilinear phase controlled by $x,y$ and transfer back. Since the phase changes the character of $z$ to the character of $z+\mu(x,y)$, this realizes

$$
|x,y,z\rangle\longmapsto |x,y,z+\mu(x,y)\rangle.
$$

We use this gate to compute a nonzero linear map $F:D\to D$ with $e\in\ker F$. If multiplication fails to commute, some fixed $t$ makes $F(x)=\mu(x,t)+\mu(t,x)$ a nonzero linear map. The unit lies in its kernel. If multiplication commutes, take $F(x)=\mu(x,x)+x$. The two cross terms cancel in characteristic two, so $F$ is linear. Since $F(x)=\mu(x,x+e)$, the kernel is exactly $\{0,e\}$, proper for $d>1$. Neither argument assumes associativity.

In both cases compute $F$ into a zero target with the additions just constructed. To use the same label twice, add its computational label to a zero block and transfer the latter to the required side. Reverse these operations after the product addition. On a superposition the intermediate labels are correlated and the work block returns to zero.

Start the first side uniform, measure the computed target in the computational basis, and translate the control by a preimage of the result. The resulting state is uniform on the full preimage of $\ker F$ in $A$ under $a\mapsto\alpha([a])$. Replace $A$ by this proper subspace. It contains a lift of $a_0$ and hence leaves $T$ nonzero. Return to kernel reduction. Each inverse transfer uses a fresh target and the transposed pairing.

For example, take $T(a,b,c)=\operatorname{Tr}_{\mathbb F_4/\mathbb F_2}(abc)$. Every nonzero contraction is perfect, so the first kernel test makes no progress. Taking $a_0=b_0=1$ and using the trace pairing identifies the product with field multiplication. The map $x\mapsto x^2+x$ cuts the first side down to $\mathbb F_2$. Fixing a nonzero third argument then gives a rank-one pairing on the first two sides, with a one-dimensional kernel on the second side.

**Termination and cost.** Each restriction strictly lowers $\dim A+\dim B+\dim C\le3d_0$. All decisions about kernels, contractions and constants use classical linear algebra or finite search. At each stage a preparation uses a bounded number of preparations from the preceding stage and a bounded number of elementary operations. For a uniform bound $c$ on these numbers, the costs satisfy $s_{j+1}\le c(s_j+1)$, $s_0\le s$. With at most $3d_0$ stages this is $O(s)$ and the expanded preparation tree has a bounded number of calls to the initial procedures.

Evaluate that tree depth first. A call keeps only its operands, the results of completed children still needed and a constant number of temporary slots. A transfer consumes its source, and all other spent slots can be measured and released before another child starts. If the initial preparations use at most $J_0$ slots, the final ones use at most $J_0+O(1+d_0)$ simultaneous slots, counting the fixed work space for a primitive in the constants. Each recursive call uses only preparations already constructed at an earlier stage.

At termination $d=1$. Write $R_1,R_2,R_3$ for the final radicals and choose representatives $v_a$ of the nonzero quotient labels. For all binary $b_a$ and $r_a\in R_a$,

$$
T(b_1v_1+r_1,b_2v_2+r_2,b_3v_3+r_3)=b_1b_2b_3.
$$

Thus $|b_av_a+R_a\rangle_{\rm u}$ encodes an auxiliary qubit on each side. The phase gives CCZ. Each pairwise transfer using the remaining side fixed to one gives $\mathsf H$. Two transfers via the third type transport a qubit unchanged to a different type, and three transfers around the triangle apply $\mathsf H$ within one type. Use fresh, separate slots for all targets and fixed arguments. Same-type addition gives CNOT and the translations and phases give $X,Z$.

### H.3. Coherent access, initialization and ports

Relabel the independent rows in Theorem H.1 by $1,\dots,k$ and write $\widetilde C_m=\sum_j(L_{\rm dual})_{jm}C_j$. In $U_1$ define the encoding

$$
R_{\rm mem}=\sum_{i=1}^k D_iR_1,\qquad
 V_{\rm mem}|a_1\ldots a_k\rangle=
 \left|R_{\rm mem}+\sum_{i=1}^k a_iD_iv_1\right\rangle_{\rm u}. \tag{H2}
$$

The functional $u\mapsto\Phi(u,\widetilde C_m v_2,v_3)$ annihilates $R_{\rm mem}$ and takes value $\delta_{im}$ on $D_iv_1$. Both statements follow from (H1) and $(M L_{\rm dual})_{im}=\delta_{im}$. Thus the cosets are disjoint and $V_{\rm mem}$ is an isometry even when the images $D_iR_1$ overlap.

Adding $D_i$ from a first-side auxiliary qubit with label $b$ to the memory translates the memory by $bD_i v_1$ and an element of $R_{\rm mem}$. The latter permutes its uniform summands even for each fixed auxiliary representative. This gives CNOT into address $i$.

To read the address coherently, add $\widetilde C_i$ from a second-side qubit into a zero $U_2$ block, set the third-side qubit to one, apply $\Phi$ to the memory and these two blocks, and undo the addition. On every representative of the three cosets the phase is $(-1)^{a_i b}$ by (H1). The phase is independent of the radical representatives and of all spectator bits. Conjugating on the second side by $\mathsf H$ gives CNOT out of the memory.

Use identity transfers to put the auxiliary operand on the side required by each CNOT. Three alternating CNOTs now swap a chosen memory qubit with an auxiliary qubit. Swap out at most three selected coordinates into zero auxiliaries, transfer to the required types, compute, and swap back in reverse order. This implements the one-qubit gates and CNOT, and $\mathsf H$ on the target before and after CCZ gives CCX.

For computational measurement, add the addressed bit into a zero auxiliary and read that auxiliary. In a decomposition $\sum_b |b\rangle|\psi_b\rangle$ at the selected address, outcome $b$ leaves the unnormalized state $|b\rangle|\psi_b\rangle$, where $|\psi_b\rangle$ includes all other systems and any reference. Conditional $X$ followed by forgetting the outcome resets the address. Preparation in either standard basis follows by a known gate. All work slots can be released after use. A discard is the same reset with the resulting zero coordinate left unused.

**Initialization.** To prepare the entire zero memory, begin in $|0\rangle$ and maintain $|A\rangle_{\rm u}$ for the sum of images already included. Add $D_i$ from a fresh $|R_1\rangle_{\rm u}$ and measure the source in the Fourier basis. At outcome $\lambda$ the state is proportional to

$$
\sum_{r\in R_1,\,a\in A}(-1)^{\lambda(r)}|a+D_i r\rangle.
$$

Each fiber is a translate of the kernel of $(r,a)\mapsto a+D_i r$. Hence the outcome has zero amplitude unless $\lambda$ vanishes on $R_1\cap D_i^{-1}(A)$. Otherwise the rule $\ell(a+D_i r)=\lambda(r)$ defines a linear functional on $A+D_iR_1$. Extend it to $U_1$ and apply $Z_\ell$. Equal fiber sizes give precisely $|A+D_iR_1\rangle_{\rm u}$ after normalization. Repeating this step for the $k$ images in (H2) prepares $|R_{\rm mem}\rangle_{\rm u}$ in $O(ks)$ steps with one reusable source slot.

**Ports.** Unknown inputs enter in the embedding (H2), with all noninput coordinates set to zero. If no quantum input is supplied, prepare the memory by the procedure above. Additional preparations or resets required by the program are executed internally. Reset any coordinates omitted at output for a canonical interface, retaining requested classical outcomes. All port choices and the embedding can be fixed before the program is specified. Initialization and output processing takes at most $O(ks)$ steps. Each logical layer has at most $k$ nonempty disjoint gates, so serial execution of depth $L$ costs $O((L+1)ks)$ steps.

For each corrected transfer, every allowed branch operator is a scalar multiple of the same isometry. The amplitudes above also show that every possible preparation record yields the required state. These statements persist after tensoring with the identity on a reference. Summing over internal records therefore preserves the unnormalized output for each requested logical record, including in an adaptive computation. This proves Theorem H.1. $\square$

### H.4. Preparing the image of a group sum

The arithmetic construction obtains $W_a$ as the image of a group sum. Let $G=\mathrm{SL}_2(\mathbb F_q)$, $q=2^r$, act linearly on $V$ by a left action $\rho$. Assume each prescribed $\operatorname{ADD}(\rho(g))$ has constant cost. Write $\mathcal N_H=\sum_{h\in H}\rho(h)$ and $\mathcal N=\mathcal N_G$.

**Lemma H.2 (group sum).** From full zero and uniform blocks, the same-type operations in Theorem H.1 and these controlled additions, one can prepare $|\operatorname{im}\mathcal N\rangle_{\rm u}$ with a constant number of blocks and $O(r)$ elementary steps. The bound is independent of $\operatorname{rank}\mathcal N$.

*Proof.* Let $U$ and $T_0$ be the upper unitriangular and diagonal subgroups, respectively. Put $B=T_0U$ and let $w$ swap the two coordinates. Then $G=B\sqcup UwB$ with unique factors on the second cell. Indeed the first column has either zero lower entry or a unique ratio of upper to lower entry specifying the left $U$ factor. It follows that

$$
\begin{aligned}
 \mathcal N&=(I+\mathcal N_U\rho(w))\mathcal N_{T_0}\mathcal N_U,\\
 \mathcal N_U&=\prod_{j=1}^r(I+\rho(u_j)),\\
 \mathcal N_{T_0}&=I+\prod_{j=0}^{r-1}(I+\rho(t^{2^j})).
 \end{aligned} \tag{H3}
$$

The $u_j$ correspond to a binary basis of $\mathbb F_q$. For a generator $t$ of $T_0$ the product counts exponents $0,\ldots,q-1$, repeating the identity once. Characteristic two gives the last formula. In particular $\mathcal N^2=|G|\mathcal N=0$. We prepare the image without assuming that the sum is a projection.

Keep the original label $x$. Each product step forms the next linear image of $x$ in a zero slot by at most two additions. Save the input of a product until any outer identity summand has been added. There are two such outer sums in (H3).

To erase a spent slot containing $Fx$, measure it in the Fourier basis. The resulting factor is $|V|^{-1/2}(-1)^{\lambda(Fx)}$, canceled apart from normalization by $Z_{F^*\lambda}$ on the retained source. This works on arbitrary superpositions without inverting $F$. Only the source, saved inputs, current and next slots are needed. Every addition, readout and feedback ends at a block boundary where error correction is possible.

Start the source uniform and finish with labels $(x,\mathcal N x)$. Fourier measurement of the source sums a character over every fiber, so only $\lambda$ annihilating $\ker\mathcal N$ can occur. Solve $\mathcal N^*b=\lambda$ and apply $Z_b$ to the output. Equal fiber sizes give the desired state. All dual maps here are evaluated classically after readout. $\square$

### H.5. An abstract theorem for serial addressing

We combine Theorem H.1 with the error correction of Secs. E.1–E.7. The following implication applies to any code family with the stated physical implementations. An efficient decoder is required only for the bound on classical work.

Recall that a binary Calderbank–Shor–Steane (CSS) code has two binary check matrices with $H_ZH_X^\top=0$. Their rows specify commuting tensor products of $Z$ and $X$, respectively. The common $+1$ eigenspace has computational basis the uniform states on cosets of $\operatorname{row}H_X$ in $\ker H_Z$. The distance is the minimum support of a Pauli that preserves this codespace and acts nonscalarly on it.

**Theorem H.3 (from addressing to adversarial simulation).** At each width $k$ let the five types of Theorem H.1 be binary CSS codes with lengths in $[n_*,R n_*]$. For fixed $R,w,\delta,C_{\rm fill}$ suppose the codes have relative distance at least $\delta>0$, row and column weights at most $w$ in both check matrices, and

$$
\operatorname{dist}(x,\ker H)\le C_{\rm fill}|Hx|
 \qquad(H=H_X,H_Z).
$$

Their computational label spaces are $\ker H_Z/\operatorname{row} H_X$. Suppose (H1) holds with $T\ne0$, $\operatorname{rank}M\ge k$ and $\dim W_a\le d_0$ uniformly. Require the additions of Theorem H.1, including the dual columns for $k$ independent rows, and the trilinear phase to act on the full logical spaces by constant-depth physical unitary circuits on the operand blocks over the gates of Sec. II.A. The uniform states on the $W_a$ must be preparable in at most $s=s(k)$ steps by such circuits, logical Paulis, same-type addition, full zero or full plus preparation and complete block measurements in either basis, with classical feedforward and bounded simultaneous space. All bounds on depths of individual circuits, block counts and code parameters above are uniform in $k$.

Under instantaneous classical control, the simulation before routing satisfies Eq. (3) against the adaptive attacks of Sec. II.B. For some $\eta,\tau>0$ it uses

$$
N=\Theta(n_*),\qquad b=\lfloor\eta N\rfloor,\qquad
 t=\lfloor\tau N\rfloor,\qquad
 \text{quantum depth }O((L+1)ks).
$$

The deviation radius $t$ is the same at both ports. For $W_a=\operatorname{im}\mathcal N$ as in Lemma H.2, one can take $s=O(\log q)$ whenever the deck additions have the stated implementations.

If the input descriptions and preparation rules can be constructed and evaluated in polynomial time, $s$ is polynomial and the two correction rules in Sec. E.1 are polynomial-time algorithms, then the simulation overhead in classical work is also polynomial per logical layer. Here descriptions include bases, a polynomial list of relevant maps and rows, physical circuits, and the trilinear tensor restricted to the prepared spaces. This last assertion counts only the simulator's work.

*Proof.* A logical translation lifts to a binary word in $\ker H_Z$. Its tensor product of $X$ operators permutes the desired cosets. A logical functional lifts to a functional on $\ker H_Z$ vanishing on $\operatorname{row}H_X$, which extends to a dot product on the whole ambient space. The corresponding tensor product of $Z$ operators realizes the phase. Same-type addition is transversal CNOT. These facts supply the remaining unitary primitives.

Lemma E.1 supplies the nonunitary primitives and protects all waiting blocks. The filling inequality provides the two rules of that lemma by finite search, as shown in Sec. E.1. Therefore we may replace every elementary operation of Theorem H.1 by a constant number of physical layers, charging a fixed number of wires per data qubit for checks and readout. The allocation bound and constants of Lemma E.1 give the claimed relative radii, and (H2) gives the port embedding. The cost follows from Theorem H.1, with no depth-dependent reduction of the budget.

For the last assertion all kernel and quotient calculations take place in spaces of bounded dimension or amount to binary linear algebra on the supplied spaces. A right inverse on the image of any linear map can be obtained by choosing a complement to its kernel. This covers the correction of the phases in both (H2) and (H3). Section E.6 reduces complete readout to a correction rule and linear algebra as well. With at most $O(ks)$ steps per layer, including the worst-case cost of the preparations, this proves the work bound. $\square$

### H.6. The arithmetic input

We now verify the hypotheses of Theorem H.3 for serial access. For the exponent $\delta$ in Theorem O.1, fix a rational $\max\{2/3,1-\delta\}<\alpha<1$. Let $q=2^r$ with $r$ even and put $m=\lfloor q^\alpha\rfloor$. Here $m$ counts pairs of sections and $r$ is the extension degree.

By Appendix A, a fixed nine-dimensional cubical complex $X_0$ has a principal cover $\pi:\widehat X_q\to X_0$ with group $G=\mathrm{SL}_2(\mathbb F_q)$, for an appropriate prime at each sufficiently large even $r$. The lifts of each cube form one free transitive $G$-set. The local coefficient spaces have bounded dimension over a fixed field $\mathbb E$ of characteristic two. In each profile, a list of nine degree parameters, a cochain assigns a coefficient to each face of the relevant dimension. The differential sums restrictions from facets. Logical labels are degree-three cocycles modulo coboundaries. We will use the following properties.

* Each register profile of Appendix A yields a binary CSS block of length $\Theta(q^3)$ with the distance, bounded check incidence and filling bound of Theorem H.3. All cover permutations preserve the checks as families. Coefficients at a face are functions on its incident top cubes. A zero-cocycle is a compatible assignment of values on those cubes, acting by multiplication at every face. Profiles add under multiplication, with a scalar profile denoting the same increment in every direction. The resulting map commutes with the differential.
* Appendix B supplies a profile-one section $A$ and three base cocycles $\gamma_a$ of profiles $(b_{ai})_{i=1}^9$, with $b_{ai}=1$ on group $a$ of three consecutive directions and $3$ elsewhere. Their product has a nonzero weighted sum (B2). The cup product is local on a top cube. It descends under the degree condition used in Sec. H.8.
* For a fixed profile cost $d=d(\alpha)$, Appendix C supplies two dual projective families satisfying (C3). The parameter $h$ and hence $H=2^h$ of Appendix A are fixed after choosing $d$, with $H\ge72d+24$. The base, local code parameters and coefficient field are fixed before $r$ grows. Appendix D supplies the needed selection of fixed primes.

### H.7. The three-point lemma

Write $\mathcal P=\mathbb P^1(\mathbb F_q)$. For each $a\in\mathcal P$ there are profile-$d$ zero-cocycles $F_u(a),R_v(a)$ over $\mathbb E$, $1\le u,v\le m$. They satisfy, on every lift of every top cube, the identities

$$
\sum_{a\in\mathcal P}F_u(a)=\sum_{a\in\mathcal P}R_v(a)=0,\qquad
 \rho(g)F_u(a)=F_u(ga),\qquad \rho(g)R_v(a)=R_v(ga).
$$

Here $\rho(g)$ means pullback by the inverse deck transformation. Indeed the arrays in Appendix C before descent are homogeneous of degree $q-1$ in the argument. Affine summation leaves only the coefficient of degree $q-1$ in the affine variable, which the point at infinity cancels. Equivariance follows from $L_z=(g_v^{-1})^{[2^i]}$ in Sec. C.1. Both identities are linear equations with prime-field coefficients on the entire arrays, so are preserved by Frobenius conjugation at fixed point labels and by the row operations of descent.

At a chosen lift $\widetilde Q$ of a base top cube $Q$, write $f_{u,Q}(a)=F_u(a)(\widetilde Q)$ and $r_{v,Q}(a)=R_v(a)(\widetilde Q)$. For $A(Q)\ne0$, these satisfy

$$
\sum_{a\in\mathcal P} f_{u,Q}(a)r_{v,Q}(a)=A(Q)^{2d}\delta_{uv}. \tag{H4}
$$

To see this, (C3) for dual arrays and distinct arguments evaluates the group sum as $A(Q)^{2d}\delta_{uv}$. Ordered distinct pairs occur $q-1$ times each, an odd number. The unrestricted double sum vanishes, so the sum over distinct pairs equals the diagonal sum in (H4). Changing the lift precomposes every function in both families with the same projective permutation.

**Lemma H.4 (three projective arguments).** With the preceding data there are profile-$3d$ zero-cocycles $D_i,C_j$ over $\mathbb E$ for $1\le i,j\le K$ with

$$
K\ge m^3-3|X_0(9)|(q+1)^2,\qquad
 \mathcal N(A D_i C_j)=A^{6d+1}\delta_{ij},\qquad
 \mathcal N=\sum_{g\in G}\rho(g). \tag{H5}
$$

All coefficients are computable by linear algebra of size polynomial in $q$. The profile bound is independent of $q$.

*Proof.* Choose three fixed distinct points $x_1,x_2,x_3\in\mathcal P$. For $\mathbf u\in[m]^3$ form the section $D^0_{\mathbf u}=\prod_{i=1}^3F_{u_i}(x_i)$, and similarly $C^0_{\mathbf v}$ from the other family. Each product is a global zero-cocycle by multiplication of the local homogeneous forms. For $\mathbf a\in\mathcal P^3$ put

$$
d_{Q,\mathbf u}(\mathbf a)=\prod_{i=1}^3f_{u_i,Q}(a_i),\qquad
 c_{Q,\mathbf v}(\mathbf a)=\prod_{i=1}^3r_{v_i,Q}(a_i).
$$

For a coefficient row $z\in\mathbb E^{m^3}$ write $d_{Q,z}$ and $D_z$ for the corresponding linear combinations. Likewise write $c_{Q,y},C_y$.

Choose a basis $z_1,\ldots,z_K$ of the simultaneous kernel of the equations $d_{Q,z}(\mathbf a)=0$ for every $Q$ and every triple $\mathbf a$ with two equal entries. There are at most $3|X_0(9)|(q+1)^2$ equations, including triples with all entries equal. The kernel is unchanged by the initial choice of lift, even if different base cubes use unrelated lift labels.

It suffices to impose the equations on the first family alone. Choose dual rows $y_j$ under ordinary dot product, $z_i y_j^\top=\delta_{ij}$, in the full coefficient space. Set $D_i=D_{z_i}$, $C_j=C_{y_j}$.

A projective map carries $(x_1,x_2,x_3)$ to each ordered triple of distinct points exactly once. Indeed two ordered bases with their third lines represented by the respective sums determine such a map uniquely up to scalar. In characteristic two determinant-one normalization is unique. By equivariance,

$$
\begin{aligned}
 \mathcal N(D_i C_j)(\widetilde Q)
 &=\sum_{\mathbf a\ {\rm distinct}}d_{Q,z_i}(\mathbf a)c_{Q,y_j}(\mathbf a)\\
 &=\sum_{\mathbf a\in\mathcal P^3}d_{Q,z_i}(\mathbf a)c_{Q,y_j}(\mathbf a)\\
 &=A(Q)^{6d}z_i y_j^\top \qquad (A(Q)\ne0).
 \end{aligned}
$$

The second equality uses the chosen kernel and the third uses (H4) in each coordinate. Multiplication by $A$ makes both sides vanish on the remaining cubes. Products and linear combinations with these global coefficients preserve all restriction identities, including at lower faces with incident top cubes using different choices of lift. $\square$

### H.8. Action on all prepared labels

**Proposition H.5 (address rank).** The code family of Appendix A satisfies Theorems H.1 and H.3 with $K=\Omega(q^{3\alpha})$ independent rows and $O(\log q)$ preparation steps.

*Proof.* **Logical spaces.** Set $\ell=(H-4)/6$ and suppress pullbacks of scalar sections from $X_0$. Let $V_a$ be degree-three cohomology of the source profile $\ell-\Delta_a+b_{ai}$ on the principal cover, with $(\Delta_1,\Delta_2,\Delta_3)=(3d,3d,0)$. Write $U_a$ for the analogous target with profile $\ell+b_{ai}$. The third source and target coincide. On the three targets use

$$
\Phi(u,v,w)=\operatorname{Tr}_{\mathbb E/\mathbb F_2}
 \left(\zeta\sum_{Q\in\widehat X_q(9)}
 A(Q)^p(u\smile v\smile w)(Q)\right),
 \qquad p=H/2-4.
$$

Here $\zeta\in\mathbb E$ will be fixed below. This formula descends to the three cohomology groups since $3\ell+7+p=H+1$.

**Preparing the subspaces.** With the convention of Sec. C.1, $g^*h^*z(v)=z(h^{-1}g^{-1}v)=(gh)^*z(v)$. Thus $\rho(g)=g^*$ is the left representation required in Lemma H.2. In pulled-back stalk coordinates, summing over lifts defines the transfer $\pi_!$. It commutes with the coboundary, since every incident pair downstairs induces a bijection between the corresponding fibers. Pullback commutes for the same reason. Thus on cochains and cohomology one has

$$
\mathcal N=\sum_{g\in G}g^*=\pi^*\pi_!,\qquad
 W_a=\operatorname{im}(\mathcal N:V_a\to V_a).
$$

The dimension of $W_a$ over $\mathbb F_2$ is bounded by the binary dimension of the corresponding cohomology on the fixed base. Since $|G|$ is even, $\mathcal N^2=0$. To construct three classes in this image, use the pairing (H5). For $P_0=A D_1 C_1$ we have $\mathcal N P_0=A^{6d+1}$. Therefore

$$
w_a=\left[A^{\ell-\Delta_a}\gamma_a\right]
 =\mathcal N\left[A^{\ell-\Delta_a-6d-1} P_0\gamma_a\right]\in W_a.
$$

The exponents are nonnegative because $\ell\ge9d+1$ and $\Delta_a\le3d$. The section $P_0$ has profile $6d+1$, so both displayed products lie in the stated source profile. The period calculation below also proves that these three pullbacks are nonzero.

**Factorization.** For $u_a\in W_a$ choose any base cocycles $\bar u_a$ whose pullbacks represent them. The weighted sum over a fiber can be taken after evaluating their cup product because the coloring, restrictions and local formulas are preserved under the cover. For $1\le i,j\le K$ one obtains

$$
\begin{aligned}
 &\Phi\big(m_{D_i}u_1,m_{C_j}u_2,u_3\big)\\
 &\quad =\delta_{ij}\,
 \operatorname{Tr}_{\mathbb E/\mathbb F_2}
 \left(\zeta\sum_{Q\in X_0(9)}
 A(Q)^{p+6d}(\bar u_1\smile\bar u_2\smile\bar u_3)(Q)\right).
 \end{aligned} \tag{H6}
$$

Indeed a zero-cocycle multiplier restricts to the same scalar on $Q$ from any incident face. Hence the sum over lifts reduces to (H5) multiplied by $A^{p-1}$ and the cup value downstairs, valid everywhere since $p\ge1$. The right-hand trace defines a binary trilinear form $T$ independent of the choices. To check this even when two base classes have the same pullback, set $i=j=1$. The left side depends only on the three classes upstairs, since multiplication is a cochain map and $\Phi$ descends.

On the witnesses the exponent of $A$ becomes $p+6d+3\ell-6d=H-6$. Thus $T(w_1,w_2,w_3)=\operatorname{Tr}(\zeta\beta)$, where $\beta\ne0$ is the fixed-base period. Fix $\zeta$ giving trace one, which exists by nondegeneracy of the finite-field trace. In particular all three witnesses are nonzero. This proves the asserted factorization for every point of $W_1\times W_2\times W_3$.

**Physical circuits.** With the convention of Sec. A.4 the computational basis on a degree-three cochain register consists of uniform cosets of $\operatorname{im}\delta^2$ in $\ker\delta^3$. For any multiplier $m$ above,

$$
m\ker H_Z\subseteq\ker H_Z',\qquad
 m\,\operatorname{im}H_X^{\top}\subseteq\operatorname{im}(H_X')^{\top}.
$$

Consequently $(x,t)\mapsto(x,t+mx)$ permutes the two cosets bijectively onto the desired output cosets, inducing controlled addition even when $m$ has a kernel. Each binary matrix is block diagonal by face with fixed-size blocks. Each linear combination in (H5) is taken in the local coefficient space before constructing this matrix. CNOTs realizing the matrix can be scheduled by coloring the bounded-degree bipartite incidence graph. Each deck action in pulled-back bases is a permutation, so the addition of a permuted block into another is a single matching. The depth is therefore independent of the number of addresses.

The formula for $\Phi$ on cochains is a sum of binary monomials of degree three, one coordinate from each distinct block. In a given cube the number of terms is bounded by a constant because the field, the stalk dimensions and the number of ordered partitions are fixed. Every degree-three face belongs to a bounded number of cubes. Thus the hypergraph of monomials has bounded incidence, and greedily coloring intersecting triples yields a bounded-depth circuit of CCZ gates. Its phase is constant on the three input cosets by the cohomology calculation. All field operations used to determine the monomials occur in preprocessing. Lemma H.2 now gives the $O(\log q)$ preparation cost, and (H6) gives (H1) with $M=I_K$. The bound in (H5) is $\Omega(q^{3\alpha})$ because $3\alpha>2$. $\square$

### H.9. A limitation of the serial multiplier family
In Sec. C.4 the left products have a bounded number $u_0$ of singleton columns. Fix a base cube with $A\ne0$. Each even group in (C1) is invariant under simultaneous $\mathrm{SL}_2$ on $v_i=(X_i,Y_i)^\top$, since the same determinant-one change acts on each even–odd row pair. Replace each singleton $X_i$ by $[v_i,w]$ with $w=(0,1)^\top$. By Sec. C.3 the resulting products are spanned by straightened brackets. One can first use separate last vectors and then specialize them all to $w$. Every surviving product has all $u_0$ copies of $w$ in the lower row, since they occur last and $[w,w]=0$.

The row choices for the original $r$ indices give a ballot word ending at $u_0$. At each prefix the upper row has at least as many entries as the lower. With $j=(r-u_0)/2$, reflection at the first negative prefix therefore bounds the dimension by

$$
\binom rj-\binom r{j-1}
 =\binom rj\frac{u_0+1}{r-j+1}
 =O_d(q/r^{3/2}).
$$

Rotating the nodes before descent preserves this bound in the same common frame. Evaluating at each specified projective point over all lifts is linear on these forms. Hence the three-fold products span at most $O_d(q^3/r^{9/2})$ dimensions on the fiber, also after descent since matrix rank is unchanged by field extension. Equation (H5) requires $K$ independent rows there. Thus the serial construction with these particular multipliers needs $N=\Omega_d(k(\log k)^{9/2})$. This bound uses the particular determinant family in Sec. C.4.

## Appendix I. Parallel logical gates from three-point pairings

Theorem O.2 requires an entire layer of disjoint gates to run in polylogarithmically many block operations. We arrange the logical qubits on a grid $I=[n]^s$, use (H5) to couple registers along complete lines of this grid and route arbitrary permutations by a bounded number of line operations. The main preparation problem is that the coefficients obtained from a full block can be correlated across the grid. We first show how to isolate a subspace of coefficients that can vary independently at every position. Here $s$ is the logical grid dimension, $D$ a coefficient dimension and $b$ a multiplier profile.

### I.1. Preparing independent coefficients

**Lemma I.1 (independent coefficients).** Let $n\ge2$ be a power of two, $I=[n]^s$ and $M=n^s$, with $s$ fixed. Let $W$ be a binary space of fixed dimension $D$ and $X\le W^I$ contain $(\mathbb F_2w)^I$ for $w\ne0$. Consider a linear encoding $P:W^I\to U$ and a second linear map $B:U\to U'$ satisfying

$$
\ker P\subseteq K_0^I\subseteq\ker(BP),
$$

for some $K_0\le W$. Assume the block operations of Sec. H.1 and addition of $B$ are available. Suppose also that we can prepare uniform states on $P(gX)$ for every $g=\bigotimes_{j=1}^s g_j$ with $g_j\in\operatorname{GL}_n(\mathbb F_2)$ acting on the position indices. Then there is a subspace $W'\le W$ containing $w$, depending only on $X,w$, for which we can prepare the uniform state on $BP((W')^I)$ with $\operatorname{polylog}(M)$ calls, polynomial preprocessing and a constant number of simultaneous blocks.

*Proof.* Use the subgroup $G_*=\mathrm{SL}_2(\mathbb F_n)^s$, of order at most $M^3$. Each factor permutes the projective line and hence acts on the binary subspace of vectors whose entries sum to zero. We identify this subspace with $\mathbb F_2^n$ by retaining the $n$ finite entries. On one factor, summing the affine shifts of a vector gives its old infinity entry on every finite point and zero at infinity. A preliminary projective permutation can move any input entry to infinity. Adding a translate of the resulting vector that interchanges infinity and a chosen finite point isolates that entry at the chosen output point in the finite coordinates. Thus the group span contains all matrix units, also on the tensor product and its dual. Every invariant subspace of $V^I$ for any binary $V$ has the form $C^I$ by these units.

For any $S\le V^I$ put $f(L)=\mathbb E_g\dim(L\cap gS)$ for uniform $g\in G_*$. Then

$$
f(L)\le \dim L\max_{0\ne C\le V}
                  \frac{\dim(S\cap C^I)}{M\dim C}. \tag{I1}
$$

The dimension formula gives

$$
f(L_1)+f(L_2)\le f(L_1+L_2)+f(L_1\cap L_2),
$$

since $(L_1\cap gS)+(L_2\cap gS)\subseteq(L_1+L_2)\cap gS$. Also $f$ is invariant under $G_*$. Subtract $\lambda\dim L$ for the maximum ratio $\lambda$ on the right. The maximizers of $f(L)-\lambda\dim L$ are closed under sums. Their sum is invariant, hence equals $C^I$ for some $C\le V$. Its value is at most zero by the definition of $\lambda$. This proves (I1), also for the dual action.

**Selecting the coefficient space.** Write $r(\phi)=\dim\phi(X)/M$ for $\phi\in W^*$ acting coordinatewise. Take $H_*=\lceil\log_2(2DM)\rceil^2$ for large $M$. Among consecutive thresholds $1,H_*^{-1},\ldots,H_*^{-(D+1)}$ choose $a_+>a_-=a_+/H_*$ such that the spans of the functionals with $r(\phi)<a_+$ and with $r(\phi)<a_-$ coincide. Such a pair exists by dimension. Let $W'$ annihilate this common span. If $\phi(w)=1$, the hypothesis $(\mathbb F_2w)^I\subseteq X$ gives $r(\phi)=1$. Thus the common span annihilates $w$, so $w\in W'$.

Choose a basis of this span from the lower threshold. The corresponding coordinatewise maps have total rank at most $D a_- M$ on $X$, hence $X'=X\cap(W')^I$ has codimension at most $D a_- M$ in $X$. Every nonzero functional on $W'$ has image dimension at least $(a_+-D a_-)M\ge a_+ M/2$ on $X'$, by extending it to $W$.

**Sums and intersections.** Apply (I1) to $S=(X')^\perp$ in $((W')^*)^I$. For nonzero $C$ the numerator is at most $M\dim C-a_+ M/2$ by testing just one nonzero member of $C$. Intersect the current space, initially the entire dual, successively with translates of $S$, choosing each time a translate no worse than the average by enumeration. Dimensions shrink by a factor at most $1-a_+/(2D)$. Taking annihilators, a sum $Y$ of $O_D(a_+^{-1}\log M)$ translates of $X$ thus contains $(W')^I$. Since $a_+^{-1}\le H_*^D$, the number of translates is polylogarithmic. A functional annihilating $W'$ is a combination of at most $D$ basis elements from the lower threshold. Its image on $Y$ has dimension at most $O_D(a_+^{-1}\log M)D a_- M<M/2$ for large $M$.

Choose a basis of the annihilator of $W'+K_0$. Apply (I1) with $V=\mathbb F_2$ to the spaces $\phi(Y)$ for these basis elements, minimizing the sum of the current intersection dimensions at each step. A common translate $h$ cuts this sum at least in half, since each $\phi(Y)$ has dimension below $M/2$. In $O_D(\log M)$ steps all the intersections $\bigcap_h h\phi(Y)$ vanish. We claim that

$$
P((W')^I)\ \subseteq\ Z=\bigcap_h P(hY)
                  \subseteq\ P((W'+K_0)^I).
$$

The first inclusion follows from $(W')^I\subseteq Y$ and invariance of $(W')^I$. For the second, choose a preimage in each $hY$ of the same element of $Z$. All these preimages agree modulo $\ker P\subseteq K_0^I$. Each tested projection is therefore the same for all $h$, so it lies in the zero intersection. If the basis is empty, a single identity translate suffices. Applying $B$ and using $K_0^I\subseteq\ker(BP)$ gives $BZ=BP((W')^I)$.

**State preparation.** To prepare the uniform state on a sum of two subspaces, add one label to the other, read the first in the Fourier basis and correct the resulting linear phase on the sum. The character sum on each fiber vanishes unless the phase descends, in which case a linear extension corrects it. For intersection, read the sum in the computational basis. The retained first label is uniform on an affine translate of the intersection, corrected by a solution.

Accumulate sums one at a time and intersect one fresh sum with the running intersection. All translated summands are images of the original $X$ under product matrices. A final addition into zero followed by corrected Fourier readout prepares the image under $B$. All choices are binary linear algebra on polynomial-size tables. $\square$

### I.2. Registers and their preparation

Fix $s\ge2$ and rational numbers $2/3<\alpha<1$ and $0<\nu<3\alpha$. Choose $3s+2$ distinct degree-$r$ places satisfying Theorem C.1. Restrict the families in (H5) to the smallest of their label counts, denoted by $K=\Omega(q^{3\alpha})$, and put $b=3d$. Let $n$ be the largest power of two at most $q^{2\nu}$.

**Triples of labels.** Choose $n$ triples $(x_i,y_i,z_i)\in[K]^3$ such that each pair determines $i$ and

$$
x_i=x_l,\quad y_i=y_j,\quad z_j=z_l\ \Longrightarrow\ i=j=l.
$$

Take $(x_i,y_i,z_i)=(u_i,u_i+v_i,u_i+2v_i)$ with $1\le u_i\le\lfloor K/2\rfloor$ and $v_i$ in a progression-free subset of $[0,K/4)$. Each pair of entries recovers $u_i,v_i$. The three equalities above imply $v_i+v_j=2v_l$, so $v_i=v_j=v_l$ and hence $u_i=u_j=u_l$.

Use the Behrend construction [63] in the form used by Ruzsa and Szemerédi for induced matchings [64] (see also Ref. [65, Appendix A]). For fixed $t$, let $L=\lfloor(K/4)^{1/t}/2\rfloor$ and use the $t$-digit integers in base $2L$ with digits from $[0,L-1]$. Keep the largest class of digit vectors of equal squared norm. The midpoint equation holds digitwise since there are no carries, and strict convexity forces the three vectors to agree. The number of squared norms is at most $t(L-1)^2+1$, so we obtain $\Omega_t(K^{2-2/t})$ triples. This exceeds $n$ for sufficiently large $q$ if $t$ is fixed with $3\alpha(1-1/t)>\nu$.

Assign three separate levels $l,m,o$ to each grid direction, leaving two spare. Superscripts in brackets indicate the level from which a section is pulled back. In one direction write

$$
U_{1i}=D_{x_i}^{[l]}C_{y_i}^{[m]},\quad
 U_{2i}=D_{y_i}^{[m]}C_{z_i}^{[o]},\quad
 U_{3i}=D_{z_i}^{[o]}C_{x_i}^{[l]}.
$$

Let $U^\lambda_{a,\mathbf i}$ be the product on side $a$ over grid directions in layout $\lambda$. Besides the standard layout we use one shifted layout per grid direction, obtained by replacing its middle level $m$ by the first spare in all occurrences. In either layout, the joint sum over the three levels in a direction with a weight $A^3$ gives $A^{6b+3}\mathbf1_{i=j=l'}$ for input indices $i,j,l'$ by (H5). On each level put $J=A D_1 C_1$, so that $\mathcal N J=A^{2b+1}$ on that level.

**The common cover.** Let $\pi:X\to X_0$ record all $3s+2$ levels. Its deck group is $G^{3s+2}$. In Lemma A.1 prescribe all varying residues together by strong approximation, each with a nonempty set of integral lifts. The injectivity radius follows by projecting to just one of these levels. In Lemma A.2 prescribe the identity at every varying place, adding all the local powers to the congruence ideal. The same spectral estimate applies by Lemma A.3 of Ref. [49]. The nine tree directions and the local charts are unchanged. Thus Appendix A and Sec. E.8 apply throughout the same profile rate interval, with block size $\Theta(q^{3(3s+2)})$. Theorem C.1 permits a fixed number of distinct primes since all but $o(q)$ roots work and each orbit uses at most $r$ roots.

Set the profile offsets to

$$
c_0=2sb+4s(2b+1),\qquad c=c_0+2s(b+1)+2sb,\qquad e'=\ell-c,\quad e=e'-2sb.
$$

Before fixing $X_0$, increase $h$ if needed so that $e\ge(2s)b+(s+2)(2b+1)+2s$, $(e+1)/(H+1)\ge1/12$ and $p\ge (2s+2)b+2(2b+1)+3s+1$. Every register profile is $\mathbf b_a$ plus an offset between $e$ and $\ell$, where $\mathbf b_a=(b_{ai})_{i=1}^9$. Denote degree-three cohomology by $H(X,\cdot)$ on the cover and $H(X_0,\cdot)$ on the base.

**The array of coefficients.** Fix a side $a$ and designate $s$ disjoint source pairs of levels. On pair $j$ use $L_i=D_{x_i}D_{y_i}$ with one factor per level and dual $R_i=C_{x_i}C_{y_i}$. For $v\in H(X,\mathbf b_a+e)$ set

$$
\mathcal T(v)_{\mathbf i}=\pi_!\left(v\prod_{j=1}^s L_{i_j}^{[j]}\right)
              \in W=H(X_0,\mathbf b_a+e').
$$

Here $[j]$ denotes the source pair. Regard $W$ as a binary vector space and put $\mathcal X=\operatorname{im}\mathcal T\le W^I$. We will apply Sec. I.1 with $\mathcal X$ as the input subspace.

For a prescribed coordinate $\mathbf i$, take the source represented by

$$
v^{(\mathbf i)}=A^{E}\pi^*\gamma_a
         \prod_{j=1}^s R_{i_j}^{[j]}
         \prod_{\text{nonsource levels }h}J^{[h]},
 \qquad E=e-2sb-(s+2)(2b+1)\ge 2s.
$$

In $\mathcal T(v^{(\mathbf i)})_{\mathbf t}$, allocate one power of $A$ to each of the $2s$ source levels and apply (H5). The two labels in each pair determine its index, so the resulting product of Kronecker deltas is $\mathbf1_{\mathbf t=\mathbf i}$. The $s+2$ nonsource levels contribute $A^{(s+2)(2b+1)}$. Thus the entry is represented by

$$
\mathbf1_{\mathbf t=\mathbf i}\,
 A^{E-2s+2s(2b+1)+(s+2)(2b+1)}\gamma_a
 =\mathbf1_{\mathbf t=\mathbf i}\,A^{e'}\gamma_a.
$$

The allocation of one $A$ per level makes the identities valid also at its zeros. Thus $\mathcal X$ contains $(\mathbb F_2w_a)^I$ for $w_a=[A^{e'}\gamma_a]$. The fixed-base period with weight $A^{p+3c}$ gives $w_a\ne0$.

**Preparing the images.** For $v=(v_{\mathbf i})\in W^I$ define

$$
P^\lambda_t(v)=A^{t-2sb}\sum_{\mathbf i\in I}
                   U^\lambda_{a,\mathbf i}\pi^*v_{\mathbf i},
                    \qquad t=c_0,c.
$$

For each $g=\bigotimes_j g_j$ of Sec. I.1, we prepare the uniform state on $P^\lambda_{c_0}(g\mathcal X)$ in $O(\log q)$ block steps. Start with a full uniform source, summing over the $s+2$ nonsource levels. Every sum uses (H3) on that level alone. Process the source pairs in order. Use two currently free levels to place the next output factors and multiply by the single section

$$
\sum_{i,t=1}^n (g_j)_{ti}L_i^{[j]} U_{at}^{\rm temp}.
$$

Here $U_{at}^{\rm temp}$ denotes the two output factors on the currently free levels. Sum over source pair $j$, freeing both its levels. The output factors already placed are independent of all levels still to be summed. Thus expansion over $j$ gives the tensor product of the $g_j$ acting on $\mathcal T(v)$, pulled back to $X$.

Move the $2s$ output factors to their desired positions by at most $4s$ moves, parking an obstruction first in a free level. For a move $j\to j'$ of a factor $F=D$ or $C$, multiply by $A\sum_z(F_z^\vee)^{[j]} F_z^{[j']}$, where $D^\vee=C,C^\vee=D$, and sum over $j$. By (H5) this replaces $F_i^{[j]}$ by $A^{2b+1}F_i^{[j']}$ for every $i$. Pad each unused move with $A^{2b+1}$. The $s$ multiplications by paired input and output sections raise the offset from $e$ to $e+4sb=e'+2sb$. The moves and padding raise it to $e'+c_0$ as required.

Erase intermediate linear images by corrected Fourier readout against the original source, finally reading that source with phase correction on the image.

Take $P=P^\lambda_{c_0}$ and $B$ multiplication by $A^{c-c_0}$. For a chosen coordinate $\mathbf i$, let $(U^\lambda_{a,\mathbf i})^\vee$ be the product with every factor replaced by its dual, and let $\mathcal N_{\rm occ}$ sum independently over the deck group of each occupied level. Applying (H5) with one $A$ on each occupied level gives, in either layout,

$$
\mathcal N_{\rm occ}\!\left(
    A^{2s}(U^\lambda_{a,\mathbf i})^\vee P(v)\right)
   =A^{c_0-2sb+2s(2b+1)}\pi^*v_{\mathbf i}
   =A^{c-2sb}\pi^*v_{\mathbf i}.
$$

Only the chosen coordinate survives, because two labels of a triple determine its index. This identity yields $\ker P\subseteq K_0^I$ with $K_0=\ker(A^{c-2sb}\pi^*)$. Conversely, every summand in $BP(v)=P^\lambda_c(v)$ contains $A^{c-2sb}\pi^*v_{\mathbf i}$, so $K_0^I\subseteq\ker(BP)$. By Sec. I.1 we can therefore prepare the uniform state on $P^\lambda_c(W_a^I)$ for some $W_a\le W$ containing $w_a$. For each side the same $W_a$ works in all layouts because its choice depends only on $\mathcal X$ and $w_a$.

### I.3. Gates and complexity

**Coordinatewise phase.** Take the weighted cup product on the three target blocks of offset $\ell$ and apply the trace with $\zeta$ from Sec. H.8. For three arrays in the same layout use the weight $A^{p-2(2b+1)}$ times a copy of $J$ on each of the two unused levels. The resulting phase has binary exponent

$$
\sum_{\mathbf i}T(v_{1,\mathbf i},v_{2,\mathbf i},v_{3,\mathbf i}),\qquad
 T(x,y,z)=\operatorname{Tr}\left(\zeta\sum_{Q\in X_0(9)}
                  A^{p+3c}(x\smile y\smile z)(Q)\right).
$$

The condition on triples in Sec. I.2 forces equality of the three symbols in each direction. The common weight supplies one $A$ to each of the $3s$ paired levels. In the transfer, (H5) is then used on each pair and each $J$ contributes $A^{2b+1}$. Counting the powers after allocating these factors gives the base weight with exponent

$$
3(c-2sb)+p-2(2b+1)-3s+3s(2b+1)+2(2b+1)=p+3c.
$$

Since $p+3c+3e'=p+3\ell=H-6$, the witness triple $(w_1,w_2,w_3)$ has value one by the fixed-base period and the choice of $\zeta$.

**Line coupling.** Fix a direction $j$. Use the standard layout on side one and the layout with the middle level shifted in direction $j$ on side two. Load the known label $A^c\pi^*z$ on side three, where $z\in W_3$. The four factors in direction $j$ on the first two sides now occupy distinct levels. Write $V_{it}$ for their product at symbols $i,t$, replacing each by its dual. Let $\mathbf h$ specify the other $s-1$ symbols and write $(\mathbf h;i)_j$ for the index obtained by inserting $i$ in position $j$. For arbitrary binary coefficients $M_{\mathbf h,i,t}$ use the weight

$$
A^{p-(2s+2)b-(2b+1)} J_{\rm unused}
        \sum_{\mathbf h,i,t} M_{\mathbf h,i,t} V_{it}
                          \prod_{u\ne j}U_{3,h_u}^{[u]}.
$$

The unchanged directions enforce equality of their symbols by Sec. I.2. The four distinct factors select both symbols independently. There are $3(s-1)+4=3s+1$ paired levels and one unused level. The weight again supplies one $A$ per pair, and the base exponent is

$$
3c-4sb+p-(2s+2)b-(2b+1)-(3s+1)+(3s+1)(2b+1)+(2b+1)=p+3c.
$$

The binary exponent is therefore

$$
\sum_{\mathbf h,i,t}M_{\mathbf h,i,t}
 T\big(v_{1,(\mathbf h;i)_j},v_{2,(\mathbf h;t)_j},z\big).
$$

Both weights have profile $p$. Their allocated powers of $A$ let the computation use (H5) without division at any cube. Coefficients are combined on each fixed-size stalk before circuit expansion.

**Quotient registers.** Let $R_a$ be the radical of $T$ in $W_a$. If $P^\lambda_c(v)=0$ on side $a$, the coordinatewise phase is trivial for all choices of the other two arrays. Test with arrays supported at a single position $\mathbf i$ and with arbitrary entries there. This gives $v_{\mathbf i}\in R_a$ at every position. The map

$$
\pi_a^\lambda:P^\lambda_c(W_a^I)\longrightarrow (W_a/R_a)^I,\qquad
 P^\lambda_c(v)\longmapsto ([v_{\mathbf i}])_{\mathbf i\in I},
$$

is thus a well-defined surjection. Encode each quotient array by the uniform state on its fiber.

To prepare the zero fiber on side one, start uniform on its image space, couple to a fresh uniform image on side two and fix side three to $P^\lambda_c((z)_{\mathbf i\in I})$ for a basis element $z\in W_3$. This is a known computational label, prepared by translation into a zero block. Fourier measurement on side two leaves a uniform affine subspace on side one by Sec. H.2. Translate by a solution to obtain the kernel of the pairing with $z$. Repeat with a fresh second block for each remaining basis element of $W_3$. Since the second array varies independently at each coordinate, the intersection of the kernels is precisely $\ker\pi_1^\lambda$. Permute the roles to prepare the other zero fibers.

**Reduction to one qubit per position.** Put $V_a=W_a/R_a$. At any stage of Sec. H.2 let $A_a\le V_a$ be the retained space on side $a$ and $S_a\le A_a$ its current radical. The basis state for a quotient array $[x]\in(A_a/S_a)^I$ is uniform on

$$
(\pi_a^\lambda)^{-1}(x+S_a^I).
$$

All fibers of $\pi_a^\lambda$ have equal size, so uniform superposition over a restricted set of quotient labels is uniform on its full preimage. Start with $A_a=V_a$. Each kernel test or product test uses the same contraction and fixed operands in each position. At the quotient level its character sums factor over $I$. The required translations are arrays of solutions, which can be lifted together by one linear section. This prepares the restricted uniform states, in the bounded number of recursive stages of Sec. H.2.

When a new radical state is needed, intersect the contraction kernels by applying the same tests successively for a basis of the fixed argument, exactly as for the initial zero fiber. Each test acts on the preceding uniform subspace and a fresh opposite register. These bases have bounded size. At each stage the choices of subspaces and representatives are independent of the layout and of the test outcomes.

Both trilinear phase formulas are constant on these fibers, using a third argument in the retained space for the line coupling. Addition sends the two independent sets of fiber variables bijectively to the corresponding output sets. In a computational readout all refinements of one array label have the same amplitude factor, and in a Fourier readout the character sum vanishes unless the character kills the entire translation subspace of the fiber. Thus the quotient transfers of Sec. H.2 act on arbitrary entangled arrays.

At termination each $A_a/S_a$ has dimension one. This gives prepared zero and plus registers, coordinatewise CCZ and Hadamard transfers. Within a layout, two Hadamard transfers through the third side change sides while preserving the labels, and a cycle of three implements a Hadamard on the original side.

**Line permutations.** Choose $z\in W_3$ lifting the final representative of one on side three. For a line permutation matrix $P$ set $M_{\mathbf h,i,t}=P_{(\mathbf h;t)_j,(\mathbf h;i)_j}$, giving the phase $(-1)^{(Px)^\top y}$ on standard source $x$ and shifted target $y$. Prepare the target in its uniform state. A source Fourier report descending to $x\mapsto u^\top x$ gives the target, up to an input-independent factor,

$$
(-1)^{u^\top x}\mathsf H^{\otimes M}|Px\rangle.
$$

Translating the target by $Pu$ contributes $(-1)^{(Px)^\top Pu}=(-1)^{u^\top x}$ and cancels the sign. Applying $\mathsf H^{\otimes M}$ then gives $|Px\rangle$. Each corrected outcome acts by the same isometry up to a scalar, also on entangled arrays. With source and target exchanged the same phase gives the transfer for $P^\top$, since $(Px)^\top y=x^\top P^\top y$. Use the identity matrix for the reverse transfer to the standard layout, which then carries the permuted labels $Px$.

**A disjoint logical layer.** An arbitrary permutation on $[n]^s$ takes at most $2s-1$ line stages. The requested moves form an $n$-regular bipartite multigraph between the input and output first-coordinate lines. Hall's theorem decomposes it into perfect matchings. Use the first line stage to move each entry to the coordinate of its matching number. Within each matching number the moves now permute the remaining $s-1$ coordinates, so they can be routed recursively in parallel. A final line stage moves each entry to its requested first coordinate.

To apply CZ on selected positions, fix the third CCZ operand to the binary mask of those positions. Full Hadamards on the target give masked CNOT, hence masked swaps. Swap selected entries out to zero registers by gate role, align them by permutations, operate coordinatewise and undo the routing and swaps. For a masked Hadamard, swap the chosen positions into a zero register, apply Hadamards to that entire register and swap back. The unused output is a fixed state and can be discarded. Computational readout copies selected bits to zero and reads the copy. Reset and preparation follow by correction. This takes boundedly many register operations per layer, with the same corrected-branch argument as for serial addressing.

**Resource bounds.** A block has length $\Theta(q^{3(3s+2)})$ and logical capacity $n^s=\Theta(q^{2s\nu})$ in the grid encoding. For sufficiently large fixed $s$ and $\nu<3\alpha$ sufficiently close to three, the width exponent satisfies

$$
\frac{3(3s+2)}{2s\nu}<\frac32+\varepsilon.
$$

Choose $\alpha$ close enough to one to allow such a $\nu$. As in Sec. M.3, take the largest even degree whose fixed allocation upper bound fits in $2^{-D_{\rm phys}}N$ wires, with $D_{\rm phys}$ the physical dimension. Consecutive sizes differ by a bounded factor. The allocation is $\Theta(N)$ and the capacity is $\Omega_{D_{\rm phys},\varepsilon}(N^{1/(3/2+\varepsilon)})$.

The sums and intersections of Sec. I.1 require polylogarithmically many preparations from Sec. I.2, each costing $O(\log q)$ block steps. The coefficient dimensions and the number of stages in the reduction are fixed. The construction therefore uses a bounded number of simultaneous blocks and polylogarithmically many elementary steps per logical layer, including preparation and port operations. Matching and all other classical calculations take polynomial work under instantaneous control.

Each register is encoded by uniform coset states with unused coordinates initialized to zero. The elementary simulation of Appendix E and routing of Sec. M.3 apply to each step, so the depth for $L$ layers is $O_{D_{\rm phys},\varepsilon}((L+1)\log^C N\,N/P_*)$ with the ports and fault bounds of Theorem O.1. This proves Theorem O.2. $\square$

## Appendix J. Routing on the square

We treat work slots as fixed vertices of the square in Sec. II.A. Tokens label virtual wires, and a routing step exchanges tokens along disjoint edges. A token returns to its assigned slot at a gate-layer boundary after the routing is undone. Every vertex remains exposed to faults during transport. The cost of an arbitrary permutation provides a baseline for the restricted matchings of Sec. J.4.

### J.1. The cost of arbitrary permutations

Put

$$
d_*=\min\{m,N/\max(1,s)\},\qquad
 R(N,s)=d_*\frac{\log(2N)}{\log(2+d_*)}. \tag{J1}
$$

**Theorem J.1 (general permutations).** One fixed matching permits every permutation on a fixed set of at least $N/16$ work slots in $O(R(N,s))$ steps. The schedule can be computed deterministically in polynomial time. Any choice of at most $s$ fixed extra edges, even allowing shared endpoints, requires $\Omega_\eta(R(N,s))$ steps for some permutation on any prescribed set of at least $\eta N$ work slots, for fixed $\eta>0$ and sufficiently large $N$. The lower bound permits arbitrary use and final disposition of the other tokens.

The time is $\Theta_\delta(N/(\sqrt N+s))$ when $s\le N^{1-\delta}$ for a fixed $\delta>0$. At $s=\Theta(N)$ it is $\Theta(\log N)$. This lower bound applies to SWAP routing. Section J.4 uses the smaller family of permutations required between corrections.

### J.2. Construction

Lemma M.1 gives two routing procedures. An $a$-vertex path or an $a\times a$ square admits any permutation in $O(a)$ layers of adjacent swaps. On a Cartesian product one can route a permutation one coordinate at a time in a forward pass followed by a reverse pass omitting the last coordinate. The coordinates may have different sizes. Indeed the bipartite graph between input and output lines for the first coordinate has degree equal to its size. A decomposition into perfect matchings gives an intermediate first coordinate for every token. Recurse at each fixed value of that coordinate and finish within the output lines. Each choice can be made deterministically by augmenting paths with fixed tie breaking.

For $s\le m$ the ordinary square suffices. Otherwise take the least power of two $h\ge\max\{8,N/s\}$. If $h>m$ the ordinary square again suffices, since $h=O(N/s)$. Tile a corner with squares of side $h$, taking the number of tiles to be

$$
M=2^{2\lfloor\log_2(m/h)\rfloor}.
$$

Thus $Mh^2>N/4$. Set $q=h/4$. In each tile take two disjoint banks of $q$ columns of height $h$, called $A$ and $B$. The $Mqh$ slots in the $A$ banks form the work set. We may take the tiles in row-major order with binary labels of length $a=\log_2 M$. For $a=0$ an ordinary within-tile permutation suffices.

For $a>0$ put $l=\min\{a,\log_2 q\}$ and $d=2^l$. Install the following two sets of links.

* Group labels agreeing outside the first $l$ bits. In each such group join every pair of distinct tiles by $q/d$ edges at the **tops** of columns in $A$. At each tile use disjoint columns for its $d-1$ neighbors, reserving the remaining $q/d$ columns for traffic staying there.
* Write $\sigma$ for cyclic left rotation of a label by $l$ bits. For each label $v$ link the **bottoms** of its $A$ columns to the bottoms of the corresponding $B$ columns of $\sigma v$.

These edges have distinct endpoints, even at a fixed point of $\sigma$. An edge already in the grid can simply use the grid connection. The count is at most $3Mq/2\le 3N/(8h)\le s$. All placements are independent of the permutation.

**Exchange inside one group.** An arbitrary permutation on the $d$ tiles' work slots defines an $hq$-regular bipartite multigraph between starting and ending tiles. Decompose it into $hq$ perfect matchings and assign exactly $hq/d$ matchings to each intermediate tile. In the first pass every ordered pair of tiles, including a tile paired with itself, has exactly $hq/d$ tokens to transfer. In the second pass from intermediate to ending tiles the same statement holds. In each pass a local permutation packs each set of $hq/d$ tokens into its $q/d$ columns. For each installed pair of columns a path on $2h$ vertices runs up one column, across the link and down the other. Reversing this path exchanges all the tokens of the columns. All these reversals run simultaneously. Local permutations arrange the final positions. This implements any group permutation in $O(h)$ steps.

**Changing the active coordinate.** The bottom links give disjoint paths on $2h$ vertices as well. Exchange the contents of each linked pair of columns, keeping track of the internal ordering, then move each $B$ bank into the local $A$ bank by a tile permutation exchanging the banks. Thus the work tokens follow $\sigma$ in $O(h)$ steps. Reversing this schedule implements $\sigma^{-1}$. No state in a temporary slot needs to be initialized.

Split the $a$ bits into successive coordinates of $l$ bits each, allowing a shorter last coordinate, and take the position within $A$ as one further coordinate. Use the Cartesian-product algorithm in this order. Each bit group in turn starts at the front of the current label after one rotation between consecutive bit groups. A shorter group also fits there, since its required permutations form a subset of the permutations on the full $d$ tiles. At the center of the recursion permute the local positions. Undo the rotations in reverse order between the returning coordinate stages. The labels are thereby restored. Equivalently the rotations merely change the physical interpretation of the bit positions at the intermediate stages. There are $O(1+a/l)$ tile operations and rotations, for a total of

$$
O\big(h(1+a/l)\big)=O(R(N,s)).
$$

Here $h=\Theta(N/s)$, $a\le\log_2 N$ and $\log_2 q=\Theta(\log(2+h))$. The matching decompositions, local exchanges, and relabelings take polynomial work.

For a two-wire layer permute the operands into consecutive pairs along the work columns, execute the gates and undo the routing. Each column has even length. In the ordinary square case use a nearest-neighbor snake path. Singleton operations, including measurement and reset, can use the assigned slots directly. In particular an arbitrary sequence of layers uses the same slots and links, even if the next matching becomes known only at the previous boundary. Extra slots can be in arbitrary states. For a unitary layer every subinterval in either direction propagates a one-wire operator to at most two wires, since only one sublayer contains gates other than SWAPs and single-wire operations. If SWAPs are decomposed, a subinterval may cut two such decompositions, costing at most two additional factors of two. The completed exchanges themselves only permute supports.

### J.3. Counting paths

Let $K\ge\eta N$ slots be prescribed, and suppose every permutation of their tokens can be realized in $t$ layers, padding shorter schedules with idles. Record for each oriented extra edge and each layer whether a token traversed it. For every such traversal record the preceding extra-edge arrival time and vertex of that token, or time zero and its starting vertex if this is its first traversal. Also record this information for each of the $K$ designated final positions. In each case the preceding position lies within grid distance $t$ of the current departure vertex or final position.

If several edges share that preceding vertex, no extra edge identifier is needed. At a specified time at most one used edge can have that vertex as its arrival endpoint, by disjointness. Starting from each designated final position, tracing these records back therefore identifies its initial token. This argument ignores where all other tokens end. Counting each local segment with a radius of $t$ would overestimate the number of choices for dense links. We charge each segment its actual duration.

Pad to $U=2st+K$ records, with one presence bit for each. For a present record let $g_i$ be the number of layers of ordinary movement or waiting between the recorded arrival and the next departure, or up to the final position. This gives the earlier time from the time of the record. Set $g_i=0$ for absent records. These segments are disjoint along each token's path, so $\sum_i g_i\le Nt$. Each preceding vertex then has at most $(2g_i+1)^2$ possibilities. There are at most $\binom{Nt+U}{U}$ integer vectors with this sum bound. Applying the arithmetic–geometric mean inequality to $\prod_i(2g_i+1)^2$ gives

$$
K!\le 2^U\binom{Nt+U}{U}\left(1+\frac{2Nt}{U}\right)^{2U}. \tag{J2}
$$

A vertical cut can split the designated slots into two sets of size at least $K/3$ for large $N$, since a column contains at most $m$ slots. Exchanging equal subsets across the cut requires at least $K/3$ crossings in one direction, at most $O(m+s)$ per layer. Thus $t=\Omega_\eta(d_*)$. For $d_*\ge N^\gamma$ with any fixed $\gamma>0$ this gives the order in (J1). Otherwise take $\gamma<1/2$, so $s=N/d_*$. By (J2) and $\binom{a}{b}\le(ea/b)^b$,

$$
\log(K!)\le C(2st+K)\log(2+d_*).
$$

Choose $\gamma$ so small that $CK\log(2+d_*)\le\frac12\log(K!)$ for large $N$. The term with $st$ must supply the other half, giving $t=\Omega_\eta(R(N,s))$. This proves Theorem J.1. $\square$

### J.4. Restricted interactions between groups of slots

Between successive corrections the computation uses a restricted set of matchings. The graph of possible interactions between groups is known in advance, while the individual gates can be chosen at execution time.

**Lemma J.2 (restricted matchings).** Assign the virtual slots to $B$ groups each of size at most $H\ge1$. Suppose every possible two-wire gate is within a group or joins neighbors in one given simple graph on the groups of maximum degree $d$. If

$$
B\max\{H,d\}\le N,\qquad |E|\le s, \tag{J3}
$$

where $E$ is the edge set of this graph, a fixed matching of at most $|E|\le dB/2$ extra edges suffices. Any disjoint layer of allowed pairs can be executed in $O_d(H)$ ticks, with fixed work slots at each boundary. Each unitary layer has support growth at most two for every subinterval in either direction with native SWAPs. The layout and the schedule for each supplied layer take deterministic polynomial work.

*Proof.* Split a snake path of the square into $B$ disjoint paths on $h=\max\{H,d\}$ vertices each, ignoring any remainder. Give every neighbor a distinct port on its group's path and join corresponding ports. A port can itself be a work slot. Every extra edge has its own endpoints, even when all ports are in use. Color the group edges greedily using at most $2d-1$ colors for $d\ge1$. Handle each color separately and use a separate stage for pairs within groups.

Two paths joined at designated vertices can realize any permutation of their $2h$ slots in $O(h)$ steps. The numbers of tokens to cross each way are equal. On each path take the longer arm from the port to an end, including the port. It contains at least $h/2$ vertices. Split the required exchanges into at most two batches of size at most $\lceil h/2\rceil$. Within each path permute the next batch to the initial segment of that arm starting at the port. Reverse the combined segment through the joining edge, exchanging the two batches. Finally permute separately to the prescribed positions. All path permutations use parallel adjacent swaps.

For a color, this permits arbitrary rearrangement on each disjoint pair of paths. To execute cross-group gates, place operands in adjacent pairs within the two paths. There are $2\lfloor h/2\rfloor$ such positions for pairs. If one pair remains, perform it in an additional round by placing it directly at the two ports. In each round undo the routing after the gates. Within-group gates use just the same path permutations locally. Undoing each routing restores the assigned work slots with the prescribed gate action. A one-wire layer of measurements or resets uses those positions directly.

Throughout a layer each token belongs to at most one nonrouting gate. Tracking it through the exchanges therefore gives at most two wires of support for a propagated single-wire operator, forward or backward, even across stages of different colors. Unused tokens need no special preparation. The same constant-factor adjustment for decomposed SWAPs as in Sec. J.2 applies. The greedy coloring and all path schedules can be computed in polynomial time. $\square$

## Appendix K. Protecting an adaptive computation during classical processing

After projecting a fresh block, the controller may need to compute a Pauli correction of linear weight even on a fault-free run. The periodic circuit of Appendix N can protect that block in its own code during the computation. Each check site retains one bit from the projection and subtracts it from its newly extracted syndrome in every period.

**Theorem K.1 (delayed classical control).** Let $R\ge1$. Suppose every matching in a protected elementary step and in the truncated refresh of Sec. N.2 has a public implementation in at most $CR$ ticks with the uniform subinterval support bound of Lemma M.1. Include all simultaneous work and scratch in the $\Theta(N)$ counted wires. This hypothesis holds in Secs. M.2–M.3 and for the prescribed matchings of Appendix L. The arithmetic constructions of Theorems O.1 and O.2 retain their exact instruments and deviation guarantees at

$$
b=\lfloor cN/R\rfloor,\qquad t=\lfloor\tau N\rfloor, \tag{K1}
$$

for constants $c,\tau>0$ independent of the classical latency. The number of periods in a wait may be prescribed or determined by already delivered records, with a finite maximum duration over the histories of each run specification. The constants are uniform in this maximum. A controller response within $\Delta$ ticks gives a step duration of $O(R+\Delta)$. When the routing hypothesis holds for all requested matchings, the respective depths in Theorems O.1 and O.2 are

$$
O\big((L+1)k\log N\,(R+\Delta)\big),\qquad
 O\big((L+1)\log^C N\,(R+\Delta)\big). \tag{K2}
$$

Appendix L counts the additional elementary steps needed when the interaction graph restricts the available matchings.

At the end of an acquisition each meter deposits a bit in reliable classical storage at its site. The site retains this bit until release and may use it repeatedly to control an onsite one-qubit gate in one tick. During a wait a public clock drives a periodic schedule with these local settings. The response time includes global collection, computation, distribution of correction bits, delivery of the next instruction and synchronization of its start. Fixed deadlines can be rounded up to whole periods. For variable waits the controller arranges a common future start boundary. Any time the logical program takes to decide on its next instruction can also be covered by storage periods.

### K.1. Acquisition and the pending Pauli

*Proof.* Inserting $\Delta$ idle ticks into Lemma E.1 would charge an additional $b\Delta$ faults. Instead, each elementary step of Sec. E.1 begins with an acquisition, continues through one or more refresh periods and ends with a Pauli write. The acquisition performs one encoded unitary, prepares a block up to a pending correction, or reads out a block. All spectators remain protected. A constant number of disjoint primitives can be serialized. Start the acquisition when the instruction arrives. Use ordinary storage periods while waiting at a corrected boundary, including before the first instruction.

For a unitary, execute its physical circuit without intervening measurements. For a destructive readout, store the raw bits of Sec. E.6 and release the block. The controller can decode the logical result later. For a preparation, extract the single check family of Sec. E.5. Deliver its report $y$ to the meter sites, which remain assigned to those checks throughout the wait. Each routed matching returns the meters to these sites. Retain $y$ until the correction has been written. The other family and all other blocks use reference bits equal to zero. The acquisition includes any quantum pointers used before delivery and all faults on them.

For each delivered record define the pending Pauli $F$. It acts on a fresh zero block by $Z(p_{H_X}(y))$, on a fresh plus block by $X(p_{H_Z}(y))$ and on every other block by the identity. Let $\sigma(F)$ be its binary syndrome and $y_0$ the array of stored bits padded by zeros. The sites use $y_0$ while the controller computes $F$.

Set $B=Rb$. The minimum block length satisfies $n_*\ge\lambda_*N$ for some fixed $\lambda_*>0$. Expand faults in Paulis with private operator coefficients as in Sec. E.3. For an incoming deviation of weight at most $t$, each nonzero term immediately after acquisition has the form

$$
P F V|\psi_{\rm next}\rangle,\qquad
 |\operatorname{supp}P|\le A_0 t+A_1 B,\qquad
 |\sigma(F)+y_0|\le A_2B. \tag{K3}
$$

Here $V$ encodes the new active blocks and $|\psi_{\rm next}\rangle$ includes any ideal readout bra. We suppress scalar phases and auxiliary factors. The constants $A_i$ are uniform over the primitives, provided $t+B$ is sufficiently small compared with $n_*$.

The unitary part spreads an incoming error by a constant factor. New faults during the bounded number of routed matchings and single-wire layers contribute $O(B)$ per term by Sec. M.2. For readout, the reported word is within $A_0t+A_1B$ of each contributing true word. Section E.6 therefore gives a common logical bra by the refresh rule with zero syndrome noise. For a fresh block, let $H$ denote the check matrix of the extracted family. Clifford propagation and the preparation rule give a true syndrome $s$ and witness $f$ on each term satisfying

$$
y=s+e,\qquad |e|=O(B),\qquad
 Hf=s+Hp_H(y),\qquad |f|\le R_{\rm dec}|e|.
$$

By Sec. E.5, applying $F$ would leave a small deviation from the specified state. Since $F$ is a single-sector Pauli with $F^2=I$, deferring that write gives $PFV|\psi_{\rm next}\rangle$ up to phase. On the acquired sector, with zeros elsewhere, the offset in the syndrome used for decoding is

$$
e_F:=\sigma(F)+y_0=(Hp_H(y)+y)\oplus 0=(Hf+e)\oplus 0,\qquad
 |e_F|\le (wR_{\rm dec}+1)|e|\le A_2B.
$$

Although $s,e,f$ may vary between terms, $e_F$ depends only on $y$, even for an illegal report. Without preparation, $F=I$ and $y_0=0$.

### K.2. An arbitrarily long finite wait

We use the recurrence of Han and Liu [39, Lemma 4.3] with the first report held fixed throughout the wait.

On every retained block run the reset and coherent correction period of Sec. N.3 with a fixed, sufficiently small $\gamma$ in (N2). Between extraction and reversible decoding, flip meter $j$ if $(y_0)_j=1$. For both sectors this XOR acts in the computational basis at the meter's home site, after any final basis change. Each stored bit controls only its own meter. Every period resets quantum scratch and retains the classical reference. The loop generates no further classical reports. All decoder, garbage and routing wires remain exposed to the same per-tick faults as the data.

For a term $PFV|\psi_{\rm next}\rangle$ with $v=|\operatorname{supp}P|$, the ideal meter label after subtraction is $u=\sigma(P)+\sigma(F)+y_0=\sigma(P)+e_F$. Write $C(u)$ for the Pauli prescribed by the ideal truncated decoders on all sectors and blocks. The bounded fan-out estimate in Sec. N.2 gives

$$
|\operatorname{supp}(C(u)C(\sigma(P))^\dagger)|\le L_d|e_F|\le L_d A_2B.
$$

This estimate holds for any two input strings. Within the correction radius, (N2) in the two sectors gives $C(\sigma(P))P=P_{\rm red}S$ up to phase, where $S$ is a stabilizer and $|\operatorname{supp}P_{\rm red}|\le2\gamma v$. Commuting $S$ past $F$ contributes only a sign. The ideal output on the data is therefore $C(u)C(\sigma(P))^\dagger P_{\rm red} F V|\psi_{\rm next}\rangle$ up to phase. Propagate the new faults, including those on resets and decoder wires, through the remaining ideal unitary. By the subinterval bound and (N3), they add at most $A_3 Rb=A_3B$ wires of support per term. Thus the pending Pauli remains $F$, and the deviation satisfies

$$
v'\le 2\gamma v + (L_d A_2+A_3)B. \tag{K4}
$$

Resetting scratch and retaining the same reference in every period keep the additive term independent of the elapsed time.

Fix $\gamma$ so that $2\gamma\max(1,A_0)\le1/8$, then fix the truncated circuit. The acquisition determines $A_0$ independently of this choice. Take $\tau$ small enough for (K3) and the promise of (N2) through weight $(A_0+1)t$, with twice that weight strictly below the minimum distance. Since $B\le cN$ and $t=\lfloor\tau N\rfloor$, we can take $c>0$ small enough that $A_1B\le t/8$, $(L_d A_2+A_3)B\le t/8$ and the final write, including its fault slots, adds at most $t/8$ for all sufficiently large $N$. We can decrease $c$ further for the interior bound in Sec. K.3. Starting from $v_0\le A_0t+A_1B$, run at least one period even at zero latency. Equation (K4) then yields

$$
v_1\le t/8+t/64+t/8=17t/64<t/2,\qquad
 v\le t/2\ \Longrightarrow\ v'\le t/16+t/8=3t/16<t/2.
$$

When the correction arrives, apply $F^\dagger$ in at most two layers of single-wire Paulis and clear the classical reference. Conjugation by $F$ preserves the support of the residual Pauli. The final deviation is at most $t/2+t/8\le t$. For $F=I$ use idle writes. Subsequent waits at corrected boundaries use zero reference bits.

A period takes at most $C' R$ ticks. The acquisition, mandatory period and writes cost $O(R)$ ticks. Additional whole periods covering $\Delta$ ticks cost at most $\Delta+C'R$. Applying this rounding separately at each response and using the step counts in Theorems O.1 and O.2 gives (K2).

### K.3. Records, intermediate times and costs

Han and Liu [39, Lemma 6.13] also use a fresh reference report while an output correction is pending. Their identities for assigned fault supports allow external references, and their fault-tolerance theorem treats locally stochastic supports. Here we need the instrument identity under Eq. (2), including interference between different supports.

Fix a refined record and an incoming syndrome basis vector. Each Pauli term then determines all the ideal truncated corrections, and the coherent scratch depends only on the term and the record. All commutation signs involving $F$ enter the auxiliary factor. The logical bra of a measurement is fixed by the acquired bits even before the controller computes its label. Thus summing amplitudes for this record gives (E4) for the entire step, including the final write. At each fixed incoming history, any decision to continue the wait uses only delivered information. The resulting tree has bounded depth for the specified run, so the completeness argument of Sec. E.7 applies on the full CSS input spaces. Summing over unrequested records gives the exact instrument for every logical outcome with its reference, including a terminal measurement or an adaptively used result.

**Recovery during a wait.** At an interior tick, invert the ideal unitary prefix since the last scratch reset using the clock and the stored reference. By the subinterval bound, faults in this prefix propagate backwards to at most $A_4B$ wires. Trace out scratch, undo $F$ computed from $y$ and recover the CSS blocks. The deviation before CSS recovery has support at most $\max\{t,A_0t+A_1B\}+A_4B$. Choosing $c$ so that $A_4B\le t/8$ puts this within $(A_0+1)t$ for $A_0\ge1$, so Sec. E.2 applies. A partial final write can likewise be completed mathematically. Before irreversible readout in an acquisition one can invert the unitary part on the active registers and discard fresh reset systems. Synchronize the full readout in a single tick and use (K3) and the decoded branch after delivery. This recovers the logical state at the corresponding block boundary, including live work registers.

**Classical cost.** Processing reports with $p_H$, extracting classes, correcting phases and cosets, and assembling the next controls take polynomial global work per logical layer by Secs. M.3 and E.8 and Appendix I. Repeating a preinstalled local schedule and retaining its settings are excluded from this global work count. Every physical tick still contributes to the duration.

For example, one bit per edge per tick of reliable nearest-neighbor classical communication suffices for polynomial response time with polynomial classical storage and processing. Collect the $O(N)$ bits along a fixed spanning tree, compute at a controller and distribute the instructions with a common future start time. Serial forwarding takes at most a constant times the tree diameter times the total message length. With a supplied logical instruction this gives a polynomial bound on $\Delta$ for the simulator. The refresh patterns can be installed before the run. These classical resources are separate from the $N$ quantum wires. $\square$

## Appendix L. Code operations on one fixed set of links

Let $d=\min\{\sqrt N,N/\max(1,s)\}$ as in the fixed-link theorem. For $s\le N^{1-\zeta}$ and fixed $\zeta>0$, Theorem J.1 routes every permutation of the designated work slots in $O_\zeta(d)$ ticks. For denser link sets, a single permutation can take too long for the fault budget to survive until the next refresh. We factor each required permutation into short moves that preserve the code, so that a refresh can follow every move.

We first choose a cover whose fibers can be divided into physical groups of the required size. We then bound the number of other groups with which each group must interact. Lemma J.2 realizes all these interactions on one matching of fixed links. This yields a storage period of $O(d)$ ticks, an addressed gate in $O((d+\Delta)\log^2 N)$ ticks and a disjoint layer in $O((d+\Delta)\log^{C'} N)$ ticks for a fixed $C'$. The budget is $\lfloor cN/d\rfloor$ and the port radius is $\lfloor\tau N\rfloor$, with $c,\tau>0$ independent of $\Delta$. The widths are those of Appendix N and Theorems O.1 and O.2, respectively.

### L.1. Factoring a level without losing addresses

Use $a$ independent axes, with $a=1$ for storage and serial computation and $a=3s_0+2$ for parallel computation. Here $s_0$ denotes the fixed grid dimension called $s$ in Appendix I. Each axis uses one or two varying primes, with the same degree pattern on each axis and distinct primes at every occurrence. Write $q_1,q_2$ for the field sizes on an axis, setting $q_2=1$ when the second factor is absent, and let $Q=q_1q_2$. Each actual field size is a power of two with a sufficiently large even exponent. The group on one axis is

$$
\mathcal G=\prod_{j:\,q_j>1}\mathrm{SL}_2(\mathbb F_{q_j}).
$$

The full cover has group $\mathcal G^a$, and each live block uses $\Theta(|\mathcal G|^a)=\Theta(Q^{3a})$ binary wires. In Lemma A.1 simultaneous approximation prescribes the reductions independently, and projection to one sufficiently large prime gives injectivity on the required balls. In Lemma A.2 impose trivial reduction at every varying prime and include the corresponding local powers in the ideal. The same uniform spectral bound applies for unequal degrees. The local stalks, incidence bounds and coefficient field are fixed before the primes are chosen. By Theorem C.1, the number of good orbits at every sufficiently large even degree exceeds $2a$, enough even when the degrees coincide. Storage uses only the geometry and the extra profile of Sec. N.2.

For computation, denote the original multiplier profile in (H5) by $b_0=3d_{\rm ar}$, with $d_{\rm ar}$ the cost in Theorem C.1. Pull the two lists of (H5) on each factor back to the common cover. Multiply the first lists together and likewise the second lists, indexing the products by tuples $i$ of factor indices. If the second factor is absent, multiply each list by $A^{b_0}$. The resulting lists $D_i,C_i$ have common profile $b'=2b_0$. Writing $\mathcal N_{\mathcal G}$ for the sum over the axis gives

$$
K=\Omega(Q^{3\alpha}),\qquad
  \mathcal N_{\mathcal G}(A D_i C_j)=A^{2b'+1}\delta_{ij}. \tag{L1}
$$

On a cube with $A\ne0$, division by $A$ in (H5) gives the pairing on each factor. The independent fiber sums multiply, and restoring the single factor $A$ gives (L1). At a zero of $A$ both sides vanish. The number of indices is the product of the individual counts, with uniform lower bounds even if one factor stays bounded above the fixed cutoff. Truncate all axes to the smallest count.

Perform the descent of Sec. C.5 separately at each prime before forming the products. Then each temporary compositum contains the fixed field and just one varying field, so its binary degree is $O(\log N)$ as in Sec. M.3. The product tables in (L1) use only $\mathbb E$. This keeps preprocessing polynomial and the binary stalk dimensions fixed.

For Theorem O.1 replace $3d_{\rm ar}$ by $b'$ and $6d_{\rm ar}$ by $2b'$ throughout Sec. H.8. The first two offsets are $b'$, the witness multiplier is $A D_1 C_1$, and the remaining exponent in the preimage of $w_a$ is $\ell-\Delta_a-2b'-1$. Choose $h$ so that $\ell\ge3b'+1$ and the rate margins of Sec. A.1 hold. The transfer still factors through the fixed base. The witness exponent in (H6) remains $p+2b'+3\ell-2b'=H-6$.

For Theorem O.2 use $b'$ for the profile $b$ of Sec. I.2 and $Q$ for the field-size parameter in the choices of $n$ and capacity. Impose its inequalities with this enlarged profile before choosing $M_0$. The construction uses each axis through multiplication, summation or the pairing (L1). Moving a factor between axes uses the full tuple index in the sum over $z$ of Sec. I.2. The binary subspace algorithm of Sec. I.1 acts on the logical array independently of this factorization. Thus Theorems O.1 and O.2 have capacities $\Omega(Q^{3\alpha})$ and $\Theta(Q^{2s_0\nu})$, respectively, with the original exponents. An axis sum is a composition of the one-factor sums in (H3), using $O(\log Q)$ additions before routing.

### L.2. A bounded list of physical interactions

Label the groups of slots by

$$
\mathcal B=\mathrm{SL}_2(\mathbb F_{q_1})^a.
$$

Project each vertex coordinate of Lemma A.1 onto these factors. Assign a face to the projected coordinate of its corner with all varying color bits zero. Equivalently, mark this vertex on each base face and lift the mark. The remaining group coordinates, fixed character, colors and base incidence indices distinguish slots within a group. Each base face has exactly $|\mathcal G|^a/|\mathcal B|$ lifts at a given projected coordinate, each with bounded binary multiplicity.

**Incidences and local circuits.** An edge from a vertex with projected coordinate $x\in\mathcal B$ changes it to $x\bar\alpha$ by right multiplication by the simultaneous projected reduction of a tree generator or its inverse. The fixed tree degrees bound the number of generators. Marks of incident faces are a bounded number of edges apart, so a fixed power of this right multiplication graph contains all the following interactions.

* Checks, pointers and local controls in Appendix K use slots of incident faces. The truncated circuits in Sec. N.2 use stars, their color classes and bounded compositions of the incidence maps in Sec. E.8. Assign each intermediate value and its reversible workspace to its defining face, vertex, cube or incident pair. Bounded incidence and a fixed number of sweeps give bounded dependence radius and multiplicity, including for the chain homotopies.
* All blocks use the same cover. Transversal operations and zero-cocycle multiplication couple corresponding faces. Each monomial of a cup gate uses faces of one cube. For linear combinations, including the line matrices and layout changes of Appendix I, first combine the coefficients classically in the local tables. The number of physical neighbors thus stays bounded independently of the number of logical indices summed. The same bound holds after decomposing the gates into two-wire operations.

This accounts for both the autonomous decoder and the computation. The dense linear maps for class extraction and pending corrections are classical computations charged to $\Delta$. Their physical actions are onsite measurements and single-wire writes.

**Deck permutations.** The deck action is left multiplication $x\mapsto gx$, which can move a slot beyond the right multiplication neighborhoods. To implement it, define in each actual factor

$$
t=\operatorname{diag}(\xi,\xi^{-1}),\qquad
 u(z)=\begin{pmatrix}1&z\\0&1\end{pmatrix},\qquad
 w=\begin{pmatrix}0&1\\1&0\end{pmatrix},
$$

with $\xi$ primitive. Include left multiplication by $t,t^{-1},u(1),w$ on each projected factor. The generators of unprojected factors preserve groups. The list has bounded length independently of the level.

Every deck element has a word of length $O(\log Q)$ in these generators. In a field of size $2^r$, $\xi^2$ is primitive and generates the field over $\mathbb F_2$, so $1,\xi^2,\ldots,\xi^{2(r-1)}$ form a binary basis. For $z=\sum_{i=0}^{r-1} a_i\xi^{2i}$,

$$
u(z)=\prod_{i=0}^{r-1}t^i u(1)^{a_i} t^{-i}.
$$

Cancel adjacent powers of $t$ to obtain length at most $3r$. Put $v(z)=wu(z)w$. For a determinant-one matrix with rows $(A,B),(C,D)$ and $C\ne0$ use

$$
u((A+1)/C)\ v(C)\ u((D+1)/C).
$$

The diagonal and lower-left entries follow by multiplication, and the upper-right entry is $(AD+1)/C=B$ in characteristic two. If $C=0$, first multiply on the left by $w$ and use $w^2=I$. Concatenating the words on the bounded number of factors gives the claimed length.

Each generator permutes entire face slots in pulled-back bases and preserves the code and its check families. To realize the permutation $P$, allocate a second row of slots at the corresponding marks. First exchange $x_i$ with $y_{P(i)}$ for all $i$, then exchange $x_i$ with $y_i$. With $(Px)_{P(i)}=x_i$ the two matchings implement $(x,y)\mapsto(Px,P^{-1}y)$, independently of the cycle lengths. The second row is counted and may be reset. Its ideal action factors from the data permutation, and faults on it obey the same subinterval bound.

A full refresh can now follow every generator. For a controlled addition of a deck image, apply the word to the source, add at corresponding slots, then apply the inverse word to the source. Intermediate states may leave the memory embedding but remain in the full CSS code. Appendix K protects each step on that code and refreshes all spectators. The number of protected steps per deck addition is therefore $O(\log Q)$.

Include inverse edges and delete loops to obtain a simple undirected graph of uniformly bounded degree $d_0$. The face counts and bounded local multiplicities give a constant $C_0$ such that each group needs at most $C_0q_2^{3a}$ slots. This includes the data, a bounded number of comparable work blocks, the second rows, the reversible decoder and temporary registers. Neither $d_0$ nor $C_0$ depends on the grid size or requested addresses.

### L.3. Choosing the physical size

First allocate a square to one mode. For $s\le\sqrt N$ use only the ordinary grid and take $q_2=1$. Choose the largest admissible even exponent with $(C_0+1)q_1^{3a}\le N$. Then $Q^{3a}=\Theta(N)$, all slots fit, and the ordinary square routes every matching in $O(\sqrt N)=O(d)$ ticks.

For $s>\sqrt N$ fix $C_*>2\max\{C_0+1,d_0,1\}$. Choose $q_1$ with the largest allowed even exponent satisfying $q_1^{3a}\le s/C_*$. This choice exists for all sufficiently large $N$. Choose $q_2$ with the largest allowed even exponent satisfying $q_2^{3a}\le N/s$, omitting the second factor if none exists. Use a common lower cutoff on exponents for all arithmetic inputs. Consecutive even exponents multiply $q_j^{3a}$ by $2^{6a}$, and omission occurs only for bounded $N/s$. Thus

$$
|\mathcal B|=\Theta(s),\qquad
 q_2^{3a}=\Theta(N/s),\qquad
 Q^{3a}=\Theta(N).
$$

Put $B=|\mathcal B|$ and $H_{\rm slots}=\lceil C_0 q_2^{3a}\rceil$. Since $B\le s/C_*$ and $q_2^{3a}\le N/s$, we have $B\max(H_{\rm slots},d_0)\le N$ and $d_0B/2\le s$. Lemma J.2 implements every prescribed matching on the fixed graph in $O(H_{\rm slots}+d_0)=O(d)$ ticks with the required subinterval bound. This includes every layer of the correction circuit. The algorithms of Secs. M.3 and J.4 and the generator formulas above compute the base data, words, matchings and schedules in polynomial time.

For storage, Sec. N.3 gives a period of $O(d)$ ticks on a block of linear length. The autonomous circuit uses no deck sums, and the passive option for short horizons is unchanged. For computation apply Theorem K.1 with $R=d$ and multiply the number of block steps by the $O(\log Q)=O(\log N)$ factor from Sec. L.2. This gives the stated depths with the initialization, output processing and readout costs of Theorems O.1 and O.2.

**A single layout.** Take four disjoint subsquares of side $\lfloor m/3\rfloor$ and give each at most $\lfloor s/16\rfloor$ additional pairs. Use three for the modes above and the fourth for the unrestricted permutation layout of Theorem J.1. The union is a matching. Each subsquare has $\Theta(N)$ slots and its parameter $d$ is within constant factors of the original, even when the quota rounds to zero. Charge the full fault budget to the active subsquare and count every unused wire in $N$. Decrease the common constants $c,\tau,\kappa,\rho$ as necessary. Since $N/d=\max\{\sqrt N,s\}\ge P/2$, this also yields the stated budget $\lfloor cP\rfloor$ after adjusting $c$. The layout is independent of the program, outcomes and latency. Each mode uses its own prescribed encoding and ports.

For $s\le N^{1-\zeta}$ with fixed $\zeta>0$, the fourth subsquare can implement each deck addition directly in $R=O_\zeta(d)$ ticks by Theorem J.1. Indeed $d\ge N^{\min(1/2,\zeta)}$ in this regime, so the logarithmic ratio in that theorem is bounded. Let $N'$ be the fourth subsquare's size. When choosing lengths in Secs. M.3 and I.3, require the allocation including the reversible scratch of Appendix K to fit in the $N'/16$ work slots guaranteed by Theorem J.1. The bounded ratio of consecutive lengths again gives blocks of length $\Theta(N)$. Applying (K2) saves one logarithm in the serial depth, with constants that may depend on $\zeta$. $\square$

## Appendix M. Protecting and routing the serial computation

### M.1. Protection before routing

Theorem H.3 and Proposition H.5 give an all-to-all simulation on $M=\Theta(q^3)$ wires. Every operation ends with a refresh of all retained blocks. A fresh zero or plus block can yield a report of linear weight even in a fault-free preparation. Corollary A.3 ensures that the difference between a nearby legal report and the true syndrome has a small filling. Appendix E turns this bound into separate correction rules for preparation and unknown data and proves the exact instrument identity for their polynomial-time implementations.

Before routing, Lemma E.1 allows $\lfloor\eta M\rfloor$ faults per layer and a deviation radius of $\lfloor\eta_{\rm in}M\rfloor$. These bounds apply even if all faults concentrate on a single auxiliary block controlling a gate. To retain this guarantee after routing, we bound how far a fault can spread during any part of a physical implementation of one layer.

### M.2. Routing and support

In this subsection only, $M$ denotes the number of cells along one axis. In the routing via matchings model of Alon, Chung and Graham [23], we bound support growth even when the circuit stops partway through a permutation.

**Lemma M.1 (routing with reassignable pairs and subinterval support).** In the reference model of Sec. O.1, the endpoints of up to $s$ distant pairs may be reassigned at each tick. On a fixed subarray of at least $2^{-D}N$ wires, any prescribed disjoint two-wire unitary layer can be realized in $O_D(N/P_*)$ ticks. Conjugation of a one-wire operator through any subinterval of this realization, forward or backward, gives an operator supported on at most two wires.

*Proof.* Put $h=\min\{m,\lfloor(r+1)/2\rfloor\}$ and $M=\lceil m/h\rceil$. Partition each coordinate into $M$ consecutive intervals of sizes $\lfloor m/M\rfloor$ or $\lceil m/M\rceil$, each of length at most $h$. Their Cartesian products form cells. Retain $u=W\lfloor m/M\rfloor^D$ wires per cell. Since $\lfloor m/M\rfloor\ge m/(2M)$, the subarray contains $uM^D\ge 2^{-D}N$ wires. Any two wires in a cell or in cells adjacent along an axis are at $\ell_\infty$ distance at most $2h-1\le r$.

A permutation of the retained wires defines a $u$-regular bipartite multigraph between source and destination cells. Counting edges from any subset of source cells to its neighbors gives Hall's condition. Successive removal of perfect matchings decomposes the graph into $u$ matchings. Assign each wire locally to the lane of its matching, route all lanes simultaneously as independent permutations of the cells, then rearrange each cell into its final order. A local permutation takes at most two SWAP layers. On each cycle the shift by one is the composition of the involutions $i\mapsto-i$ and $i\mapsto1-i$ on cyclic indices.

A permutation of $[M]^D$ takes at most $2D-1$ stages of independent line permutations. For $D=1$ one stage suffices. Otherwise form a bipartite multigraph between input and output lines parallel to the first axis, with one edge per token. Decompose this $M$-regular graph into $M$ perfect matchings and label each by a distinct color. Permute each input line so that every token reaches the first coordinate given by its color. Each color slice now requires a permutation of the remaining $D-1$ coordinates. Recurse simultaneously in all slices and permute each output line into its final order.

On each line alternate comparisons on odd and even edges, ordering tokens by destination. Thresholding the destinations at any value commutes with comparison, so it suffices to sort every binary instance. Number the ones and zeros separately from the left in their initial order. For an inverted pair consisting of one $i$ and zero $j$, the two symbols become adjacent once all intervening ones have crossed zero $j$ and all intervening zeros have crossed one $i$. Equal symbols retain their order. Each prerequisite crossing therefore has either larger one index or smaller zero index, with the other index fixed. If there are $p$ ones, induction on $p-i+j$ bounds the crossing time by $2(p-i+j)\le2M$, allowing two ticks for the next edge parity. This sorts every thresholded instance and hence the distinct destinations. The comparisons are computed offline on wire labels. The physical schedule consists of fixed SWAPs.

Traverse the cells along a snake path, concatenating the $u$ slots in each cell. Consecutive slots can interact. Permute the operands into consecutive disjoint pairs, perform the gates, and invert the permutation in $O_D(M)$ ticks overall. Alternatively, for $s>0$, execute batches of at most $s$ requested pairs directly on reassigned links in $O(1+N/s)$ ticks. The faster schedule costs $O_D(N/P_*)$ since $M=O(\max\{1,m/r\})$ and $\max\{A,s\}\ge(A+s)/2$. In the first schedule, SWAPs permute supports around a single disjoint gate layer. In the second, operands are disjoint across batches. Hence either schedule increases one-wire support to at most two wires on every subinterval in either direction. Idle wires outside the subarray remain in the count $N$. $\square$

The ordinary construction uses only the grid. On a square with installed pairs, Theorem J.1 treats arbitrary permutations and Sec. J.4 treats matchings from a prescribed interaction graph between groups. Appendix L uses the latter for the code operations. The same support estimate holds for fixed links whenever SWAPs route a disjoint gate layer and restore the wire positions.

**Fault propagation.** Applying Lemma M.1 to a depth-$g$ circuit of one- and two-wire unitaries gives a realization of length at most $C_gN/P_*$. On any subinterval, a conjugated one-wire operator has support at most $F_g=2^g$, independently of cell occupancy. For SWAPs synthesized by three CNOTs, a partial exchange at either end of a subinterval can cost a further factor of two. Complete exchanges still permute supports, so a factor of four overall suffices in $F_g$, with a constant change in depth.

After $q$ ticks of such a segment, move all attacks to its end, or to its beginning. For fixed refined Kraus indices, expand each attack in Paulis and conjugate each one-wire factor by the appropriate ideal suffix or inverse prefix. Each conjugate expands on at most $F_g$ wires. A product is supported on the union of the resulting sets and the private operators retain their temporal order. The resulting Pauli terms have weight at most $F_gqb$. This support estimate is independent of the amplitudes.

### M.3. Proof of Theorem O.1

Given the width exponent $\delta$ of Theorem O.1, choose a rational $\alpha$ with $\max\{2/3,1-\delta\}<\alpha<1$ for Theorem C.1. The relative distance in Lemma E.1 is a separate constant. Fix $M_0,M_1>0$ (local to this allocation estimate) such that $M_0q^3\le M\le M_1q^3$ before routing, counting all simultaneous registers and meters. Choose $q=2^r$ with the largest even exponent satisfying $M_1q^3\le2^{-D}N$. Here $r$ denotes the field degree, distinct from the interaction range in Sec. O.1. Increasing the exponent by two multiplies $q^3$ by $64$, so $M=\Theta_{D,\delta}(N)$. For all sufficiently large $N$, Appendix C supplies a good root at this degree. By (H5), $K=\Omega(q^{3\alpha})=\Omega_{D,\delta}(N^\alpha)$, enough for $k\le\kappa N^{1-\delta}$ with fixed $\kappa>0$ sufficiently small. Set every unused memory label to zero.

Separate measurements, resets and unitary layers as in Sec. E.1, using the decomposition of Sec. O.1 over the gates of Sec. II.A. Route each disjoint pair layer by Lemma M.1, restoring all wire positions. The resulting unitary segment is fixed by the preceding record and contains no measurement by the computer. Moving its faults to the output gives a single virtual instrument with Pauli weight at most $C_D bN/P_*$ per term for a fixed $C_D$ covering singleton layers as well. Concretely, if $U$ is the ideal layer and $K_h$ the actual segment Kraus operators, the virtual operators $K_hU^\dagger$ satisfy completeness because $\sum_h K_h^\dagger K_h=I$. Include unused routing slots and other inactive wires in the auxiliary memory. The route is determined by the available record and program, so the virtual attack remains causal even when the adversary knows the entire route.

Choose $c,\tau>0$ with $C_D cN\le\eta M$ and $u C_D c\le\tau\le\eta_{\rm in}M/N$, using the integer $u$ from (E2). Such constants exist because $M/N$ has a positive lower bound. For $b=\lfloor cP_*\rfloor$, the virtual budget is at most $\lfloor C_DcN\rfloor$. With port radius $\lfloor\tau N\rfloor$, both estimates in (E3) hold, so each step restores that radius through its final fault slot. Lemma E.1 and Theorem H.3 give Eq. (3) for every adaptive program. There are $O((L+1)k\log q)$ all-to-all layers at $O_D(N/P_*)$ ticks each.

**Preprocessing and control.** Find the varying prime by enumerating candidates and testing the conditions in Appendix C, using trial division for irreducibility. Enumerate torus elements and test their orders to find a generator for (H3). A compositum of the varying field and the fixed field has binary degree at most $[\mathbb E:\mathbb F_2]r=O(\log N)$, so exhaustive search for an irreducible model and compatible embeddings takes polynomial time. The determinants of Appendices B and C have order $O(1+r)$ and require polynomially many evaluations. Form sums and products of coefficients in the local tables before binary expansion. The polynomial exponents may depend on $\delta$.

Enumerate vertices in the coordinates of Lemma A.1 and neighbors by right multiplication by the fixed monic generators. Products in distinct tree directions give the cubes. Testing generator products for projective equality determines the finite tables of opposite edges by uniqueness of the square in the tree product. The chart restrictions then give the binary check matrices. Binary elimination computes logical bases and representatives, the maps on cohomology induced by deck permutations, and the images of their sums. Even the full sum has polynomially many terms.

The choices in bounded dimension in Appendix H can be enumerated, and Sec. E.8 gives polynomial decoding work. Each geometric permutation can be computed by alternating-path matching and recursion in fixed dimension. In each regular bipartite multigraph Hall's condition gives a perfect matching, and the symmetric difference with a larger matching supplies an augmenting path until a perfect matching is reached.

**Ideal ports.** To encode a uniform coset, complete a basis of its translation subspace and lifts of the independent label directions to an ambient binary basis. Prepare plus on the translation coordinates, the input on the label coordinates and zero elsewhere. Elimination implements the basis change by CNOTs and SWAPs. Apply this construction first to the final coset encoding of Sec. H.3 and then to the CSS encoding.

To decode, measure the exact CSS syndrome and apply $r_H$ in both sectors. For each radius-$t$ Pauli term, (E3) gives the refresh promise with $e=0$. The correction removes the error up to stabilizers and a scalar phase independent of the logical vector. Measuring and forgetting the syndrome thus implements the same logical map on the coherent deviation space as $J_V^\dagger$ followed by tracing out its syndrome factor. Undo both basis changes and trace out extra coordinates. These polynomial-size operations define a channel on every input. Only the external interfaces invoke them ideally.

Let $\Pi$ project onto the designated final memory embedding, including all required zero positions. For each requested outcome, (E4) and the logical compiler imply that the sum of the positive decoded joint states over refined histories has logical marginal supported on $\Pi$. The expectation of $(I-\Pi)\otimes I$ must then vanish on every contributing history separately. Positivity gives joint support on $\Pi\otimes I$. Applying the syndrome isometry proves the corresponding support assertion before external recovery and completes the proof of Theorem O.1. $\square$

## Appendix N. A positive-rate memory with an exposed decoder

### N.1. Periodic correction

Each period starts by resetting scratch wires. A fixed unitary circuit then extracts syndromes, computes corrections and writes them to the data. Every wire, including those used for decoding, is exposed to Eq. (2). Before routing, the unitary has constant depth. The layout of Sec. M.2 adds SWAPs and idle ticks, so even a long period has bounded support growth. We use this bound for faults acquired during the period and a separate contraction estimate for the incoming data errors.

### N.2. The coding input

In a binary Calderbank–Shor–Steane (CSS) code the rows of $H_Z,H_X$ specify commuting $Z$ and $X$ checks, with $H_ZH_X^\top=0$. The code is their common $+1$ eigenspace. Its computational basis consists of uniform superpositions over the cosets in $\ker H_Z/\operatorname{row}H_X$. The syndrome of $X(x)Z(z)$ is $(H_Zx,H_Xz)$. The distance is the minimum weight of a zero-syndrome Pauli acting nonscalarly on the code.

Consider blocks of length $n$ encoding at least $Rn$ logical qubits, with distance at least $\delta n$ and bounded row and column weights in both matrices. For either check matrix $H$, let $S_H$ denote the row space of the other matrix and write $|x|_{\rm red}=\min_{v\in S_H}|x+v|$. The required decoder contracts the reduced weight when given an exact syndrome. Specifically, for some $\alpha>0$ a deterministic Boolean circuit $d_H$ of constant depth with bounded fan-in and fan-out must satisfy

$$
|x+d_H(Hx)|_{\rm red}\le \tfrac18 |x|_{\rm red}
 \quad\text{if } |x|_{\rm red}\le\alpha n. \tag{N1}
$$

The circuit has size $O(n)$ and is defined on every syndrome.

**A common family for storage and computation.** For quantum Tanner codes, Theorem 4.20 of Ref. [37] gives (N1) at zero syndrome noise after sufficiently many iterations, with the iteration count independent of $n$. We prove contraction for the blocks of Appendix A so that the same circuit can protect intermediate states during classical processing.

Add one storage profile to Appendix A. Set $\beta_*=2^{-20}$ and take $h$ large enough that $d_-=\lfloor\beta_*(H+1)/2\rfloor$ satisfies $d_-/(H+1)\ge\beta_*/3$. Fix a triple $J_0$ of tree directions. Set $d_i=d_-$ on $J_0$ and $d_i=H+1-d_-$ elsewhere. Before choosing $M_0$, use the common margin $\beta_*/4$ in place of $1/12$ to select the expansion parameters in Sec. A.1 for the enlarged profile list. The computation profiles retain their original rate inequalities. For $b\in\{0,1\}$, write $\mu_{i,b}=(d_i e_i+1)/n_i$. By the convex combination in Sec. A.1, taking $M_0$ sufficiently large ensures $\mu_{i,b}\in[\beta_*/4,\beta_*]$ on $J_0$ and $\mu_{i,b}\in[1-\beta_*,1-\beta_*/4]$ elsewhere.

With $S_i=\mu_{i,0}+\mu_{i,1}$, the numerator in Theorem 4.12 of Ref. [48] satisfies

$$
1-2^6+\prod_{i\notin J_0}S_i-
   \sum_{|J|=7}\prod_{i\in J}S_i
 \ \ge\ 1-\left(6\cdot 2^6+\binom97 2^7\right)\beta_* >1/2.
$$

Indeed, the product over the six directions outside $J_0$ is at least $2^6(1-\beta_*)^6\ge2^6(1-6\beta_*)$, and every seven-element set meets $J_0$, bounding its product by $2^7\beta_*$. The denominator $\sum_{|J|=6}\prod_{i\in J}S_i$ is at most $\binom96 2^6$. This gives a positive rate. The other hypotheses of the theorem and the decoder of Sec. E.8 follow from the common margin, incidence and spectral conditions of Appendix A.

The same bounds hold for a fixed number of simultaneous levels by Sec. I.2. With one varying level the binary length is a constant times $q^3-q$ because the stalks and base are fixed. Consecutive sufficiently large even exponents therefore have bounded length ratio. For some $C_{\rm gap}$ every sufficiently large $x$ admits a block of length $n\in[x/C_{\rm gap},x]$.

**Truncating the decoder.** For every live block, every fixed $0<\gamma<1$ and either sector, a linear-size Boolean circuit $d_H$ of constant depth and bounded fan-in and fan-out satisfies

$$
|x+d_H(Hx)|_{\rm red}\le\gamma |x|_{\rm red}
       \quad (|x|_{\rm red}\le\alpha n). \tag{N2}
$$

The radius $\alpha>0$ can be chosen uniformly over the finite profile list. Replace $x$ by a reduced representative, which leaves $s=Hx$ unchanged. On this exact syndrome run the $F_H$ routine of Sec. E.8 for $j$ full sweeps, omitting report repair. In the cochain case $s+Hd_H(s)$ is the remaining cocycle. In the chain case the partial filler is $\psi_p u+h_{p-1}s$. The homotopy identity and $\partial_{p-1}s=0$ give the residual $\psi_{p-1}(\phi_{p-1}s+\delta_{\mathcal K}u)$. For sufficiently small $\alpha$, the geometric decrease per sweep, total move count and bounded transfer maps of Sec. E.8 give constants $C_1,C_2$ and $0<\lambda<1$, independent of $j,n$, such that

$$
|s+Hd_H(s)|\le C_1\lambda^j |s|,\qquad
 |d_H(s)|\le C_2 |s|.
$$

The residual lies in $\operatorname{im}H$. By Corollary A.3 it has a filling $f$ of weight at most $C_{\rm fill}C_1\lambda^j w|x|_{\rm red}$, where $w$ bounds column weights. Fix $j$ so that this coefficient is at most $\gamma$. Then $x+d_H(s)+f$ has zero syndrome and weight at most $(1+C_2w+\gamma)|x|_{\rm red}<\delta n$ after decreasing $\alpha$. Thus it belongs to $S_H$, proving (N2). Taking $\gamma=1/8$ gives (N1).

For fixed $j$, the incidence bounds in Sec. E.8 give $O(n)$ gates of constant depth with bounded fan-in and fan-out. Each input has at most a constant $L_d$ output descendants. Consequently $|d_H(y+e)+d_H(y)|\le L_d|e|$ for all reports $y$, including those outside the contraction promise. This estimate controls the pending correction in Appendix K.

### N.3. A periodic circuit without a classical controller

Reset all scratch wires simultaneously at the start of each period. Extract the commuting checks coherently into zero meters. A controlled check between Hadamards on a meter writes the eigenvalue bit and leaves each eigenvector unchanged. Complete one family before beginning the other. Within a family, couplings sharing a data wire use the same Pauli and commute. Greedy edge coloring of the incidence graph gives a constant number of matching layers. The two completed families extract commuting checks.

Compute both Boolean corrections reversibly in fresh workspace. For example, express each bounded-fan-in gate as an XOR of products of its input bits and evaluate it into a zero wire while retaining its inputs. Bounded fan-out allows a constant number of copies or a bounded coloring of the uses of each input. CNOTs copy computational basis bits coherently, retaining the syndrome records on superpositions. Use controlled Paulis to apply the corrections, keeping all garbage until the next reset. The Toffoli decomposition of Sec. O.1 uses only one- and two-wire gates from Sec. II.A. The circuit has $O(n)$ wires and constant unitary depth $g$ before routing.

Let $C_{\rm work}n$ bound the simultaneous wire count. Use the bounded gap property with $x=2^{-D}N/C_{\rm work}$ to obtain $n\ge\lambda N$, where $\lambda=2^{-D}/(C_{\rm work}C_{\rm gap})$ now denotes a lower bound on the data fraction. Lemma M.1 implements a period in $q\le CN/P_*$ ticks including reset. Let $F$ bound support growth on any unitary subinterval in either direction. The constants $C,F$ are independent of $W,m,r,s,T$, and the rate on the full array is at least $\rho=R\lambda$.

Let $V_{\rm enc}$ denote the encoding. On an incoming term $X(x)Z(z)V_{\rm enc}|\psi\rangle$ of support $v\le\alpha n$, ideal extraction has a definite syndrome. The ideal unitary outputs a corrected Pauli on $V_{\rm enc}|\psi\rangle$ and a computational scratch string independent of $|\psi\rangle$. By (N1) the corrected Pauli is equivalent on the code, up to phase, to one of support at most

$$
\tfrac18(|x|_{\rm red}+|z|_{\rm red})\le v/4.
$$

Propagate all new attacks to the end of the unitary by Sec. M.2, starting with the attack on the reset tick and including faults on the decoder and retained scratch. Each resulting term on the data has support at most

$$
v/4+Fqb. \tag{N3}
$$

The first term uses contraction only on the ideal syndrome of the incoming error. The second term allows every new fault to spread by the full factor $F$.

Choose $0<\tau<\lambda\min(\alpha,\delta)/8$, put $t=\lfloor\tau N\rfloor$ and take $c_0\le\tau/(8FC)$. For $b\le c_0P_*$, we have $Fqb\le\tau N/8\le t/4$ for sufficiently large $N$. Thus (N3) maps the radius $t$ into itself.

**Recovery at any tick.** At an interior stop, invert the ideal unitary prefix since the last reset as part of the mathematical recovery. The incoming error is then unchanged, while new faults propagated backwards have support at most $Fqb$. The combined data support is at most $2t$, including for a stop immediately after reset. At a completed period the ordinary decoder suffices.

For passive storage use only idle layers. If $b\le\tau N/(2T)$, the support through time $T$ is at most $t+Tb\le2t$ for sufficiently large $N$. Since $B_T\le P_*+N/T\le2\max\{P_*,N/T\}$, choose the active circuit for $P_*\ge N/T$ and the passive one otherwise. Both achieve $\lfloor cB_T\rfloor$ with $c=\min\{c_0,\tau/2\}/2$.

**Coherence and the recovery interface.** For each syndrome $\sigma$ attainable by a Pauli of weight at most $2t$, fix a minimum-weight representative $Q_\sigma$. Different syndromes are orthogonal, and two such errors with the same syndrome differ by a stabilizer up to phase since $4t<\delta n$. Define

$$
J(|\psi\rangle\otimes|\sigma\rangle)=Q_\sigma V_{\rm enc}|\psi\rangle.
$$

This map is an isometry onto the span of these error spaces and restricts consistently to the smaller radius. Apply $J^\dagger$ on its image and trace the syndrome, with an arbitrary channel extension off that image. All other wires and private memory are auxiliary.

For a fixed refined record $h$ of one period the calculation on the syndrome basis gives

$$
K_h J_{\rm in}=J_{\rm out}(I_{\rm log}\otimes L_h).
$$

Each Pauli term has the same logical factor. Its phase, scratch, syndrome and private coefficient enter $L_h$, and the reset bras act only on the auxiliary input. Sum amplitudes for a common record before forming a density operator. The factorization also holds for passive storage and for an interior stop after the mathematical inverse prefix. Completeness gives $\sum_h L_h^\dagger L_h=I$ on the auxiliary input. Tracing out the auxiliary factors therefore returns the original joint logical and reference marginal, even for initial correlations with the syndrome or private memory.

The identities compose over any finite number of periods. For a bounded causal stopping rule, summing over all stopping leaves gives the same completeness identity when the recovery is supplied with the stopping tick. With initially independent auxiliary data, each leaf separately gives a scalar multiple of the original logical and reference state. With initial correlations, conditioning on a private outcome can change that marginal. This proves the constructive part of Theorem O.3. $\square$

## Appendix O. Reference bounds with reassignable pairs

The reference circuit separates the cost of a logical operation from the cost of fixing its physical endpoints. We state the bounds for a box of arbitrary fixed dimension. Section III uses the two-dimensional case with horizontal and vertical nearest-neighbor edges. The ordinary routes on that square use only these edges.

### O.1. Wires, range, and physical gates

Place $W$ qubit wires at each site of $[m]^D$, so $N=Wm^D$. The positive integers $W,m,r$ may vary, with $D$ fixed. In each layer an ordinary gate has bounded arity and support of $\ell_\infty$ diameter at most $r$. At most $s$ additional two-wire gates, called shortcuts, may use arbitrary pairs chosen anew in each layer. All gates in a layer are disjoint. The timing, allocation, and faults are those of Sec. II, with integer $0\le b\le N$ and $s\ge0$.

For the converses, arbitrary quantum instruments, private classical coins, reliable memory, and instantaneous classical processing and communication are allowed. Even the disjoint gates within one layer may be selected sequentially using earlier outcomes. Sec. G.3 covers standard Borel outcome spaces. All quantum systems of the processor count toward $N$.

Define

$$
A=Wr m^{D-1},\qquad P_*=\min\{N,A+s\},\qquad
 B_T=\min\{N,A+s+N/T\},\qquad B_\infty=P_*. \tag{O1}
$$

For $r\le m$, $A$ counts the wires in $r$ parallel slices. For $r\ge m$ both budgets saturate at $N$. In the constructions, every physical operation reduces to the one- and two-wire gates of Sec. II.A [66]. In particular, for bits $x,y,z$,

$$
4xyz=x+y+z-(x\oplus y)-(x\oplus z)-(y\oplus z)+(x\oplus y\oplus z).
$$

Compute each indicated parity by CNOTs into one of its operands, apply the signed $\pi/4$ phase, and undo the CNOTs. The resulting phase is $(-1)^{xyz}$. Conjugating the target by Hadamards implements Toffoli. Each intermediate layer has its own fault slot.

### O.2. Compilation with instantaneous classical control

The input and output ports, the deviation radius, and the common recovery are as in Sec. II.C. They can depend on the grid and the prescribed width, independently of the program, duration, and adversary. All elementary circuits are public. For fixed construction parameters the preprocessing and the simulator's classical work per logical layer are polynomial in $N$.

**Theorem O.1 (serial access).** Fix $D$ and $0<\delta<1$. For some $c,\tau,\kappa>0$, every sufficiently large grid and every $1\le k\le\lfloor\kappa N^{1-\delta}\rfloor$ admit the exact simulation of Eq. (3) under Eq. (2) with

$$
b=\lfloor cP_*\rfloor,\qquad t=\lfloor\tau N\rfloor,\qquad
 \text{depth }O_{D,\delta}\!\left((L+1)k\log N\,\frac{N}{P_*}\right).
$$

One addressed gate between initialized registers takes $O_{D,\delta}((N/P_*)\log N)$ ticks. Taking $1-\delta=1/(1+\varepsilon)$ gives width $O_{D,\varepsilon}(k^{1+\varepsilon})$ for any fixed $\varepsilon>0$. Appendix M proves the theorem by routing the compiler of Appendix H.

**Theorem O.2 (parallel layers).** Fix $D$ and $\varepsilon>0$. With constants depending on these choices, the same guarantees on faults, ports, and classical processing hold on every sufficiently large grid for

$$
1\le k\le\left\lfloor\kappa N^{1/(3/2+\varepsilon)}\right\rfloor,\qquad
 \text{depth }O_{D,\varepsilon}\!\left((L+1)\log^C N\,\frac{N}{P_*}\right),
$$

where $C$ is constant. Appendix I constructs the register operations in $O_{D,\varepsilon}(\log^C N)$ all-to-all layers per disjoint logical layer. Routing them by Appendix M gives the displayed bound. In particular, $O_{D,\varepsilon}(k^{3/2+\varepsilon})$ physical qubits suffice.

### O.3. Storage in a box

**Theorem O.3 (geometric storage bound).** Exact storage of $k>0$ qubits for $T\ge1$ ticks requires

$$
b\le\min\left\{\frac{N-k}{4},\quad
       \frac{N-k}{4T}+2(1-1/T)(10A+s)\right\}. \tag{O2}
$$

The same bound applies to any window of $T$ ticks reached with positive probability on a fault-free maximally mixed input during a bounded-duration exact implementation of a unitary. Conversely there are $c,\rho,\tau>0$ depending only on $D$ such that, on every sufficiently large grid, a public circuit stores at least $\rho N$ logical qubits for $T$ ticks under Eq. (2) at $b=\lfloor c B_T\rfloor$. One periodic schedule works at $b=\lfloor cP_*\rfloor$ for every finite duration. Both constructions use fixed one- and two-wire unitaries and resets, permit recovery after any tick, and tolerate initial deviations of radius $\lfloor\tau N\rfloor$.

*Proof.* The lexicographic order has inner boundary at most $2A$. Apply Theorem G.1 to the chosen window and to its first tick to obtain Eq. (O2). For the lower bound choose the passive or periodic memory of Sec. N.3 according to the larger of $N/T$ and $P_*$. These cover $B_T$ up to a factor of two. $\square$

Let $b_{\max}(k,T)$ be the maximum integer budget on this grid, with $T=\infty$ requiring one schedule for all horizons. Uniformly for $1\le k\le\lfloor\rho N\rfloor$,

$$
1+b_{\max}(k,T)=\Theta_D(B_T).
$$

The additive unit handles rounding on a line with bounded $Wr+s$. A positive indefinite budget is guaranteed once $Wr+s$ exceeds a sufficiently large constant there. Whenever $B_T$ diverges, $b_{\max}$ itself has order $B_T$. For $W=r=1$ and $s=0$ the crossover is at $T=m$ in every fixed dimension.

The upper bound tests the survival of unknown quantum information during the physical duration of a reversible process. A computation with only classical input and output need never preserve such a state. Appendix L implements the reference operations on a square with a single matching, including correction during the waits of Appendix K.

## References

[1] P. W. Shor, [Scheme for reducing decoherence in quantum computer memory](https://doi.org/10.1103/PhysRevA.52.R2493), Phys. Rev. A **52**, R2493 (1995).

[2] E. Knill and R. Laflamme, [Theory of quantum error-correcting codes](https://doi.org/10.1103/PhysRevA.55.900), Phys. Rev. A **55**, 900 (1997).

[3] D. Gottesman, [Stabilizer codes and quantum error correction](https://thesis.caltech.edu/2900/), Ph.D. thesis, California Institute of Technology, 1997, [arXiv:quant-ph/9705052](https://arxiv.org/abs/quant-ph/9705052).

[4] S. Bravyi, D. Poulin, and B. Terhal, [Tradeoffs for reliable quantum information storage in 2D systems](https://doi.org/10.1103/PhysRevLett.104.050503), Phys. Rev. Lett. **104**, 050503 (2010).

[5] S. Dai and R. Li, [Locality vs quantum codes](https://doi.org/10.1145/3717823.3718113), in *Proceedings of the 57th Annual ACM Symposium on Theory of Computing* (ACM, New York, 2025), pp. 677–688.

[6] N. Delfosse, M. E. Beverland, and M. A. Tremblay, [Bounds on stabilizer measurement circuits and obstructions to local implementations of quantum LDPC codes](https://arxiv.org/abs/2109.14599), arXiv:2109.14599 (2021).

[7] M. A. Tremblay, N. Delfosse, and M. E. Beverland, [Constant-overhead quantum error correction with thin planar connectivity](https://doi.org/10.1103/PhysRevLett.129.050504), Phys. Rev. Lett. **129**, 050504 (2022).

[8] N. Baspin, O. Fawzi, and A. Shayeghi, [A lower bound on the overhead of quantum error correction in low dimensions](https://arxiv.org/abs/2302.04317), arXiv:2302.04317 (2023).

[9] D. Aharonov and M. Ben-Or, [Fault-tolerant quantum computation with constant error rate](https://doi.org/10.1137/S0097539799359385), SIAM J. Comput. **38**, 1207 (2008).

[10] P. Aliferis, D. Gottesman, and J. Preskill, [Quantum accuracy threshold for concatenated distance-3 codes](https://doi.org/10.26421/QIC6.2-1), Quantum Inf. Comput. **6**, 97 (2006).

[11] D. Aharonov, A. Kitaev, and J. Preskill, [Fault-tolerant quantum computation with long-range correlated noise](https://doi.org/10.1103/PhysRevLett.96.050504), Phys. Rev. Lett. **96**, 050504 (2006).

[12] M. Christandl, O. Fawzi, and A. Goswami, [Fault-tolerant quantum computation with constant overhead for general noise](https://doi.org/10.1103/k4cm-pp9p), PRX Quantum **6**, 040334 (2025).

[13] S. H. Choe and R. König, [How to fault-tolerantly realize any quantum circuit with local operations](https://doi.org/10.1103/PRXQuantum.6.010357), PRX Quantum **6**, 010357 (2025).

[14] C. Gidney and T. Bergamaschi, [A constant rate quantum computer on a line](https://arxiv.org/abs/2502.16132v1), arXiv:2502.16132v1 (2025).

[15] N. P. Breuckmann, L. Golowich, and U. Vazirani, [Fault-tolerant quantum computation with adversarial errors](https://arxiv.org/abs/2608.16857v2), arXiv:2608.16857v2 (2026).

[16] N. M. Sundaresan *et al.*, [Meter-scale quantum interconnects between large quantum processors](https://arxiv.org/abs/2610.29986), arXiv:2610.29986 (2026).

[17] Y.-Y. Shi, [Both Toffoli and controlled-NOT need little help to universal quantum computing](https://doi.org/10.26421/QIC3.1-7), Quantum Inf. Comput. **3**, 84 (2003).

[18] D. Aharonov, [A simple proof that Toffoli and Hadamard are quantum universal](https://arxiv.org/abs/quant-ph/0301040), arXiv:quant-ph/0301040 (2003).

[19] B. M. Terhal and P. Horodecki, [Schmidt number for density matrices](https://doi.org/10.1103/PhysRevA.61.040301), Phys. Rev. A **61**, 040301(R) (2000).

[20] M.-D. Choi, [Completely positive linear maps on complex matrices](https://doi.org/10.1016/0024-3795%2875%2990075-0), Linear Algebra Appl. **10**, 285 (1975).

[21] M. Grassl, F. Huber, and A. Winter, [Entropic proofs of Singleton bounds for quantum error-correcting codes](https://doi.org/10.1109/TIT.2022.3149291), IEEE Trans. Inf. Theory **68**, 3942 (2022).

[22] S. Ghosh, H. Boche, and A. Tanggara, [Fault tolerance of quantum circuits with tensor networks and symplectic geometry](https://arxiv.org/abs/2610.03429v3), arXiv:2610.03429v3 (2026).

[23] N. Alon, F. R. K. Chung, and R. L. Graham, [Routing permutations on graphs via matchings](https://doi.org/10.1137/S0895480192236628), SIAM J. Discrete Math. **7**, 513 (1994).

[24] A. M. Childs, E. Schoute, and C. M. Unsal, [Circuit transformations for quantum architectures](https://doi.org/10.4230/LIPIcs.TQC.2019.3), in *14th Conference on the Theory of Quantum Computation, Communication and Cryptography*, LIPIcs **135** (Schloss Dagstuhl, Wadern, 2019), pp. 3:1–3:24, [arXiv:1902.09102](https://arxiv.org/abs/1902.09102).

[25] R. Beals, S. Brierley, O. Gray, A. W. Harrow, S. Kutin, N. Linden, D. J. Shepherd, and M. Stather, [Efficient distributed quantum computing](https://doi.org/10.1098/rspa.2012.0686), Proc. R. Soc. A **469**, 20120686 (2013).

[26] R. Nenadov, [Routing permutations on spectral expanders via matchings](https://doi.org/10.1007/s00493-023-00033-8), Combinatorica **43**, 737 (2023).

[27] G. Zhao, F. Yan, and X. Ni, [A simple universal routing strategy for reducing the connectivity requirements of quantum LDPC codes](https://arxiv.org/abs/2509.00850), arXiv:2509.00850 (2025).

[28] C. H. Bennett, [Logical reversibility of computation](https://doi.org/10.1147/rd.176.0525), IBM J. Res. Dev. **17**, 525 (1973).

[29] O. Fawzi, A. Grospellier, and A. Leverrier, [Constant overhead quantum fault tolerance with quantum expander codes](https://doi.org/10.1145/3434163), Commun. ACM **64**, 106 (2021).

[30] S. Bravyi, A. W. Cross, J. M. Gambetta, D. Maslov, P. Rall, and T. J. Yoder, [High-threshold and low-overhead fault-tolerant quantum memory](https://doi.org/10.1038/s41586-024-07107-7), Nature (London) **627**, 778 (2024).

[31] E. Dennis, A. Kitaev, A. Landahl, and J. Preskill, [Topological quantum memory](https://doi.org/10.1063/1.1499754), J. Math. Phys. **43**, 4452 (2002).

[32] S. Balasubramanian, M. Davydova, and E. Lake, [A local automaton for the 2D toric code](https://doi.org/10.22331/q-2026-06-02-2125), Quantum **10**, 2125 (2026), [arXiv:2412.19803v3](https://arxiv.org/abs/2412.19803v3).

[33] K. Bharti, T. Haug, D. Khu, and A. Tanggara, [Single-shot error correction at optimal spacetime cost](https://arxiv.org/abs/2610.03684v1), arXiv:2610.03684v1 (2026).

[34] K. Bharti, T. Haug, and A. Tanggara, [Fault-tolerant quantum computation cannot be achieved with constant spacetime overhead](https://arxiv.org/abs/2608.26272), arXiv:2608.26272 (2026).

[35] H. Bombín, [Single-shot fault-tolerant quantum error correction](https://doi.org/10.1103/PhysRevX.5.031043), Phys. Rev. X **5**, 031043 (2015).

[36] E. T. Campbell, [A theory of single-shot error correction for adversarial noise](https://doi.org/10.1088/2058-9565/aafc8f), Quantum Sci. Technol. **4**, 025006 (2019), [arXiv:1805.09271v6](https://arxiv.org/abs/1805.09271v6).

[37] S. Gu, E. Tang, L. Caha, S. H. Choe, Z. He, and A. Kubica, [Single-shot decoding of good quantum LDPC codes](https://doi.org/10.1007/s00220-024-04951-6), Commun. Math. Phys. **405**, 85 (2024), [arXiv:2306.12470v2](https://arxiv.org/abs/2306.12470v2).

[38] Y. Zhao, Y. Yuan, Z. Han, and D. E. Liu, [Single-shot state preparation thresholds in quantum LDPC codes: Soundness, confinement, and statistical mechanics](https://arxiv.org/abs/2609.39965v3), arXiv:2609.39965v3 (2026).

[39] Z. Han and Z.-W. Liu, [Purely-logarithmic-time- and constant-space-overhead fault-tolerant quantum computation](https://arxiv.org/abs/2609.28461v2), arXiv:2609.28461v2 (2026).

[40] C. Chamberland, P. Iyer, and D. Poulin, [Fault-tolerant quantum computing in the Pauli or Clifford frame with slow error diagnostics](https://doi.org/10.22331/q-2018-01-04-43), Quantum **2**, 43 (2018), [arXiv:1704.06662](https://arxiv.org/abs/1704.06662).

[41] L. Skoric, D. E. Browne, K. M. Barnes, N. I. Gillespie, and E. T. Campbell, [Parallel window decoding enables scalable fault tolerant quantum computation](https://doi.org/10.1038/s41467-023-42482-1), Nat. Commun. **14**, 7040 (2023).

[42] A. Steane, [Multiple-particle interference and quantum error correction](https://doi.org/10.1098/rspa.1996.0136), Proc. R. Soc. London A **452**, 2551 (1996).

[43] P. Panteleev and G. Kalachev, [Asymptotically good quantum and locally testable classical LDPC codes](https://doi.org/10.1145/3519935.3520017), in *Proceedings of the 54th Annual ACM Symposium on Theory of Computing* (ACM, New York, 2022), pp. 375–388.

[44] A. Leverrier and G. Zémor, [Quantum Tanner codes](https://doi.org/10.1109/FOCS54457.2022.00117), in *2022 IEEE 63rd Annual Symposium on Foundations of Computer Science* (IEEE, 2022), pp. 872–883.

[45] A. Leverrier and G. Zémor, [Efficient decoding up to a constant fraction of the code length for asymptotically good quantum codes](https://doi.org/10.1145/3663763), ACM Trans. Algorithms **21**, 35 (2025).

[46] A. R. Calderbank and P. W. Shor, [Good quantum error-correcting codes exist](https://doi.org/10.1103/PhysRevA.54.1098), Phys. Rev. A **54**, 1098 (1996).

[47] I. Dinur, S. Evra, R. Livne, A. Lubotzky, and S. Mozes, [Good locally testable codes](https://doi.org/10.4007/annals.2026.203.2.3), Ann. Math. **203**, 511 (2026).

[48] W. Gay and F. G. Jeronimo, [Asymptotically good quantum locally testable codes](https://arxiv.org/abs/2609.20780v2), arXiv:2609.20780v2 (2026).

[49] Y. Chen, M. M.-Y. Huang, Y. Liu, and E.-C. Tang, [Cubical sheaf complexes with constant expansion with applications to asymptotically good qLTCs](https://arxiv.org/abs/2609.28028v1), arXiv:2609.28028v1 (2026).

[50] B. Eastin and E. Knill, [Restrictions on transversal encoded quantum gate sets](https://doi.org/10.1103/PhysRevLett.102.110502), Phys. Rev. Lett. **102**, 110502 (2009).

[51] S. Bravyi and R. König, [Classification of topologically protected gates for local stabilizer codes](https://doi.org/10.1103/PhysRevLett.110.170503), Phys. Rev. Lett. **110**, 170503 (2013).

[52] A. Paetznick and B. W. Reichardt, [Universal fault-tolerant quantum computation with only transversal gates and error correction](https://doi.org/10.1103/PhysRevLett.111.090505), Phys. Rev. Lett. **111**, 090505 (2013).

[53] L. Golowich, K. Chang, and G. Zhu, [Constant-overhead addressable gates via single-shot code switching](https://arxiv.org/abs/2510.06760v1), arXiv:2510.06760v1 (2025).

[54] S. J. S. Tan, Y. Hong, T.-C. Lin, M. J. Gullans, and M.-H. Hsieh, [Single-shot universality in quantum LDPC codes via code-switching](https://arxiv.org/abs/2510.08552v1), arXiv:2510.08552v1 (2025).

[55] Y. Li, Z. Li, Z. Han, and Z.-W. Liu, [Parallelizable and addressable transversal non-Clifford gates on good quantum LDPC codes](https://arxiv.org/abs/2609.26691v3), arXiv:2609.26691v3 (2026).

[56] T. Lin, B. Wu, and B. Cheng, [Asymptotically good quantum codes with addressable transversal $T$ gates](https://arxiv.org/abs/2609.35129v1), arXiv:2609.35129v1 (2026).

[57] Q. T. Nguyen and C. A. Pattison, [Quantum fault tolerance with constant-space and logarithmic-time overheads](https://doi.org/10.1145/3717823.3718318), in *Proceedings of the 57th Annual ACM Symposium on Theory of Computing* (ACM, New York, 2025), pp. 730–737, [arXiv:2411.03632v2](https://arxiv.org/abs/2411.03632v2).

[58] A. Lubotzky, B. Samuels, and U. Vishne, [Ramanujan complexes of type $\widetilde{A}_{d}$](https://doi.org/10.1007/BF02772543), Isr. J. Math. **149**, 267 (2005), [arXiv:math/0406208v2](https://arxiv.org/abs/math/0406208v2).

[59] A. I. Badulescu and P. Roche, [Global Jacquet–Langlands correspondence for division algebras in characteristic $p$](https://doi.org/10.1093/imrn/rnw094), Int. Math. Res. Not. **2017**, 2172 (2017), [arXiv:1302.5289v2](https://arxiv.org/abs/1302.5289v2).

[60] C. De Concini and C. Procesi, [A characteristic free approach to invariant theory](https://doi.org/10.1016/S0001-8708%2876%2980003-5), Adv. Math. **21**, 330 (1976).

[61] M. Hashimoto, [Another proof of theorems of De Concini and Procesi](https://doi.org/10.1215/kjm/1250281653), J. Math. Kyoto Univ. **45**, 701 (2005), [arXiv:math/0408429](https://arxiv.org/abs/math/0408429).

[62] N. G. Kinnersley, [The vertex separation number of a graph equals its path-width](https://doi.org/10.1016/0020-0190%2892%2990234-M), Inf. Process. Lett. **42**, 345 (1992).

[63] F. A. Behrend, [On sets of integers which contain no three terms in arithmetical progression](https://doi.org/10.1073/pnas.32.12.331), Proc. Natl. Acad. Sci. U.S.A. **32**, 331 (1946).

[64] I. Z. Ruzsa and E. Szemerédi, [Triple systems with no six points carrying three triangles](https://www.renyi.hu/~szemered/pub.html#:~:text=Triple%20systems%20with%20no%20six%20points), in *Combinatorics*, Vol. II, Colloq. Math. Soc. János Bolyai **18** (North-Holland, Amsterdam, 1978), pp. 939–945.

[65] J. Håstad and A. Wigderson, [Simple analysis of graph tests for linearity and PCP](https://doi.org/10.1002/rsa.10068), Random Struct. Algorithms **22**, 139 (2003), [Appendix A](https://www.csc.kth.se/~johanh/hwsimple.pdf#page=21).

[66] A. Barenco, C. H. Bennett, R. Cleve, D. P. DiVincenzo, N. Margolus, P. Shor, T. Sleator, J. A. Smolin, and H. Weinfurter, [Elementary gates for quantum computation](https://doi.org/10.1103/PhysRevA.52.3457), Phys. Rev. A **52**, 3457 (1995).
