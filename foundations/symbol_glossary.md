# Nether Silviculture — Intuitive Symbol Glossary

This glossary introduces every symbol used across [Foundations](notation_and_axioms.tex), [Paper 01](../papers/01_dispenser_correlation_kirkwood/dispenser_correlation_kirkwood.tex), and [Paper 02](../papers/02_optimal_placement_pruning/optimal_placement_pruning.tex), **sorted from concrete Minecraft blocks up to the optimisation math**—so each layer builds naturally on the previous one.

*(Note: All formulas below use standard LaTeX/KaTeX notation so they render cleanly in any Markdown viewer; the `.tex` papers define shorthand macros like `\Grid` for `\mathcal{G}` in [`shared/tex/notation_macros.tex`](../shared/tex/notation_macros.tex).)*

---

## How the Layers Fit Together (The Big Picture)

```text
Grid & Dispensers (Layer 1)
   └─► Single-Firing Hit Chances (Layer 2)
          └─► Joint Emptiness & Kirkwood Closure (Layer 3)
                 ├─► Fungi Yield & Bone-Meal Profit (Layer 4)
                 ├─► Fast Layout Search & Pruning Bounds (Layer 5)
                 └─► Real-Game 3D Realism: Per-Cycle Clearing, Jamming, PBLOCK, Root Popping (Layer 6)
```

---

## Layer 1: The Farm Board, Dispensers, and Timing

These symbols describe the physical nylium platform, where dispensers aim, and how long the farm runs.

| Symbol | Name | Plain-English Meaning | How It Connects |
| :--- | :--- | :--- | :--- |
| $\mathcal{G}$ | Platform grid | The full $L \times W$ rectangle of nylium coordinates $\{0,\dots,L-1\}\times\{0,\dots,W-1\}$ ($L$ rows, $W$ columns). | Split into $\mathcal{B}$ (blocked) and $\mathcal{A}$ (active): $\mathcal{G} = \mathcal{B} \sqcup \mathcal{A}$. |
| $\mathcal{B}$ | Static blocked cells | Cells in $\mathcal{G}$ with a permanent transparent/non-full block (like glass) directly above the nylium, so foliage can never spawn there. | Removed from $\mathcal{G}$ to form $\mathcal{A}$; bone-meal draws landing on $\mathcal{B}$ are simply lost (no reroll). |
| $\mathcal{A}$ | Active cells | The unblocked nylium cells where foliage *can* grow: $\mathcal{A} := \mathcal{G} \setminus \mathcal{B}$. | All expectations ($F_{\mathrm{stand}}$, $F_{\mathrm{gen}}$, $F_{\mathrm{real}}$) sum only over $x \in \mathcal{A}$. |
| $N_{\mathrm{cell}}$ | Active cell count | Total number of unblocked cells: $N_{\mathrm{cell}} = \lvert\mathcal{A}\rvert = LW - \lvert\mathcal{B}\rvert$. | Upper bound on total standing foliage at harvest. |
| $x$ | Cell coordinate | A single nylium block $(r, c) \in \mathcal{A}$. | Everything is tracked per cell $x$ (e.g. $p_d(x)$, $Q(x)$, $f_x$). |
| $M$ | Dispenser count | Number of bone-meal dispensers placed in the layout. | Determines $T$ (size $M$), total firings $N = MK$, and Exact state size $2^M$. |
| $d, e$ | Dispenser indices | Labels for individual dispensers ($d, e \in \{1,\dots,M\}$). | Dispenser $d$ aims at target $t_d$ and has hit kernel $p_d(x)$. |
| $t_d$ | Target block | The specific cell $t_d \in \mathcal{A}$ that dispenser $d$ aims at (and checks for air before firing). | $d$ fires if and only if $t_d$ is empty ($A_{t_d}$ holds). |
| $T$ | Target set | The set of all $M$ dispenser targets $\{t_1, \dots, t_M\} \subseteq \mathcal{A}$. | Ordered into a firing sequence $\pi$; goal of Paper 02 is to pick the best $(T, \pi)$. |
| $\pi$ | Firing order | A permutation of $T$ giving the cyclic order in which the $M$ dispensers fire each cycle. | Changes the sequence of updates $j = 1,\dots,N$ and therefore changes $F(\pi)$ and $B_{\mathrm{raw}}$. |
| $K$ | Cycle count | Number of full rounds where every dispenser gets one chance to fire ($c = 0, \dots, K-1$). | Multiplies $M$ to give total firings $N = MK$. |
| $c$ | Cycle index | Which round we are currently in, from $c = 0$ (first cycle) to $c = K-1$ (final cycle). | Clearing happens between cycles $c$ and $c+1$; growth efficiency $\gamma_c(x)$ can depend on $c$. |
| $N$ | Total firings | Total number of dispenser activations in one harvest: $N = MK$. | Firing step index $j$ runs $1, \dots, N$, ending at final state $Q_N$. |
| $C,\ C_{\mathrm{clr}}$ | Cleared cells | $C \subseteq \mathcal{A}$ is any deterministic set of cells wiped between cycles; $C_{\mathrm{clr}} \subseteq T$ is the subset of *dispenser targets* equipped with clearing pistons. | Cells in $C_{\mathrm{clr}}$ are wiped back to empty between cycles $c=0,\dots,K-2$, feeding $\Phi_{\mathrm{clr}}$ and $B_{\mathrm{comp}}$. |

---

## Layer 2: One Bone-Meal Firing (The $5\times 5$ Kernel)

When dispenser $d$ fires onto an empty target $t_d$, Java Edition runs $9$ independent random draws in a $5\times 5$ square centred on $t_d$.

| Symbol | Name | Plain-English Meaning | How It Connects |
| :--- | :--- | :--- | :--- |
| $p_d(x)$ | Single-draw hit chance | Probability that *one* of the $9$ draws from dispenser $d$ lands on cell $x$: $\frac{(3-\lvert i\rvert)(3-\lvert j\rvert)}{81}$ for offset $(i,j) = x - t_d$ with $\lvert i\rvert,\lvert j\rvert \le 2$ and $x \in \mathcal{A}$ (else $0$). | Building block for $s_d(x)$ and $m_d(S)$. |
| $s_d(x)$ | Per-firing hit chance | Probability that cell $x$ is hit at least once during a single firing of $d$: $s_d(x) = 1 - (1 - p_d(x))^9$. | Used in **Light** and **Pairs+Kirkwood** marginal updates $Q'(x) = Q(x) - s_d(x) P_d(x)$. |
| $s_0$ | Self-target hit chance | Special case of $s_d(t_d)$ when $x = t_d$: $s_0 = 1 - (8/9)^9 \approx 0.65356$. | Every firing of $d$ fills its own target $t_d$ with probability $s_0$, shrinking $Q(t_d)$ by $(1-s_0)$. |
| $s_{ji}$ | Target-to-target hit weight | Shorthand for $s_{d_j}(t_i)$: chance that firing dispenser $d_j$ hits dispenser $d_i$'s target. | Controls how strongly dispensers clog each other's targets. |
| $m_d(S)$ | Joint miss chance | Probability that *all $9$ draws* from dispenser $d$ miss every cell in subset $S$: $m_d(S) = \bigl(1 - \sum_{x\in S} p_d(x)\bigr)^9$. | Exact $2^M$ transitions multiply by $m_d(S)$; note $s_d(x) = 1 - m_d(\{x\})$. |
| $\mathcal{N}_d(\mathcal{B})$ | Dispenser window | The active cells inside $d$'s $5\times 5$ footprint: $\{x \in \mathcal{A} : p_d(x) > 0\}$. | Two dispensers $d,e$ only interact directly if $\mathcal{N}_d(\mathcal{B}) \cap \mathcal{N}_e(\mathcal{B}) \ne \varnothing$. |
| $G_{\mathrm{win}}(\mathcal{B})$ | Window overlap graph | Graph with vertices $T$ and edges between dispensers whose windows overlap ($\mathcal{N}_d(\mathcal{B}) \cap \mathcal{N}_e(\mathcal{B}) \ne \varnothing$). | Disconnected components of $G_{\mathrm{win}}(\mathcal{B})$ are completely independent—Exact $2^M$ splits across them! |

---

## Layer 3: Emptiness Probabilities & Correlations

The central difficulty of the whole problem is that dispensers only fire if $t_d$ is empty, and the $9$ draws within a firing compete for the same $9$-draw budget (creating negative correlation).

| Symbol | Name | Plain-English Meaning | How It Connects |
| :--- | :--- | :--- | :--- |
| $A_x$ | Empty-cell event | The random event that cell $x$ currently has **no foliage** on it. | $Q(S)$ is the probability that $A_x$ holds for every $x \in S$. |
| $Q(S)$ | Joint emptiness | Probability that *every* cell in subset $S \subseteq \mathcal{A}$ is simultaneously empty: $Q(S) := \mathbb{P}\bigl(\bigcap_{x\in S} A_x\bigr)$. | **Exact $2^M$** tracks $Q(\{x\} \cup T')$ for all $T' \subseteq T$. |
| $Q(x)$ | Marginal emptiness | Shorthand for $Q(\{x\})$: probability that single cell $x$ is empty. | **Light** tracks *only* $Q(x)$; standing fungi per cell is $f_x = \frac{1}{9}(1 - Q_N(x))$. |
| $P_e(x)$ | Pair emptiness | Shorthand for $Q(\{x, t_e\})$: probability that *both* cell $x$ and dispenser $e$'s target $t_e$ are empty. | **Pairs+Kirkwood** tracks $Q(x)$ and $P_e(x)$ so target-conditioning $P_d(x)$ in $Q'(x) = Q(x) - s_d(x)P_d(x)$ is exact. |
| $Q_j(S),\ P_{e,j}(x)$ | State after firing $j$ | The emptiness $Q(S)$ or pair $P_e(x)$ immediately after the $j$-th firing ($j = 0,\dots,N$). | $Q_0 \equiv 1$ at the start; $Q_{j-1}(\{t_{d(j)}\})$ gives the raw bone meal spent at firing $j$. |
| $\kappa(x, t_e, t_d)$ | 3-way Kirkwood closure | Approximation of the triple emptiness $Q(\{x, t_e, t_d\})$ built from marginals $Q$ and pairs $P$: $\frac{P_e(x) P_d(x) P_e(t_d)}{Q(x) Q(t_e) Q(t_d)}$, clamped to $[\kappa_{\mathrm{lo}}, \kappa_{\mathrm{hi}}]$. | The *only* approximation in **Pairs+Kirkwood** (used to update off-target pairs $P_e(x)$ when $d$ fires). |
| $\kappa_{\mathrm{lo}},\ \kappa_{\mathrm{hi}}$ | Fréchet 3-way bounds | Exact mathematical floor and ceiling that any true 3-way probability $Q(\{x, t_e, t_d\})$ must lie inside given $(Q, P)$. | Clamping $\kappa$ to $[\kappa_{\mathrm{lo}}, \kappa_{\mathrm{hi}}]$ keeps Pairs+Kirkwood physically valid; Paper 02 propagates intervals over these bounds. |

---

## Layer 4: Fungi Yield & Bone-Meal Economics

Once we know the emptiness probabilities across a harvest, we convert them into expected crimson fungi and net bone meal.

| Symbol | Name | Plain-English Meaning | How It Connects |
| :--- | :--- | :--- | :--- |
| $f_x$ | Cell standing fungi | Expected standing crimson fungi on cell $x$ at harvest: $\frac{1}{9}(1 - Q_N(x))$ (since $11/99 = 1/9$ of foliage is crimson fungi). | Sums over $x \in \mathcal{A}$ to give $F_{\mathrm{stand}}$. |
| $F(\pi)$ | Fungi objective | Generic expected crimson fungi output for firing order $\pi$. | Equals $F_{\mathrm{stand}}$ in Basic clearing, or $F_{\mathrm{real}}$ when growth efficiencies $\gamma$ are active. |
| $F_{\mathrm{stand}}$ | Standing fungi | Expected crimson fungi sitting on the platform at the end of $K$ cycles: $F_{\mathrm{stand}} = \frac{1}{9}\sum_{x\in\mathcal{A}} (1 - Q_N(x))$. | Equals $F_{\mathrm{gen}}$ when $C_{\mathrm{clr}} = \varnothing$; misses inter-cycle cleared fungi when $C_{\mathrm{clr}} \ne \varnothing$. |
| $G_{\mathrm{tot}}(x)$ | Total generated foliage | Total expected foliage ever spawned on cell $x$ across all $K$ cycles (including foliage later wiped by pistons). | $F_{\mathrm{gen}} = \frac{1}{9}\sum_{x\in\mathcal{A}} G_{\mathrm{tot}}(x)$; equals $1 - Q_N(x) + G_{\mathrm{clr}}^{\mathrm{inter}}(x)$. |
| $G_{\mathrm{clr}}^{\mathrm{inter}}(x)$ | Inter-cycle cleared foliage | Expected foliage spawned on cleared target $x \in C_{\mathrm{clr}}$ and wiped between cycles $c = 0, \dots, K-2$. | Sums over $C_{\mathrm{clr}}$ to give $\Phi_{\mathrm{clr}}$. |
| $\Phi_{\mathrm{clr}}$ | Total inter-cycle cleared foliage | Sum of all foliage wiped between cycles: $\Phi_{\mathrm{clr}} := \sum_{x\in C_{\mathrm{clr}}} G_{\mathrm{clr}}^{\mathrm{inter}}(x)$. | Bridges standing and total fungi: $F_{\mathrm{gen}} = F_{\mathrm{stand}} + \frac{1}{9}\Phi_{\mathrm{clr}}$. |
| $F_{\mathrm{gen}}$ | Total generated fungi | Total expected crimson fungi produced across the whole run (standing + cleared): $F_{\mathrm{gen}} = F_{\mathrm{stand}} + \frac{1}{9}\Phi_{\mathrm{clr}}$. | Upper limit on usable fungi if $100\%$ of cleared fungi could be grown before wiping ($\gamma \equiv 1$). |
| $p_g$ | Huge-fungus growth chance | Probability that one bone-meal attempt on a crimson fungus grows it into a huge fungus ($p_g = 0.4$ in Java Edition). | Mean bone meal to grow one fungus is $1/p_g = 2.5$, giving $B_{\mathrm{grow}} = 2.5 F_{\mathrm{real}}$. |
| $\gamma(x),\ \gamma_{\mathrm{fin}}(x),\ \gamma_c(x)$ | Growth efficiency | Fraction of crimson fungi on cell $x$ that actually get grown into huge fungi before being cleared ($\gamma(x)$ inter-cycle, $\gamma_{\mathrm{fin}}(x)$ final cycle, or $\gamma_c(x)$ for cycle $c$). | Bridges $F_{\mathrm{stand}}$ and $F_{\mathrm{gen}}$ into $F_{\mathrm{real}}$: $\gamma = 0, \gamma_{\mathrm{fin}} = 1 \implies F_{\mathrm{real}} = F_{\mathrm{stand}}$; $\gamma = \gamma_{\mathrm{fin}} = 1 \implies F_{\mathrm{real}} = F_{\mathrm{gen}}$. |
| $F_{\mathrm{real}}$ | Realistic grown fungi | Expected crimson fungi actually grown into huge fungi: weights each cycle's generated fungi by $\gamma_c(x)$. | Drives both huge-fungus output and growth bone meal $B_{\mathrm{grow}} = 2.5 F_{\mathrm{real}}$. |
| $B_{\mathrm{raw}}$ | Raw dispenser bone meal | Expected bone meal spent by the $M$ production dispensers over $K$ cycles: $\sum_{j=1}^{N} Q_{j-1}(\{t_{d(j)}\})$. | Subtracting composted foliage $B_{\mathrm{comp}}^{(\theta)}$ gives $B_{\mathrm{prod}}^{(\theta)}$. |
| $\theta$ | Composting policy | Switch $\theta \in \{0, 1\}$: $\theta = 0$ discards inter-cycle cleared foliage; $\theta = 1$ collects and composts it too. | Controls $C_{\mathrm{comp}}^{(\theta)}$ and therefore $B_{\mathrm{comp}}^{(\theta)}$ and $B_{\mathrm{net}}^{(\theta)}$. |
| $\eta_{\mathrm{col}}$ | Collection efficiency | Fraction of popped/cleared compostable foliage actually picked up by the collection system (e.g. $\eta_{\mathrm{col}} = 0.825$). | Scales $B_{\mathrm{comp}}^{(\theta)} = \frac{13}{133} \eta_{\mathrm{col}} C_{\mathrm{comp}}^{(\theta)}$. |
| $C_{\mathrm{comp}}^{(\theta)}$ | Compostable foliage pool | Expected non-fungus (plus un-grown) foliage items sent to composters under policy $\theta$, weighted by $\phi_{\mathrm{comp}}(x)$. | Multiplied by $\frac{13}{133}\eta_{\mathrm{col}}$ (since $1$ BM returns $133/13$ items) to give $B_{\mathrm{comp}}^{(\theta)}$. |
| $B_{\mathrm{comp}}^{(\theta)}$ | Composted BM return | Expected bone meal recovered by composting $C_{\mathrm{comp}}^{(\theta)}$ foliage items. | Subtracted from $B_{\mathrm{raw}}$ to form $B_{\mathrm{prod}}^{(\theta)}$. |
| $B_{\mathrm{prod}}^{(\theta)}$ | Net production BM | Bone meal cost of running the nylium platform after composting: $B_{\mathrm{prod}}^{(\theta)} = B_{\mathrm{raw}} - B_{\mathrm{comp}}^{(\theta)}$. | Add $B_{\mathrm{grow}}$ to get total net bone meal $B_{\mathrm{net}}^{(\theta)}$. |
| $B_{\mathrm{grow}}$ | Growth bone meal | Expected bone meal spent by growth dispensers turning $F_{\mathrm{real}}$ fungi into huge fungi: $B_{\mathrm{grow}} = 2.5 F_{\mathrm{real}}$. | Added to $B_{\mathrm{prod}}^{(\theta)}$ to get $B_{\mathrm{net}}^{(\theta)}$. |
| $B_{\mathrm{net}}^{(\theta)}$ | Total net bone meal | Total bone meal required per harvest (production + growth - compost): $B_{\mathrm{net}}^{(\theta)} = B_{\mathrm{prod}}^{(\theta)} + B_{\mathrm{grow}}$. | Farm is self-sustaining if $B_{\mathrm{net}}^{(\theta)} / F_{\mathrm{real}} \le \beta_{\mathrm{BM}}$. |
| $\bar{w}$ | Mean wart blocks | Expected nether wart blocks dropped per grown huge crimson fungus (composter return is $137/17$ wart blocks per BM). | Sets the self-sustainability ceiling $\beta_{\mathrm{BM}} = \frac{\bar{w}}{137/17} - 2.5$. |
| $\beta_{\mathrm{BM}}$ | BM sustainability ceiling | Maximum net bone meal per grown fungus ($B_{\mathrm{net}} / F_{\mathrm{real}}$) that can be paid back by composting wart blocks. | Core economic threshold for a self-sustaining crimson stem farm. |
| $\phi_{\mathrm{comp}}(x)$ | Compostable fraction | Fraction of foliage on cell $x$ that is compostable ($88/99$ for roots+warped, or adjusted for un-grown fungi). | Multiplies generated foliage on $x$ to form $C_{\mathrm{comp}}^{(\theta)}$. |

---

## Layer 5: Symmetries & Exact Branch-and-Bound Search (Paper 02)

Paper 02 finds the globally optimal $(T, \pi)$ without testing every layout, using symmetry reduction and interval-arithmetic pruning.

| Symbol | Name | Plain-English Meaning | How It Connects |
| :--- | :--- | :--- | :--- |
| $G_0,\ G_{\mathcal{B}}$ | Grid symmetry groups | $G_0$ is the rectangle symmetry group ($D_4$ for square grids, $D_2$ for rectangular); $G_{\mathcal{B}}$ keeps the blocked set $\mathcal{B}$ invariant. | Deduplicates mirror/rotated layouts into canonical representatives $\mathcal{T}_{\mathrm{can}}$. |
| $\mathcal{T}_{\mathrm{can}}$ | Canonical layouts | One representative target set $T$ per $G_{\mathcal{B}}$-symmetry orbit. | Cuts search space up to $8\times$ before Branch-and-Bound even starts. |
| $T_{\mathrm{pin}},\ T_{\mathrm{var}},\ G_{\mathcal{B},\mathrm{pin}}$ | Pinned/variable targets | $T_{\mathrm{pin}}$ are user-locked targets (uncleared, cleared, or position-only); $T_{\mathrm{var}}$ are targets free to toggle clearing; $G_{\mathcal{B},\mathrm{pin}}$ preserves both $\mathcal{B}$ and $T_{\mathrm{pin}}$. | Supports user-disabled clearing blocks and partial layouts in BnB. |
| $F_{\mathrm{inc}}$ | Incumbent best yield | Highest fungi yield found so far during Branch-and-Bound search. | Any partial branch whose upper bound $U \le F_{\mathrm{inc}}$ is pruned immediately. |
| $B_{\mathrm{safe}}$ | Safe BM budget | Optional bone-meal cap (or net-BM budget); branches guaranteed to exceed it are pruned. | Pairs with $F_{\mathrm{inc}}$ for constrained optimisation. |
| $\mathcal{R}$ | Unfixed tail | Dispensers in a partial firing order $\pi$ whose positions or order haven't been chosen yet. | Bounds over $\mathcal{R}$ give the future-clutter factor $\rho_{\mathcal{R}}(x)$. |
| $\rho_{\mathcal{R}}(x)$ | Tail clutter factor | Conservative worst-case lower bound on how much the unfixed tail $\mathcal{R}$ can shrink $Q(x)$ or $P_e(x)$. | Powers Stage-1 and $U_{\mathrm{ind}}/U_{\mathrm{dec}}$ future upper bounds. |
| $Q^L,\ Q^U,\ P_e^L,\ P_e^U$ | Box intervals | Lower ($L$) and upper ($U$) interval bounds guaranteed to enclose the true $Q(x)$ and $P_e(x)$ for *every* completion of a partial search node. | Bundled into a $\mathrm{BoxState}$; updated by $\mathrm{Step}_d$ and $\widetilde{\mathrm{Clear}}_{\cup}^{\mathrm{box}}$. |
| $\xi_d(x)$ | Conditional emptiness ratio | Ratio $P_d(x) / Q(x) = \mathbb{P}(A_{t_d} \mid A_x) \le 1$, bounded inside $[\underline{\xi}_d(x), \overline{\xi}_d(x)]$. | Tightens interval subtraction in $\mathrm{Step}_d$ and powers $U_{\mathrm{dec}}$. |
| $U_{\mathrm{ind}},\ U_{\mathrm{dec}}$ | BnB upper bounds | Optimistic upper bounds on final harvest fungi: $U_{\mathrm{ind}}$ assumes independent clutter, while $U_{\mathrm{dec}}$ uses decoupled bounds $u_d^{(c)}$. | If $U_{\mathrm{dec}} \le F_{\mathrm{inc}}$, the entire subtree is safely pruned. |
| $u_d^{(c)}$ | Target emptiness cap | Upper bound on $Q(t_d)$ during cycle $c$: $(1-s_0)^c$ if $t_d$ is never cleared, or $1$ if $t_d \in C_{\mathrm{clr}}$. | Feeds $\xi_d(x)$ inside $U_{\mathrm{dec}}$ to beat $U_{\mathrm{ind}}$ on uncleared grids. |
| $\widetilde{\mathrm{Clear}}_{\cup}^{\mathrm{box}}$ | Union-clear box operator | Interval operator that handles unknown clearing choices by taking the convex hull (union) over clear/no-clear outcomes. | Used when clearing flags aren't fixed yet so one BnB node covers all clearing subsets. |
| $\mathrm{BoxState},\ \mathrm{Step}_d$ | Interval state & step | $\mathrm{BoxState}$ stores $(Q^L, Q^U, P^L, P^U)$ (plus $a^L, a^U$ under jamming); $\mathrm{Step}_d$ advances it soundly across firing $d$. | Core engine of Paper 02's certified Branch-and-Bound pruner. |

---

## Layer 6: Real-Game 3D & Clearing Realism (Paper 01 §10–11 & Paper 02 §10)

These extensions bridge the flat 2D nylium model to full 3D huge-fungus farms.

| Symbol | Name | Plain-English Meaning | How It Connects |
| :--- | :--- | :--- | :--- |
| $a_d,\ a_d^{(c)}$ | Unjammed survival | Probability that cleared dispenser $d \in C_{\mathrm{clr}}$ (edge or interior) has *not* been permanently jammed by a stem or ring-2 wart block on $t_d$ by cycle $c$. | Scales cleared-target availability: $Q(t_d) \le a_d^{(c)}$ instead of $1$. |
| $Q_{\mathrm{pre}}^{(c)}(x)$ | Pre-clear emptiness | Cell emptiness at the end of cycle $c$ *just before* clearing pistons fire and huge-fungus growth happens. | Used by clearing, stem-jamming updates, and $\mathrm{PBLOCK}$ wart placement. |
| $G_{\mathrm{cyc}}^{(c)}(x),\ G_{\mathrm{cyc}}^U(x),\ W_{\mathrm{wait}}^U(z)$ | Cycle-local generation & waiting fungi | $G_{\mathrm{cyc}}^{(c)}(x)$ is foliage generated in cycle $c$ alone; $G_{\mathrm{cyc}}^U(x)$ and $W_{\mathrm{wait}}^U(z)$ are their `BoxState` upper bounds in Paper 02 `prop:pblock_pop_box`. | Prevents waiting-fungus double-counting or root-popping under-bounding across cycles. |
| $\psi_z(y),\ g^{(c)}(z),\ \gamma_{\mathrm{unclr}}(z)$ | Ring-2 wart kernel & growth rate | $\psi_z(y) = \frac{33}{800}$ is the chance a huge fungus at $z$ places a wart at $y_{\mathrm{plat}}+1$ (ring 2); $g^{(c)}(z)$ is cycle-$c$ growth probability on $z\in\mathcal{A}$, using $\gamma_{\mathrm{unclr}}(z)$ on uncleared cells. | Feeds $\sigma^{(c)}(y) = \prod_{z\in\mathcal{A}}(1 - g^{(c)}(z)\psi_z(y))$ and $w^U(y)$. |
| $\mathrm{PBLOCK},\ \sigma^{(c)}(y),\ a'_d$ | 3D wart-block occlusion | When a huge fungus grows at $z$, its $5\times 5$ ring-2 canopy footprint at $y_{\mathrm{plat}}+1$ can place a wart block over $y$, permanently blocking $y$. $\sigma^{(c)}(y)$ is the wart-escape probability and $a'_d = \sigma^{(c)}(t_d)\,a_{\mathrm{mid},d}$. | Links 3D canopy occlusion back into 2D dispenser firing and $Q^{(c+1)}$. |
| $p_{\mathrm{air}}(z,y),\ \alpha^{U,(c)}(y),\ \Delta Q_{\mathrm{MF}}^U,\ \Delta Q_{\mathrm{MC}}^U$ | Air-space root popping | $p_{\mathrm{air}}(z,y) \in \{0.275, 0.23375\}$ is the chance a canopy at $z$ pops roots at $y$ (rings 1, 2); $\alpha^{U,(c)}(y)$ and $\Delta Q^U(y)$ bound the resulting emptiness gain on non-fixed-cleared cells. | Certified in Paper 02 `prop:pblock_pop_box` (both mean-field and Exact $2^{\lvert\mathcal{A}\rvert}$). |
| $r_{\mathrm{pre}}(x),\ r_c(x),\ n_g(x)$ | Stage-2 core timing | $r_{\mathrm{pre}}(x)$ counts extra $4\,\mathrm{gt}$ overhead attempts during Stage-2 reset; $r_c(x) = (K-c) + r_{\mathrm{pre}}(x)$ (uncleared) or $n_g(x)$ (cleared) gives total growth attempts for cycle-$c$ fungi. | Feeds $\gamma_c(x) = 1 - (1 - p_g)^{r_c(x)}$ and $F_{\mathrm{real}}^{\mathrm{timed}}$ in Paper 01 §11.2. |
