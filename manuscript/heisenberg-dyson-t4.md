# The first interaction term in the magnetization of the three-dimensional quantum Heisenberg ferromagnet

**Simple cubic lattice, fixed spin, right derivative at zero field**

Shuo Zhang (independent researcher, ORCID 0009-0001-3612-7703) · Preprint, 22 December 2026

## Problem and result

Take $S\in\{\frac12,1,\frac32,\ldots\}$ and count each undirected nearest-neighbor edge once. Let
$$
 H_\Lambda=\sum_{\{x,y\}\subset\Lambda,\ |x-y|_1=1}
 (S^2-\mathbf S_x\cdot\mathbf S_y),\qquad
 m_S(T)=\partial_{h+}\left.
 \lim_{\Lambda\uparrow\mathbb Z^3}\frac{T}{|\Lambda|}
 \log\operatorname{Tr}\exp\{(-H_\Lambda+h\sum_x S_x^z)/T\}\right|_{h=0}.
$$
Below, $\int_p$ denotes the probability Haar integral on $[-\pi,\pi)^3$. Set $l=2S$,
$\epsilon_p=l\sum_i(1-\cos p_i)$, $b_p=(e^{\epsilon_p/T}-1)^{-1}$, $\rho=\rho_{\rm free,S}(T)=\int_p b_p$.
Define
$$
g(z)=\int_p\frac{\cos(p\cdot z)}{2\sum_{i=1}^3(1-\cos p_i)},\qquad
\alpha=6g(0)-1,\qquad \Gamma=6[g(e_1)-g(e_1+e_2)] .
$$
**Theorem.** Under the above conventions, for each fixed $S$,
$$
\boxed{\displaystyle
\lim_{T\downarrow0}\frac{S-m_S(T)-\rho}{T^4}=
\frac{3\zeta(3/2)\zeta(5/2)}{512\pi^3 S^5}
\left(1+\frac{\alpha}{3S}+\frac{4\Gamma}{3(2S-\Gamma)}\right).}
$$
Keeping the lattice integrals and solving Dyson's two-body scattering equation exactly gives the same fourth-order coefficient as the formula above. For example, for $S=1/2$ the bracket equals $1.6473926582\ldots$. Replacing only $\Gamma$ by $1/5$ gives $1.67759\ldots$, while taking both $\alpha=0.52$ and $\Gamma=1/5$ gives the value $1.68$ listed in Dyson's paper. Here we subtract the full $\rho$, which already contains all one-particle lattice corrections.

## Route of the proof

We write $\lambda=\sqrt T$ for the small parameter. We take a limiting state from positive field, so that the magnetization deficit equals the expectation $\bar n$ of the number of down spins at a single site. We regard the normalized raising operator $a_x$ as an annihilation operator and denote its equal-time momentum spectrum by $\mu$. Two commutators split $\mu$ into a Bose term, a first-order correction to the energy, and a positive remainder. The remainder is a spectral integral of the spin current, and three kinds of scales must be treated simultaneously.

* **Near the origin.** The cycle representation of the exchange process with positive-field pinning gives same-time particle-number moments of any fixed order. We sum over open arcs for the double insertion and obtain the static bound (2) through cofactors and flow rerouting. It controls the whole ball of radius $\lambda^{3.1}$, including a possible atom at the origin.
* **Thermal momenta and softer annuli.** The current is controlled by the repulsive heat kernel, mixed imaginary-time particle-number moments, and one KMS integration by parts. To order $\lambda^8$ the remainder leaves only the vacuum contraction of two creation operators. The total occupation time $G$ of the relative repulsive walk from $e_1$ to $\{\pm e_1\}$ therefore enters the coefficient. A preliminary rough estimate gives $\|\mu-b_p\,dp/l\|_{\rm TV}=O(\lambda^6)$, and then (21) is determined, without any previously known asymptotics of the magnetization.
* **High momenta.** We first compare the contact pairing of two annihilation operators to (23), and then obtain from the spectral integral (24) the high-momentum mass $2\rho^2/l^3+o(\lambda^8)$. It is of order $\lambda^6$ and must be cancelled together with the corrections to the magnetization count and to the zeroth-order commutator. The rough high-pass estimate and this precise computation are independent of each other.

§1 lists and uses the upstream pinning and geometric theorems, and the identical probabilistic inputs of §2 can all be obtained from §1. §§3–8 give the analytic argument for the present problem. §9 reduces $G$ to lattice integrals and separately checks against Dyson. The historical comparison and numerical verification in §§9.2–9.4 take no part in the proof of the limit. Apart from the external theorems listed, the general tools used include the spectral theorem, the Schatten Hölder inequality, Markov semigroups on finite graphs, and Fourier analysis. Appendix A gives a separate proof of the pinning input needed here, so that the result can be checked without relying on the upstream theorems. That route shares with the main text the energy estimate of §1.3, the finite-graph identities of §§2.2–2.3, and the deterministic geometry of §§2.4–2.4a. The main text can be read independently of the appendix.

### General conventions

All constants are allowed to depend on $l$ and on the fixed order chosen. Take $\delta>0$ sufficiently small and independent of the temperature, and set
$$
 K_0=\lambda^{1-\delta},\quad t_*=\lambda^{-2+\delta},\quad
 s_1=\lambda^{-2+3\delta/2},\quad s_0=\lambda^{-2+3\delta}.
$$
The symbols $\lesssim_*$ and $O_*$ allow only an extra factor $\lambda^{-C\delta}$ and a fixed power of the logarithm, where the coefficient $C$ in the exponent is independent of $\delta$. High-order particle-number moments whose constants may depend on $\delta$ are used only for tail truncation or interpolation. We first look at the lossless power margins of the finitely many downstream estimates, then choose $\delta$, and finally choose the orders of truncation and interpolation. The summation over critical shells in §8 uses only unstarred bounds. Below, "vacuum contraction" refers to the matrix element in the all-up state; after a contraction the remaining operators are still averaged in the actual thermal state.

## 1  Taking limits and same-time moments

### 1.1  Pinning and the thermodynamic limit

At each site of a cube introduce $l$ spin-$1/2$ slots. Let $T_{ij}$ denote the transposition, and let $i\sim j$ mean that the sites of the slots are nearest neighbors. The unprojected Hamiltonian $\sum_{\{i,j\}:i\sim j}(I-T_{ij})/2$, restricted to the symmetric subspace at each site, is exactly the given Hamiltonian. Since the exchange sum commutes with the permutations at each site, the symmetric projection is realized by averaging, at one point of the time circle, over independent uniform permutations within each site. Each undirected slot edge undergoes transpositions independently at rate $1/2$, and the expectation gives the heat semigroup.

Let $D_0$ denote up pins on all slots of the outermost layer for the whole time period. In the interior quantum system this amounts to compressing the Hamiltonian to the all-up state on the boundary, and each site edge touching the boundary becomes $S n_x$ at its interior endpoint, where $n_x=S-S_x^z$. Indeed, in each time interval the Poisson expansion keeps only the colorings for which the boundary is still all up after every transposition, which is equivalent to applying this compression on both sides of each transposition. One may also use the product limit over dense cut points. The positive field at interior sites is written as $h\sum_x n_x$, and the constant by which it differs is restored when the pressure is taken. Let each interior slot independently receive up pins with intensity $h$. For a given coloring, the probability that all pins avoid the down-colored part is exactly the field weight. This representation also holds for local insertions with specified nonnegative matrix elements. Fix an additional finite pin set $F$, put $D=D_0\cup F$, and let $\mathbb P_D$ denote the probability obtained by reweighting the reference measure of the Poisson process and seam permutations by $2^{c_D}$, where $c_D$ is the number of cycles avoiding $D$; denote the union of these cycles by $B_D$. A cycle that meets a pin is all up, and the remaining cycles are colored independently and fairly. Random added pins must be further weighted by the partition function of each $D$, so linear bounds uniform in $D$ can be mixed directly.

We use $p_\Lambda(h)=(\beta |\Lambda|)^{-1}\log\operatorname{Tr} e^{-\beta(H_\Lambda-hM_\Lambda)}$, $M_\Lambda=\sum_x S_x^z$. When the boundary is fixed, its deterministic field term may be kept. After deleting the edges attached to the boundary, the fixed and unfixed versions differ only in the boundary sites, and restoring each edge changes the logarithm of the trace by at most $\beta$ times the norm of the added operator. Hence the two pressures differ by $O_{\beta,h}(|\partial\Lambda|/|\Lambda|)$. In the same way, partitioning into blocks and deleting the edges between blocks gives the thermodynamic limit $p$. We first take the volume limit at a positive field at which $p$ is differentiable. Average the compressed Gibbs state over site translations and take a local weak limit. The resulting state satisfies $\omega_h(S_x^z)=p'(h)$, which follows by squeezing between difference quotients of convex functions. We then take a further subsequence along differentiability points $h\downarrow0$, and convexity gives
$$
\omega(n_x)=S-p'_+(0)=S-m_S(T).
$$
In the averaging, the exterior of the volume may be filled with the all-up state, and the proportion of translations for which a local observable falls near the boundary tends to zero. The limit is invariant under translations, the cubic group, and rotations about the $z$ axis.

We now give the details of passing to the limit in the KMS properties that are used. The real-time evolution is taken as $\alpha_t(C)=e^{-itH}Ce^{itH}$. When the support of the local initial value has $q$ points, each step of the $j$-th commutator expansion adds at most one support point, and the sum of norms is controlled by $\|C\|_{\rm op} C_0^j(q+j)!/q!$, uniformly for $0\le h\le 1$. The Taylor remainder on a small real-time interval is controlled by unitarity and the same bound, and a fixed order uses only a finite neighborhood. Iterating over small intervals and using isometry, we obtain local approximation on any bounded real-time interval, uniform convergence away from the boundary, and continuity in the field. Therefore all bounded real-time multi-point functions converge under the above limits, and the state is stationary. Let $e^{it\tau}$ be the implementation in the GNS representation, $\tau C\Omega=[C,H]\Omega$. Below we omit $\Omega$, and $\|C\|^2=\omega(C^\dagger C)$.

The finite-volume vector model is $C\rho_\Lambda^{1/2}$, where $\rho_\Lambda$ is the normalized Gibbs matrix and $\tau$ is right multiplication by the energy minus left multiplication by the energy. The energy spectral measure of a local $C$ and the reflected spectrum of $C^\dagger$ are interchanged by the weight $e^{\beta t}$. Real-time convergence gives weak convergence of the measures, and taking the limit on compact spectral regions and then exhausting yields the same identity. The version in which the translation spectrum is simultaneously reversed also holds; one can first polarize local translation sums and then use the density of trigonometric polynomials on the torus. This also proves the two-point strip relation needed for the zero-field KMS condition. Imaginary-time quantities and time integrals inside the strip can be passed to the limit directly by truncating the spectrum, with the two ends controlled by the total mass.

More generally, for local or quasilocal bounded $C_i$ and nonnegative $t_i$ we have
$$
\|e^{t_0\tau} C_1 e^{t_1\tau}\cdots e^{t_{m-1}\tau} C_m\Omega\|
\le\prod_i\|C_i\|_{\rm op},\qquad \sum t_i\le\beta/2.
$$
In finite volume, distribute the powers of the Gibbs matrix between adjacent operators, with exponents $t_i/\beta$ and $1/2-\sum t_i/\beta$, and apply Schatten Hölder. To pass to the limit, we can argue by induction from right to left. Each time a bounded operator is added, the convergence of real-time matrix elements containing the previous vector follows from approximation of the previous vector by real-time polynomials and from isometry. Each time a positive exponential $e^{t\tau}$ is added and some strip margin remains, truncate the positive spectral end by the uniform bound with a larger exponent in finite volume, and the negative spectral end by exponential decay. On compact intervals use continuous cutoff multipliers, whose smooth versions can be approximated by real-time Fourier integrals; the resulting vector can therefore be uniformly approximated in norm to arbitrary accuracy. Here uniformity refers to the limit and to sufficiently large volumes; translation averages can be handled by finite direct sums, treating first the centers that are far from the boundary. The endpoint $\sum t_i=\beta/2$ requires only an upper bound on the norm, which is obtained by monotone truncation of the positive spectrum or from Fatou's lemma. The quasilocal version is obtained by approximation in operator norm. In particular, $\|e^{\beta\tau/2}C\|=\|C^\dagger\|$.

### 1.2  External inputs and their range of validity

The external probabilistic theorems of the main text are taken from the OpenAI preprint [Spontaneous magnetization in the quantum Heisenberg ferromagnet, 2026-09-24, hereafter P](https://github.com/openai/math/blob/main/preprints/Spontaneous-magnetization-in-the-quantum-Heisenberg-ferromagnet-September-24-2026/paper.pdf). Page numbers below are the printed page numbers of that version. The extension to fixed order follows the energy argument of Proposition 4.2 of the preprint [The first lattice correction to Bloch's law, 2026-10-05](https://github.com/openai/math/blob/main/preprints/The-first-lattice-correction-to-Blochs-law-October-5-2026/first-lattice-correction-bloch-law.pdf) (hereafter O); see §1.3 for details. That proposition of O is stated only up to six points. Specifically, we use the following results of P, all as external theorems.

* P, Proposition 3.1 and Lemma 4.4 (pages 11 and 22). For any finite same-time slot set $T_0$ disjoint from $D$, with $m=|T_0|$, let $P'=D\cup T_0$. Then
$$
\mathbb P_D(T_0\subset B_D)\le(2r)^m,\qquad
mr=\sum_{j\in T_0}\mathbb E_{P'} q_j .
$$
Under $\mathbb P_{P'}$, expose the trajectories of $B_{P'}$ and call the remaining slots holes. Here $q_j$ is the probability that the walk along holes started from $j$ hits $T_0$ before $D$ at a strictly positive duration. Fresh randomness is resampled on each turn around the time circle, edges between holes have rate $1/2$, exchanges across obstacles force a transport, and at the seam a uniform completion is made among the remaining slots of each site. There is no growth condition on the test set here.
* P, Theorem 7.5 and Proposition 5.4 with its proof (pages 25, 28, 45). Take $p=(5/\beta)^{10/11}$ and a grid containing zero, all additional pins, and the query time, with grid spacing at most $p^{12}$. Theorem 7.5 gives the hypothesis $I_p(P')$ about **sparse** test sets, but its pin set may contain arbitrarily many additional grid pins. Hence for any anchor $x$ and radius $R$ sufficiently large, at each deterministic time the probability of being irregular with respect to $x$ is at most
$$
C R^3 p^6+C e^{-cR^\xi},\qquad \xi>0 .
$$
Regular means that the ball of fixed radius $M_*$ around each center in $B_{11R}(x)$ contains fewer than six fully blocked sites, and that for each fully blocked site at distance $b>10R$ from $x$, its blocked cluster has radius at most $(1+b)^{1/300}$ about that site. Distances are in the maximum norm, and clusters are connected by maximum-norm steps of eight. The probability that the second condition alone fails is at most the last term. All slots outside the volume are extended as holes. This estimate also applies to $D$ itself and to any $D+i$ with an added pin.
* P, Propositions 5.6 and 6.2 (pages 29–30, 35–36). In the regular case, a nonnegative function on holes supported in $B_R(x)$ satisfies $\|v\|_2^{10/3}\le C\mathcal E(v)\|v\|_1^{4/3}$, $\mathcal E(v)=\frac12\sum_{\text{hole edges}}|v_i-v_j|^2$, with each undirected edge counted once. From each hole $a$ in the ball there is a unit flow to infinity whose flow on edges at distance $b$ from $a$ is at most $C(1+b)^{-199/100}$. For $b\le R$ this can be replaced by $C(1+b)^{-2}$. This last point follows directly from the construction in that proposition: the original lattice flow already has inverse-square decay, and the rerouted edges entering this range are at most a fixed constant away from the original edges. Indeed, the enclosing boxes of the far clusters after its equation (6.5) are at distance at least $9R$ from the anchor, and the near clusters have uniformly bounded diameter, so the count replacing (6.8) is a constant. The additional path connecting a specified slot is also uniformly bounded.

### 1.3  Fixed-order extension of same-time sparsity

Fix the above exposure, and let $U$ be the forward hole kernel from the test time to the next period, killed only at the boundary and transferring by columns; that is, $U_{ij}$ is the unkilled mass from $j$ to $i$. Thus mass is propagated forward by $U$ and hitting probabilities backward by $U^*$, consistently with P, Lemma 4.5 and equation (7.2). Each propagation factor and its transpose are doubly substochastic, and on smooth time intervals $\frac d{dt}\|v\|_2^2=-2\mathcal E(v)$, where values on the boundary and in the exterior are taken to be zero. Let $f$ be one on $T_0$ and elsewhere the probability of hitting $T_0$ before being killed by the boundary. The limit over finitely many steps gives $0\le f\le1$ and $U^* f=f$ outside $T_0$, without requiring that absorption be certain. Put $\eta_0=1_{T_0}$, $g=f-\eta_0$, $Q=(U+U^*)/2$, $e_g=\langle g,(I-Q)g\rangle$. Relaxing the killing condition and expanding the quadratic form gives
$$
mr\le\mathbb E_{P'}[m-\langle f,(I-Q)f\rangle]
=\mathbb E_{P'}[\langle\eta_0,Q\eta_0\rangle+\langle(U+U^*)\eta_0,g\rangle-e_g].
$$

Starting from a single $j$ and propagating forward or backward, impose additional killing at distance greater than $R=\lceil C_0\beta\rceil$ from its site. The expected mass lost is at most $C e^{-c\beta}$. To see this, note that adding one transposition to the actual graph increases the number of pin-avoiding cycles by at most one, so the Poisson point-insertion formula shows that the factorial measure of any $d$ distinct actual marks is at most $2^d$ times the reference one. Independent new marks can be used together with them. In one traversal, leaving the ball requires at least $R$ time-ordered spatial steps, each coming from an actual or a new mark; the seam changes only the slot and not the site. Summing over directions, slots and step types, the expected number of ordered paths is at most $C^R\beta^R/R!$. Taking $C_0$ sufficiently large gives the claim.

For each starting point, the probability that the total irregular duration exceeds $\beta/100$ and the probability of irregularity at each deterministic cut point are both at most $C\beta^{-27/11}$. Outside the former bad event, localized propagation over a duration of at least $\beta/3$ satisfies $\|v\|_2\le C\beta^{-3/4}$, because $\partial_t\|v\|_2^2\le -c\|v\|_2^{10/3}$ at regular times and it does not increase at other times. A single localized term over a full period is at most $C\beta^{-3/2}$, obtained by splitting at the midpoint and evolving from both ends within the same ball. Hence the expectation of the first term is at most $C m^2\beta^{-3/2}$.

If on a regular slice a localized mass $\mu$ satisfies $\|\mu\|_1\le1,\ \|\mu\|_2\le C\beta^{-3/4}$, then
$$
|\langle\mu,Y\rangle|\le C\beta^{-1/4}\mathcal E(Y)^{1/2}
$$
for all finitely supported $Y$. Superpose the unit flows according to $\mu$. Within distance $\sqrt\beta$, use the $\ell^1$ norm $O(\sqrt\beta)$ of the kernel times $\|\mu\|_2$. From $\sqrt\beta$ to $R$, use the $\ell^2$ norm $O(\beta^{-1/4})$ of the kernel times $\|\mu\|_1$, and the farther part gives $O(R^{-0.49})$ in the same way. Discrete integration by parts then suffices. For each of the $2m$ pairings of the cross term, split at $u\in[\beta/3,2\beta/3]$ and average, with $Y(u)$ the later segment of the adjoint propagation of $g$. Localization errors and bad events are paid for using $\|Y\|_\infty\le1$. Specifically, for each source, the bad total-duration event is controlled by Markov's inequality. In addition, by Fubini, the average probability that the splitting time is irregular does not exceed $C\beta^{-27/11}$, and both terms are counted at this order. Moreover,
$$
\int_0^\beta\mathcal E(Y(u))\,du
\le(\|g\|_2^2-\|U_d^*g\|_2^2)/2\le e_g,\qquad U_d=U\ \text{or}\ U^* .
$$
Therefore the expectation of the cross term is at most $C m(\beta^{-3/4}\mathbb E_{P'}\sqrt{e_g}+\beta^{-27/11})$. Absorbing $e_g$ gives $r\le C_m\beta^{-3/2}$. For any fixed order we obtain $\mathbb P_D(T_0\subset B_D)\le C_m\lambda^{3m}$. In the above, no non-sparse test set was substituted into P, Theorem 7.5.

Let $X$ be $k$ distinct slots, let $m_x$ be the slot multiplicities at the sites, and let $(r)_i=r(r-1)\cdots(r-i+1)$. Define
$$
A_X=\prod_x(S_x^+)^{m_x}/(l)_{m_x},\qquad a_x=S_x^+/l .
$$
It is set to zero when a multiplicity exceeds $l$. If written in terms of slot sets, the product of single slots with a repeated slot is also set to zero. For the compressed operators, if two families of site multiplicities are $m_x,m_x^\prime$ and $m_x+m_x^\prime\le l$, then distinct slots can be rechosen at the same site, and on merging one must multiply by $\prod_x (l)_{m_x+m_x^\prime}/[(l)_{m_x}(l)_{m_x^\prime}]$. Products exceeding the capacity are zero. Let $n_x=S-S_x^z$. Expanding the falling factorial amounts to summing the down-color events over distinct slots, and functions of the total down number at a site commute with the symmetric projection. By the preceding bound, uniform in the pin set, and passage to the limit,
$$
\omega\!\left(\prod_x(n_x)_{m_x}\right)\le C_k\lambda^{3k}. \tag{1}
$$
The value of $A_X^\dagger A_X$ on an eigenstate with down numbers $n_x$ is
$\prod_x (n_x)_{m_x}(l-n_x+m_x)_{m_x}/(l)_{m_x}^2$, hence it is comparable in both directions with the operator on the left. The constants in all later fixed-order estimates are allowed to depend on that order.

## 2  A static infrared bound for the double insertion

Let $l=2S,\ \lambda=\beta^{-1/2},\ \epsilon_p=l\sum_{j=1}^3(1-\cos p_j)$, let $dp$ be the probability Haar measure on the three-dimensional momentum torus, and let $a_x=S_x^+/l$. Take a nonnegative real finitely supported $f$, $a(f)=\sum f_xa_x$. In a finite cube with the boundary pinned up for the whole time and with an arbitrary additional nonnegative constant field, if the support of $f$ is away from the boundary, then
$$
\chi(f):=\int_0^\beta\langle a(f,t)a(f)^\dagger\rangle\,dt
\le (1+C\lambda^3) F + C\beta\lambda^{18}\|f\|_1^2,\qquad
F=\int \frac{|\widehat f(p)|^2}{l\epsilon_p}\,dp .\tag{2}
$$
Here $a(f,t)=e^{tH_{\rm eff}}a(f)e^{-tH_{\rm eff}}$, and $H_{\rm eff}$ contains the boundary compression term and the external field. The imaginary-time integral is not divided by $\beta$. The constant depends only on the spin, and the low-temperature threshold does not depend on the volume or the external field either. We also prove below that the six-point version already stated in the preprint alone suffices to obtain the last term with $\lambda^9$, which is enough for (19).

### 2.1  External inputs used in this section

We use the finite graph of §2.1 of O. Each site has $l$ slots, and any pair of slots at neighboring sites is exchanged at rate $1/2$. At the time seam each site is permuted independently and uniformly. Fix up pins on all slots of the inner boundary for the whole time together with finitely many additional pins, and denote the union by $D$. On the base random graph $\omega$, let $n_D$ be the number of cycles avoiding $D$ and $B_D$ the union of these cycles, and set
$$
Z_D=E_b 2^{n_D},\qquad dP_D=2^{n_D}dP_b/Z_D .
$$
At a fixed time, the slots occupied by $B_D$ are called obstacles and the others are holes. Outside the lattice region all slots are holes, and a site without holes is called a blocked site. Blocked sites are connected into clusters by $\ell^\infty$ steps of length at most 8. This section uses only the following two probabilistic inputs, including the case where one arbitrary pin is added to $D$. Both can be found in §§1.2–1.3. The first is the far-cluster bound given by P, Proposition 5.4 and Theorem 7.5; the second is derived from the multi-point and regularity conclusions of P by the method of Proposition 4.2 of O. If the external probabilistic theorems are not used, the first is given by Appendix A.3–A.4, and the second is then deduced from A.1–A.2 together with §1.3. In §2.4a below we also give a separate proof of the two deterministic estimates used in §1.3, without invoking these two probabilistic conclusions, so there is no circularity.

* For any anchor $x$ and sufficiently large $R$, the probability that there exists a blocked site $z$ with $b=|z-x|_\infty>10R$ whose cluster has radius about $z$ greater than $(1+b)^{1/300}$ is at most $Ce^{-cR^\xi}$, for some $\xi>0$. This is also the separate tail bound for the second regularity condition in Proposition 4.1(1) of O.
* The probability that any fixed $m$ distinct same-time slots are simultaneously obstacles is at most $C_m\lambda^{3m}$. To obtain the power $18$ in (2), only $m=1,6,12$ are used. If one cites only $m\le6$ as stated in Proposition 4.2 of O, the corresponding version is given below.

### 2.2  Open-line weights and a common exposure measure

Time is always traversed in the positive cyclic direction. Let $i=(u,s)$, $j=(v,t)$ be distinct interior slot-time points whose times coincide neither with the seam or the pins nor with each other; we integrate later, and this excludes a null set. Let $A_{ij}$ denote the event that the two points lie on the same cycle and that the directed arc going in the positive direction from $i$ to the first arrival at $j$ avoids $D$, where the arc may wind several times around the time circle. The normalized weight with a lowering at slot $i$ and a raising at slot $j$ is
$$
W_D(i,j)=Z_D^{-1}E_b[1_{A_{ij}} 2^{n_{D+i}}]
=\frac{Z_{D+i}}{Z_D}P_{D+i}(A_{ij})\le1 .\tag{IR1}
$$
Indeed, the arc is forced to be down and the complementary arc is forced to be up. Each other pin-free cycle still has two colorings. Colouring the marked cycle entirely up gives the count with the added pin $D+i$. In particular, the union of obstacles at the insertion, defined by "avoiding $D$ and not being the marked cycle", is exactly $B_{D+i}$. Formula (IR1) also holds with any additional obstacle event.

Let $h(u)=f_x/l$, where $x$ is the site of slot $u$. We first prove that for fixed $D$
$$
X_D=\frac1\beta\int_0^\beta\!\int_0^\beta
\sum_{u,v}h(u)h(v)W_D((u,s),(v,t))\,ds\,dt
\le(1+C\lambda^3)F+C\beta\lambda^{18}\|f\|_1^2 .\tag{IR2}
$$
At this point the fixed pin set is not required to be invariant under time translation.

Define a finite, unnormalized exposure measure $dM_D(a)$. Just after the seam, choose an arbitrary subset $A$ of slots, observe under the base law the trajectories of its labels over one turn and the seam map, and obtain the marginal law $d\mu_A$. Keep only trajectory families $a$ that return to the set $A$ and avoid the pins throughout, multiply the weight by $2^{c(a)}$, where $c(a)$ is the number of exposed cycles, and sum over all $A$. In this step the remaining cycles are not required to touch pins. For fixed $a$, let $Q_a$ be the conditional base law of the remaining trajectories. In each open interval without exposed jumps, exchanges between holes are still independent Poisson processes at the original rate. When an obstacle is exchanged with a hole, that hole is forced to be transported in the opposite direction, and at the seam an independent uniform bijection is made among the remaining slots at each site. This decomposition can be read off directly from the density of the ordered jump times in the base graph. Given the initial values of the exposed labels and all their jump times and edges, the additional jumps forbidden in each interval are exactly those touching these labels, and the exponential factor for forbidden jumps depends only on the exposure; the remaining density is the Poisson density of the hole edges. Mutual exchanges of exposed labels are also included among the known jumps. The same holds for the uniform completion of the given partial seam permutation.

Let $G_D$ denote the event that all remaining cycles touch a pin, and $G_D^{ij}$ the event that $A_{ij}$ holds in the remaining cycles and all of them except the marked cycle touch a pin; if either point is exposed, this event is empty. For any nonnegative measurable function $\Phi$,
$$
\begin{aligned}
\int \Phi(a)Q_a(G_D)\,dM_D(a)&=Z_D E_D\Phi(B_D),\\
\int \Phi(a)Q_a(G_D^{ij})\,dM_D(a)&=Z_{D+i} E_{D+i}[1_{A_{ij}}\Phi(B_{D+i})].
\end{aligned}\tag{IR3}
$$
Here $\Phi$ may depend on all exposed trajectories. Checking graph by graph, the first line has only one choice, namely exposing all free cycles, and the second line has only one choice, namely exposing all unmarked free cycles. This also explains why the second line need not be absolutely continuous with respect to the first.

### 2.3  Block matrices, cofactors and singular exposures

Cut one period open at $i,j$, the seam, the finitely many pins, and the exposed jump times; instantaneous operations can be split into a front and a back side. For each segment take the random partial permutation matrix of transfers between holes, killing all trajectories that meet a pin, including continuous killing at the boundary, with columns as starting points. Let $\mathsf P$ be the block cyclic matrix from each slice to the next, and $U=E_{Q_a}\mathsf P$. If one of the two points is not a hole, the corresponding cofactor below is defined to be zero. Then
$$
Q_a(G_D)=\det(I-U),\qquad Q_a(G_D^{ij})=\operatorname{adj}(I-U)_{ji}.\tag{IR4}
$$
For the proof, first take a deterministic partial permutation. Its directed graph decomposes into chains and cycles, and the complete cycles are exactly the surviving pin-free cycles. When there is no such cycle, the matrix is nilpotent, and the $(j,i)$ entry of the inverse is the indicator that $j$ can be reached from $i$. When there is exactly one cycle, the determinant of the chain blocks is one, the adjugate of the cycle block $I-P_{\rm cycle}$ is the all-ones matrix, and the adjugate of the whole matrix keeps only this block. When there is more than one cycle, all cofactors are zero. This proves the random-matrix version of (IR4) pointwise.

On any time interval without instantaneous operations, first ignore killing. For the matrix $P$ of a single exchange, $P-I$ has rank one, so
$$
\wedge^k P-I=d\Gamma_k(P-I),
$$
where the right-hand side is the sum of single actions on the factors. The expectation of the exterior power of the product of Poisson exchanges is therefore generated by $d\Gamma_k(\sum_e(P_e-I)/2)$, and the solution is the exterior power of the one-body averaged kernel. At the seam, a uniform bijection at a single site has zero average on the exterior power for $k\ge2$, because exchanging two specified starting slots reverses the sign; this equals the exterior power of the rank-one averaged matrix. Several sites are handled by decomposing according to the number of slots at each site. Forced transports and killing projections are deterministic matrices. Independent products preserve the exterior-power identities of all orders. Continuous killing at the boundary can be obtained as the limit of projections at increasing dense cut points; visits to the boundary almost surely have positive duration, because exposed jumps cannot cross onto the boundary and the seam does not change the site. Bounded entrywise convergence of finite matrices gives the same conclusion. Any minor of the block cyclic matrix, grouped by source and target slices, is either zero or a product of minors of the independent steps times a fixed sign. Hence the mean of each minor of $\mathsf P$ is the corresponding minor of $U$. Expanding the minors of $I-\mathsf P$ then gives (IR4).

Slices without a source or sink can be removed using $\det(I-AB)=\det(I-BA)$ or block elimination, so $\Delta(a)=\det(I-U)$ does not depend on the positions of the source and sink. When $\Delta>0$, by (IR3)–(IR4) the double-insertion kernel under the usual exposure law $\Delta\,dM_D/Z_D$ equals $(I-U)^{-1}_{ji}$. The matrix $U$ is nonnegative with all row and column sums at most one, so in the nonsingular case its spectral radius is strictly less than one, and the inverse is the sum of transfers over all positive numbers of turns.

When $\Delta=0$, if $\operatorname{adj}(I-U)_{ji}\ne0$, then there is a nonnegative invariant column vector $v$ with $v_j>0$. In fact, one takes directly the $i$-th column of the adjugate, whose nonnegativity has already been given by the graph-by-graph proof above. From $\mathbf1^Tv=\mathbf1^TUv$, all columns with $v_b>0$ have no loss of mass. In particular, in the next open time interval starting from the sink $j$ there can be no leakage at the boundary. If at that time the hole graph contained a path to the inner boundary, then within a positive duration the probability of traversing this path in order and being killed would be strictly positive, a contradiction. The source and sink slices are both taken in the interior of open intervals. Therefore, when a singular exposure has nonzero weight, the sink can lie only in a finite connected component of the extended hole graph; below we call these holes bad holes. There is no need here to construct a periodic inverse in the singular case.

### 2.4  Deterministic lattice rerouting

Fix any ordinary slice. All operations are carried out in the slot graph extended to $\mathbb Z^3$; all slots of the inner boundary and of the exterior may be used for rerouting, and the test function is identically zero on them. We construct below a map $\phi$ from all slots to the infinite hole component, which is the identity on that infinite component. For each original slot edge $b$ choose a simple hole path $\pi_b$ connecting the images of its two endpoints, where an empty path is allowed. If both endpoints lie in the infinite hole component, choose the original edge and call the edge normal; otherwise call it abnormal. Ties in all choices can be broken by the lexicographic order of coordinates and slot numbers.

For each blocked cluster $C$, take the union of the closed $\ell^\infty$ neighborhoods of radius 4 of its sites to obtain $A_C$, and then fill in all finite nearest-neighbor components of its complement to obtain $H_C$. The set $A_C$ is nearest-neighbor connected, because the cubes of successive sites in the same cluster at least intersect. The sets $A_C$ are pairwise disjoint. Both $H_C$ and its complement are nearest-neighbor connected, and its circumscribed box is that of $A_C$, so $|H_C|\le C_0(1+\operatorname{diam} C)^3$. Different filled sets are either disjoint or nested. Indeed, if $A_{C'}$ lies in some bounded complementary component of $A_C$, then $H_C^c$ is connected, infinite and avoids $A_{C'}$, so $H_{C'}\subset H_C$. If each lies in the unbounded complementary component of the other, then $H_C$ itself avoids $A_{C'}$ and is connected to $A_C$, so it also lies in $H_{C'}^c$. Keep only the maximal $H_C$; they are pairwise disjoint and cover all blocked sites.

For such an $H=H_C$, let $S_H$ be the outer nearest-neighbor shell of sites and $I_H$ the inner nearest-neighbor shell of sites, that is, the outer and inner endpoints of the edges crossing between $H$ and $H^c$. We have $I_H\subset A_C$, each site of $I_H$ is at distance exactly 4 from $C$, and each site of $S_H$ is at distance exactly 5 from $C$. Their distances to other clusters are at least 5 and 4 respectively. Here and below, distances are in the maximum norm. Hence both sides consist of usable sites. Even if $S_H$ falls into the radius-four neighborhood of another cluster, the distance from a shell point to that cluster is still at least four, and there is still no blocked site within one step of a shell point.

To prove that the outer shell $S_H$ is connected under one step in the maximum norm, declare crossing edges adjacent if they "belong to the same unit square". They form only one adjacency component. Otherwise choose any one component; the sum of its indicator function over the edges of each unit square is zero modulo two, because all crossing edges on a square belong to the same component and their number is even. Any closed lattice path also has this property, since the lattice path can be reduced to the empty path by exchanging adjacent steps in different coordinates and cancelling backtracking steps. Hence the path sum modulo two from the origin to each point defines a function whose difference is exactly the indicator function of this component. This function is constant on each of the connected sets $H,H^c$; since the component is nonempty, the constants must differ, so the component contains all crossing edges. The outer endpoints of adjacent crossing edges are at maximum-norm distance at most one, so $S_H$ is connected under one step in the maximum norm. Each step is realized by at most three nearest-neighbor lattice edges, and the sites passed through are at distance at most one from the starting shell point, so they are all usable. When a lattice path is lifted to a hole path, the intermediate slots may be chosen arbitrarily, and a change of slot at the same site can pass through a usable neighboring site. Therefore all shell slots can be connected to one another within the circumscribed box of $H$ enlarged by a constant, with length at most $C_l(1+\operatorname{diam} C)^3$. The inner shell slots are also joined to the outer shell by one step.

These shells and the slots outside all filled sets belong to the infinite hole component. For the proof, first take a lattice path going to the exterior far from all filled sets. When the path passes through some $H$, replace the consecutive piece of path inside $H$ from the first inner shell site to the last inner shell site by the above usable path, keeping all crossing edges. Even if two filled sets are adjacent, the shared crossing edge can be kept, because both its endpoints are usable inner shell sites. The same applies when the path starts at a shell site. The newly inserted paths are already usable throughout and need no further rerouting. The infinite component is unique, because the blocked sites and obstacles are finite in number. Another consequence is that each hole in $H$ belonging to the infinite component has a hole path from it to $S_H$; taking the initial piece up to the first exit from $H$ and removing loops, its length is at most $l|H|+1$.

Inside each $H$, map the bad holes and the obstacle slots all to one fixed outer shell slot. Outside all $H$, map an obstacle slot to a hole at the same site. The other slots are left unchanged. If the original edge lies entirely inside some $H$, connect the images by two paths to the outer shell and a connection on the shell. If the original edge crosses the boundary, the sites on the boundary are all usable; the inner shell contains no bad holes but may contain individual obstacle slots. If such a slot has already been mapped to the outer shell, first connect near the shell back to a hole at the original site, and then cross the boundary along the original lattice edge. For an edge entirely outside all $H$, use directly a slot edge between the original sites. For normal edges the original edge is always kept with priority. After removing loops in all cases, set
$$
L_b=1+\max\big(\{0\}\cup
\{\operatorname{diam} C:\ H_C\text{ is a retained set and }b\text{ has an endpoint site in it}\}\big).
$$
Then $|\pi_b|\le C_l L_b^3$, and every site on the path is at distance $\le C_l L_b$ from the site of the initial endpoint of $b$. These two bounds also cover the cases of adjacent filled sets and overlapping outer shells.

### 2.4a  Local Nash and unit-flow bounds from the regularity conditions

Here we give an independent derivation of the two deterministic inputs of §1.2. Fix a slice that is regular with respect to $x$ and a large radius $R$. A cluster intersecting $B_{10R}(x)$ has at most five sites; otherwise explore six connected sites from an intersection point, and all six fall within radius 40. The filled set of each such near cluster has uniformly bounded diameter, and it cannot contain a bad hole. If there were a bad hole, then along each of the six rays from it one would be blocked before leaving the filled set, and the six blocked sites would all lie in one ball of fixed radius, violating the local regularity condition. The $M_*$ of §1.2 can be taken to be a sufficiently large constant. For the other clusters let $b$ be the distance from $x$ to the nearest point of the cluster. The diameter of the filled set is at most $2(1+b)^{1/300}+8$, so all its points are at distance at least $9R$ from $x$. Here the lower bound on $R$ can be chosen to depend only on fixed constants.

Using the map $\phi$ of §2.4, let $v$ be a function on holes supported above $B_R(x)$, and let $\widetilde v=v\circ\phi$. For each hole in the support, $\phi$ is the identity, and all points whose image falls in the support lie in $B_{R+C}(x)$, with a uniformly bounded number of preimages. Hence $\|\widetilde v\|_2\ge\|v\|_2$, $\|\widetilde v\|_1\le C\|v\|_1$. On any nonzero difference of the lifted function, the length and displacement of the rerouted path are bounded, and each hole edge is used by only a bounded number of such paths. Applying Cauchy along the paths therefore gives $\mathcal E_{\rm full}(\widetilde v)\le C\mathcal E(v)$. The Nash inequality on the full slot graph can be derived directly from the one-body heat kernel. For $u>0$,
$$
\|w\|_2^2\le C u^{-3/2}\|w\|_1^2+u\mathcal E_{\rm full}(w)
$$
follows from the supremum estimate for the heat semigroup and $1-e^{-uL}\le uL$, where the supremum bound uses only the one-body Fourier formula in the first paragraph of §3.1. Optimizing over $u$ and substituting $\widetilde v$ gives the required $\|v\|_2^{10/3}\le C\mathcal E(v)\|v\|_1^{4/3}$.

Next take any hole $a$ above $B_R(x)$. On the full slot graph, a unit flow from $a$ to infinity can be taken to be the integral over positive times of the gradient of the one-body heat kernel, multiplied by the edge conductance. By the heat equation its divergence is $\delta_a$. On an edge at distance $d$ from $a$, the gradient kernel bound of §3.1,
$C_N(1+t)^{-2}(1+d/\sqrt{1+t})^{-N}$, integrates to $O((1+d)^{-2})$. Rerouting along the paths of §2.4 leaves the divergence unchanged, because $\phi(a)=a$. The rerouting displacement of an original edge at distance $d$ from $a$ is at most $C(1+d)^{1/300}$, as seen from the above diameter bounds for near and far clusters and the range of the paths in §2.4. If the rerouting of an original edge passes through a hole edge at distance $d'$ from $a$, then $1+d$ and $1+d'$ are comparable, and the original edge falls in the ball of radius $C(1+d')^{1/300}$ centerd at this hole edge. There are at most $C(1+d')^{3/300}$ original edges, and the paths have had their loops removed. The new flow thus has the envelope $C(1+d')^{-199/100}$. For $d'\le R$, reroutings of far clusters cannot touch this edge, because the rerouting displacement is uniformly small relative to the distance of the far cluster; the count then becomes a constant and the decay is $C(1+d')^{-2}$.

### 2.5  Probability tails and pairwise summation of the energy

We still fix the time, and the probabilities below are uniform for $P_D$ or $P_{D+i}$. For any specified site $x$, consider the event that there exists a filled set containing $x$ whose cluster diameter lies in $[R,2R)$. Then there is a blocked site $z$ at distance at most $2R+4$ from $x$ whose cluster has radius at least $R/2$ about $z$. In the far-cluster bound of the first item of §2.1 (or directly by Appendix A.3–A.4), choose the anchor at $x+30Re_1$ and use the scale $R$. The probability of this event is then $\le C\exp(-cR^\xi)$, for sufficiently large integers $R$. On the other hand, when $R$ exceeds a fixed threshold, one can choose 12 connected blocked sites of the cluster starting from $z$; since each step does not exceed 8, the number of choices for given $z$ is a constant. Taking the first slot at each site and using the same-time 12-point estimate and a union bound gives $CR^3\lambda^{36}$. Taking the geometric mean of the two bounds and absorbing polynomials, we obtain for every sufficiently large $R$
$$
P_D\{\exists H_C\ni x,\ R\le\operatorname{diam}C<2R\}
\le C\lambda^{18}\exp(-c'R^\xi).\tag{IR5}
$$
When the 12-point extension is to be avoided, using six points replaces $\lambda^{18}$ in (IR5) by $\lambda^9$, and the energy conclusions below are unchanged.

If some slot at $x$ is a bad hole, then $x$ lies in a retained set. For retained sets of diameter greater than a fixed threshold, dyadic summation of (IR5) is already sufficient. Otherwise, along each of the six coordinate rays one must meet a blocked site before leaving the retained set, since otherwise one could walk to the outer shell. The six sites are distinct and all located within a fixed radius, and the six-point estimate and a union bound give
$$
P_D\{v\text{ is a bad hole}\}\le C\lambda^{18}.\tag{IR6}
$$
Since at least one endpoint of an abnormal edge is an obstacle or a bad hole, the one-slot estimate and (IR5) give, for each $N$,
$$
E_D[1_{\{b\text{ abnormal}\}}L_b^N]\le C_{l,N}\lambda^3.\tag{IR7}
$$

Let $J$ be a finite-energy flow on the full slot graph with divergence $h$; choose an arbitrary positive direction for each undirected edge, with conductance $c=1/2$. Transporting $J_b$ along $\pi_b$ gives $J'$, whose divergence is $\phi_*h$. On a fixed graph there are only finitely many abnormal edges, so there is no convergence problem in the pointwise summation. Let $m_{bd}$ be the number of undirected edges shared by the two paths times the indicator of "at least one is abnormal". If the sites of the initial endpoints are at distance $q$ and $m_{bd}>0$, then the $L$ corresponding to some abnormal path is at least $c_l(1+q)$, and $m_{bd}$ is at most the length of that abnormal path. Hence by (IR7)
$$
E_D m_{bd}\le C_{l,N}\lambda^3(1+q)^{-N},\qquad
\sup_b\sum_d E_Dm_{bd}\le C_l\lambda^3
$$
(take $N>3$). This step requires no independence between the two edges. Normal paths do not overlap pairwise. Expanding the square and using $2|J_bJ_d|\le J_b^2+J_d^2$ gives
$$
E_D\sum_{e\ {\text{hole edge}}}\frac{|J'_e|^2}c
\le \sum_b\frac{|J_b|^2}c+\frac1c\sum_{b,d}|J_bJ_d|E_Dm_{bd}
\le(1+C\lambda^3)\sum_b\frac{|J_b|^2}c .\tag{IR8}
$$
Take the site potential $w$ with Fourier transform $\widehat f/(l\epsilon_p)$, let all slots of a site have the same potential, and take $J_b=c\nabla_b w$, where the gradient is directed as initial endpoint minus terminal endpoint. The symbol of the slot-graph Laplacian on the subspace of functions constant at each site is $\epsilon_p$, so the divergence is exactly $h$, and by Parseval the total energy is $F$. The Fourier transform of the potential is integrable in three dimensions and its differences are square integrable, so this construction does not need to assume that the potential itself is square integrable.

### 2.6  Closing the energy estimate and mixing

Split the left-hand side of (IR2) into $X_{\rm bad}+X_{\rm good}$ according to whether the sink is a bad hole. For the first term, use the second line of (IR3) directly; this applies even when $\Delta=0$. The normalized bad-sink weight of each source-sink pair is at most
$$
\frac{Z_{D+i}}{Z_D} P_{D+i}\{v\text{ at time }t\text{ is a bad hole}\}\le C\lambda^{18}.
$$
Since $\sum h=\|f\|_1$, integration gives $X_{\rm bad}\le C\beta\lambda^{18}\|f\|_1^2$. This estimate does not treat the common exposure measure $M_D$ as a probability.

Under the usual exposure law of $P_D$, almost surely $\Delta>0$. Let $g_t$ be the periodic solution of the forward equation, that is, on each smooth interval
$$
\dot g_t=-L^{\rm hole}_t g_t+h|_{\text{holes}},\qquad
\langle g_t,L^{\rm hole}_tg_t\rangle
=\mathcal E_t(g_t)=c\sum_{e\ {\text{hole edge}}}|\nabla_e g_t|^2,
$$
extended by zero to the inner boundary and outside the lattice region, with instantaneous operations carried out by forced transport, seam averaging and pin projection. Existence and uniqueness follow from the spectral radius of the homogeneous transfer matrix over one turn being less than one. Duhamel integration over the sources of all past periods gives a nonnegative solution. Specifically, for fixed $s\ne t$ the propagation kernel from source to sink, which first goes from $s$ to the first time $t$ and then adds any number of full periods, is exactly the $(j,i)$ entry of the inverse in the nonsingular case of (IR4). Hence by (IR3)–(IR4) and interchange of nonnegative integrals,
$$
\begin{aligned}
X_{\rm good}&=E_D\,\frac1\beta\int_0^\beta
\sum_{v\ {\text{good hole}}} h(v) g_t(v)\,dt,\\
E_D\,\frac1\beta\int_0^\beta \langle h,g_t\rangle\,dt
&\le X_D .
\end{aligned}
$$
The equality in the first line uses that singular exposures contribute zero to good sinks. The second line only discards all singular weights. Instantaneous operations are all contractions in counting $\ell^2$; integrating $\tfrac12\partial_t\|g_t\|_2^2$ and using periodicity, we get
$$
E_D\,\frac1\beta\int_0^\beta\mathcal E_t(g_t)\,dt\le X_D .
$$
At each time, reroute the same deterministic flow of §2.5 according to that slice. Since $h,g_t\ge0$ and $\phi$ fixes good holes, we have
$$
\sum_{v\ {\text{good hole}}}h(v)g_t(v)
\le\langle\phi_*h,g_t\rangle=\sum_e J'_e\nabla_e g_t .
$$
Applying Cauchy–Schwarz to the joint measure over time, exposure and edges, and using (IR8), we obtain
$$
X_D\le\sqrt{(1+C\lambda^3)F X_D}+C\beta\lambda^{18}\|f\|_1^2.
$$
From $2\sqrt{ab}\le a+b$ we get (IR2), after changing the constant in the last term.

In the slot model the Hamiltonian of neighboring sites is $\sum_{u,v}(I-P_{uv})/2$, where $P_{uv}$ is the slot exchange. Compression of the boundary to the all-up state is realized by the limit of pins dense in time. After removing a constant, the positive-field term is $H_{\rm field}=\mathfrak h\sum_x n_x$, and one can add Poisson up pins independently at each slot with rate $\mathfrak h$. The probability that each down-colored time segment carries no additional pin is its field weight, and the same holds when an open arc is present. Uniform averaging at the seam is the symmetric projection at each site, and after summation $a(f)$ and $a(f)^\dagger$ both preserve the symmetric subspace. Therefore, mixing (IR2) according to $Z_D\,dP_{\rm Poisson}(D)/E_{\rm Poisson}Z_D$ gives the finite-volume (2). Time-translation invariance is used only in the physical trace after mixing, to turn the double integral divided once by $\beta$ into a single integral. In taking translation averages, the proportion of boundary translations lost tends to zero, and for fixed $\beta$ the two-point functions are controlled by products of operator norms. Along the translation-averaged thermodynamic limit of §1 and the limit of decreasing differentiable positive fields, (2) is preserved.



## 3  Equations of motion and mixed times

### 3.1  Repulsive kernels and algebra

Let $L_k$ be the positive generator obtained when rate-$1/2$ slot-edge exchanges act on $k$-slot subsets, and $P_t^k=e^{-tL_k}$. Let $b_i$ be the raising operator of a slot, and let $\operatorname{Sym}$ denote compression to the symmetric space at each site. Since $\operatorname{Sym}\prod_{i\in X} b_i=A_X$, commuting edge by edge in the unprojected space and then compressing gives
$$
\tau A_X=L_k A_X-D_X,\quad
D_X=\sum_{i\in X,j\sim i,\, j\notin X} D_{X,ij},\quad
D_{X,ij}=\operatorname{Sym}\big[(b_j^\dagger-b_i^\dagger)b_{X\cup\{j\}}\big]. \tag{3}
$$
Edges with both endpoints in $X$ commute with the product. On exchanging $X$ and $X-i+j$ the corresponding term changes sign. Therefore the sum $\sum_Y P_u^k(X,Y)D_Y$ can be written as endpoint differences of the kernel, with each configuration edge taken only once, multiplied by the corresponding $D_{Y,ij}$; the adjoint formula is analogous.

Each $D_{X,ij}$ is a finite sum of terms $A_U^\dagger A_V$ with bounded coefficients, $|U|\ge1,\ |V|=k+|U|$, where the site multiplicities of $V$ cover $X+j$ and $U$ lies only at the two endpoint sites. Indeed, first factor out the annihilation operators away from the edge; the initial occupations of the two endpoints must contain at least the multiplicities of $X+j$. Treat the two possible occupation changes separately, and by induction on increasing initial total occupation use $A_u^\dagger A_v$ to eliminate the matrix element with initial multiplicities $v$ and final multiplicities $u$. It is nonzero at this starting point and zero at other starting points of lower or equal total number, so the recursion is legitimate. In particular,
$$
D_x=\sum_{y\sim x}(n_y a_x-n_x a_y),\qquad
n=l a^\dagger a+(l-1)A_{xx}^\dagger A_{xx}+\cdots .
$$
The second formula is determined directly on down numbers $0,1,2$, and the omitted terms contain at least three pairs.

The comparison kernel $Q_t^k$ is that of independent slot walks, symmetrized, with repeated slots allowed at the endpoint; $I$ is the restriction to legal configurations. For fixed $k$, the following is a bound on absolute row sums uniform in the starting point, with $\langle t\rangle=1+t$:
$$
\|P_t^k I-I Q_t^k\|_{\infty\to\infty}\le C\langle t\rangle^{-1}.
$$
The Fourier multiplier of the site marginal of the one-slot kernel is $e^{-t\epsilon}$, and the factor for the mean-zero component within a site is $e^{-3lt}$. Hence the supremum of the one-slot kernel is $C\langle t\rangle^{-3/2}$, and the absolute row sums of any fixed number $d$ of spatial differences and $b$ time derivatives are at most $C_{d,b}\langle t\rangle^{-d/2-b}$. For example, for $t\ge1$, in the variable $p\sqrt t$ the fixed-order derivatives of the multiplier, after removing the corresponding powers, have integrable Gaussian upper bounds, and integration by parts gives the kernel envelope $C_N\langle t\rangle^{-3/2}(1+|x|\langle t\rangle^{-1/2})^{-N}$; for $t\le1$ it follows from boundedness of the generator. For the displacement tail one can alternatively use exponential moments to obtain the upper bound $C\exp[-c\min(a,a^2/\langle t\rangle)]$ for the probability of being outside a ball, where $a$ is the radius of the ball.

After attaching a label to each initial particle of the exchange process, each label individually performs the above walk. The occupation probability is $p_t(i)=\sum_{a\in X}P_t^1(a,i)$, and the joint occupation probability of any $d$ specified distinct slots is at most $\prod_i p_t(i)$. This is because the actual joint probability obeys the repulsive heat equation for $d$ slots, while the product is a supersolution: computing its source term edge by edge, on an edge with both ends occupied it is $\tfrac12(p_t(i)-p_t(j))^2$ times the remaining factors. Hence the probability that any pair is at the same or neighboring sites is at most $C_k\langle t\rangle^{-3/2}$, and the probability that $d$ specified slots are simultaneously occupied is at most $C_k\langle t\rangle^{-3d/2}$.

Write $V=I L_{\rm ind}-L_k I$. On symmetric functions only two neighboring slots $i,j$ contribute, and each pair gives $[2F(i,j)-F(i,i)-F(j,j)]/2$ with the other variables fixed, that is, a mixed difference in the two legs. Hence the row sum of
$$
P_t^k I-IQ_t^k=\int_0^t P_u^k VQ_{t-u}^k\,du
$$
is at most $C\int_0^t\langle u\rangle^{-3/2}\langle t-u\rangle^{-1}du\le C\langle t\rangle^{-1}$. Below, when a row sum includes endpoint edge differences, the convention is to sum absolute values over all legal undirected configuration edges. A one-step difference at the starting point and an edge difference at the endpoint each have row sums $C\langle t\rangle^{-1/2}$, and both differences together have $C\langle t\rangle^{-1}$; all follow from the independent kernel plus the above error, because the configuration graph has bounded degree. The same applies to the difference $\partial_c$ under which all sites of the starting point are translated together by one step. Moreover,
$$
\|\partial_c(P_t^k I-I Q_t^k)\|_{\infty\to\infty}\le C\langle t\rangle^{-3/2}.
$$
Let $E_t=P_t^k I-IQ_t^k$. In the identity $E_{2t}=P_t^k E_t+E_t Q_t^k$, in the first term the difference acts on $P_t^k$, and in the second term it is moved to $Q_t^k$ by translation equivariance, which gives the claim. Throughout, $I$ is kept as a map between the two spaces, and no repulsive estimate is needed at illegal starting points.


### 3.2  Short-time high-spectrum truncation and local moments

Fix a small $\delta>0$ and put $t_*=\lambda^{-2+\delta}$. The symbol $\lesssim_*$ allows an extra factor $C_\delta\lambda^{-C\delta}$ and a fixed power of the logarithm, where the $C$ in the power is independent of $\delta$. In unstarred estimates the constants may depend on the fixed $\delta$. A vector is called admissible in this section if it is obtained by superposing the finitely many operator and imaginary-time operations of §1.1, with total duration at most $C t_*$, and if the sum of the products of the operator norms of the terms, weighted by the absolute values of the coefficients, is at most $\lambda^{-C'}$. Absolutely convergent integrals are allowed. Such vectors, and the vectors obtained from them by a further fixed number of operations of polynomial cost, satisfy
$$
\|1_{\tau>\eta}(1+\tau)e^{u\tau}v\|\le C_M\lambda^M,\qquad
\|e^{u\tau}v\|\le2\|v\|+O(\lambda^M),\quad
\eta=C_M'\lambda^2|\log\lambda|,\quad 0\le u\le C t_* .
$$
This is because §1.1 gives $\|e^{\beta\tau/4}v\|\le\lambda^{-C'}$, and $\eta t_*=o(1)$. $M$ can be taken as large as needed, and a fixed finite family of estimates shares a sufficiently large $C'_M$. Differentiations below can first be carried out in the interior of the time interval, because the positive spectrum has a strip margin and the negative spectrum is smoothed by the positive duration. Local multiplication satisfies $[\tau,C]=[C,H]$, which holds on the domain of the generator by the real-time product rule, and at endpoints we use strong continuity. Integrals and infinite sums can be passed to the limit term by term.

Let $v(t)=e^{t\tau}v(0)$, $u_Z(t)=\|A_Z v(t)\|^2$, $|Z|=k$. Then
$$
u_Z'\le (-L_k+2\eta)u_Z+C_k\sum_{j:\,j\ \text{and }Z\text{ at the same site or neighboring sites},\, j\notin Z}u_{Z+j}+O(\lambda^M). \tag{4}
$$
Indeed, $A_Z\tau v=\tau A_Zv-(L_k A)_Zv+D_Zv$. For the first term use the high-spectrum truncation, and for the second use $2\operatorname{Re}\langle w,w'-w\rangle\le\|w'\|^2-\|w\|^2$. For one term $\langle A_U A_Zv,A_Vv\rangle$ of the third, if it is nonzero, the annihilation multiplicities on both sides cover $Z$ plus one slot at a neighboring or the same site. Use the sum-of-squares bound and then the diagonal comparability of §1.3 to remove the remaining points.

Next take finitely many anchors $\xi$ and $R\ge1$, and let $w_i=\sum_{x\in\xi}\exp(-|x_i-x|_\infty/R)$, where $x_i$ is the site of slot $i$. Take
$$
W_k=\sum_{|Z|=k}\prod_{i\in Z}(w_i n_i^{\rm slot})
$$
restricted to the symmetric space, where $n_i^{\rm slot}$ is the projection onto the down color of the slot. After summation it commutes with the permutations at each site. Its expectation is comparable in both directions with $\sum_{|Z|=k}(\prod_{i\in Z}w_i)u_Z$. When $R$ and the number of anchors grow at most polynomially,
$$
\frac d{dt}\langle v,W_k v\rangle\le(2\eta+C_k/R^2)\langle v,W_k v\rangle+O(\lambda^M). \tag{5}
$$
The proof is as follows. Take $B=(W_k+\varepsilon)^{1/2}$. The operator $W_k$ is quasilocal and diagonal, and the series of local commutator derivatives converges absolutely in norm, because each single term involves only $O_l(k)$ edges. For fixed $\varepsilon>0$, $B$ can also be differentiated, for example by the analytic functional calculus. Use $B^2\tau+\tau B^2=2B\tau B+[B,[B,\tau]]$. The first term is handled by the high-spectrum bound, and the operator-norm cost is uniform for $0<\varepsilon\le1$. For the second term we may return to the slot basis, because $B$ and the full Hamiltonian both commute with the symmetric projection. If the configuration $\sigma$ becomes $\sigma^e$ under the transposition $e$, the corresponding absolute coefficient is $(B(\sigma)-B(\sigma^e))^2/2$. Write $W_k$ as the sum of the weights of all $k$-subsets of down slots, match the subsets by the transposition, and use the reverse triangle inequality for the Euclidean norm, with the constant term $\varepsilon$ matched to itself. For each affected subset, the square of the difference of the square roots of the weights does not exceed $C R^{-2}$ times the original weight. Each subset is affected by at most $6lk$ edges. Hence the absolute row sum is at most $C_k R^{-2}W_k(\sigma)$, and by the symmetry of the transposition the quadratic-form estimate gives the claim. This estimate can also be made as an operator inequality edge by edge and then summed, so it applies to the infinite slot algebra. After integration let $\varepsilon\downarrow0$.


### 3.3  Propagation of the hierarchy and its range of validity

Let $\lambda^{D_1}\le B\le\lambda^{-D_2}$, where $D_1,D_2$ are fixed nonnegative constants, and let $v(0)$ be admissible. Both of the following conclusions are for $0\le t\le Ct_*$.

1. If initially $\|A_Zv(0)\|\le C_k B\lambda^{3k/2}$ holds for each fixed $k=|Z|\ge0$ and all legal $Z$, then the same estimate still holds at time $t$.
2. If $\|v(0)\|\le C_0B$ and the initial bounds for $k>0$ hold only for those $Z$ all of whose slots are at distance greater than $c\lambda^{-1-\delta}$ from a given source set, then the conclusion is guaranteed only for those $Z$ all of whose distances are greater than $c'\lambda^{-1-\delta}$, where any fixed $c'>c$ is allowed. We call this far control $B$. The source set may consist of several points at arbitrary mutual distances.

Proof. $k=0$ is the high-spectrum estimate. For other fixed $k$, starting from (4), integrate level by level with positivity-preserving kernels up to $N>k$. Each new slot is at the same site as, or a site neighboring, some old slot, so the number of choices is at most $C_N$. Also $e^{2\eta t}\le2$. The initial-value terms containing $q<N-k$ additions are at most
$$
C_N B^2\lambda^{3k}(t\lambda^3)^q .
$$
In the far version, first discard the part where some intermediate label deviates from the initial position of its ancestor by more than $R=\lambda^{-1+\delta/4}$. In fact, for fixed $N$, some segment must have displacement greater than $(R-N)/(N+1)$. The one-body tail of the exchange labels and $R^2/t_*\ge\lambda^{-\delta/2}$ give an error smaller than any power, which absorbs the time integrals and all polynomial costs. This cutoff is also used for the terminal term.

To verify the terminal cost, let $C_j$ be the positive kernel adding a nearby slot from level $j$. The terminal chain is
$$
P_{u_k}^k C_k P_{u_{k+1}}^{k+1}\cdots P_{u_{N-1}}^{N-1} C_{N-1}u_{\cdot}(a),
\quad a=t-\sum_{j=k}^{N-1} u_j\ge0 .
$$
There are $N-k$ integration variables here; we can take $a,u_{k+1},\ldots,u_{N-1}$ and determine $u_k$ from the total duration. Fix $a$ and the endpoint configuration and go backwards. Each time, the row sum of $C_j^*$ is at most $C_N$ times the indicator that a neighboring pair exists. Hence the first deletion is bounded, and each other deletion takes place after a walk of duration $u_j$, with cost at most $C_N\langle u_j\rangle^{-3/2}$ by §3.1 and reversibility. For the last single term $P^k_{u_k}$ use the bound one. The integrals over all of $u_{k+1},\ldots,u_{N-1}$ are bounded, and only the integral over $a$ loses $t$.

On the endpoints not discarded, take the initial $k$ sites as anchors; the weight has a positive constant lower bound pointwise. By (5) and $t_* R^{-2}=o(1)$,
$$
\sum_{\text{retained endpoints}}u_Z(a)\le C_N\langle v(a),W_N v(a)\rangle
\le C_N B^2(\lambda^3 R^3)^N+O(\lambda^M).
$$
In the initial estimate, whenever some coordinate does not satisfy the far condition, the sum of its weights has the decay $\exp(-c''\lambda^{-5\delta/4})$, which absorbs all fixed powers. The terminal cost is at most $C_N t_* B^2\lambda^{3N\delta/4}$, and it suffices to choose a fixed $N$ with $3N\delta/4>3k+2$. After this, take $M$ sufficiently large for the integration errors. Here $N$ affects only the constants, so the global conclusion loses no power of $\lambda$. If a common starred loss has already been absorbed into $B$, the proof still holds. In particular, by (1), $v(0)=A_X$ has the global control $B=\lambda^{3|X|/2}$.

**Particle-number moments nearby.** For any admissible $v$, if $\|v\|\le B$, then on a ball $\mathcal B$ of radius $R'\ge\lambda^{-1}$ that is at most polynomially large,
$$
\|(1+N_{\mathcal B})^{j/2}v\|
\le C_{j,\delta}\lambda^{-\delta}B(1+\lambda^3(R')^3)^{j/2},
\quad N_{\mathcal B}=\sum_{x\in\mathcal B} n_x .
$$
Here we also require that each term of the bounded multipliers forming $v$ changes the occupation of only a fixed number of slots, or that they have been expanded into such terms with the sum of absolute coefficients of polynomial cost, which is precisely the situation in the later applications. To prove this formula, use $R=R'$ with the center of the ball as anchor, and put $N_w=\sum_i w_i n_i^{\rm slot}$. $(1+N_w)^d$ is comparable in both directions with $\sum_{i=0}^d W_i$, as seen by expanding power by power and merging repeated slots. When a single local multiplier acts, the value of $(1+N_w)$ changes by at most a fixed constant, so the cost in the weighted vector norm is at most $C_d$ times the operator norm of that term. One can also use the same weight directly outside the support of the term. By (1), (5) and the triangle inequality,
$$
\|(1+N_{\mathcal B})^{d/2}v\|\le C_d\lambda^{-A}(1+\lambda^3(R')^3)^{d/2}
$$
where $A$ is independent of $d$. Spectral Hölder interpolation with $\|v\|\le B$ and a sufficiently large choice of $d$ give the claim. In particular, when $R'=C\lambda^{-1-\delta}$, a fixed order has only a starred loss. Additional far annihilation operators can first be merged into $v$, and one interpolates with the smaller $B$ of that vector itself; the order may increase with the number of annihilation operators carried, while the interpolation loss is still fixed at $\lambda^{-\delta}$.


### 3.4  Gradients and short-time differences

Differentiating $e^{u\tau}(P_u^k A)_X$ gives
$$
A_X=e^{t\tau}(P_t^k A)_X+\int_0^t e^{u\tau}(P_u^kD)_X\,du. \tag{6}
$$
Taking $t=t_*$, the one-step difference at the starting point is $O_*(\lambda^{3k/2+1})$. For the first term use the row sum of the starting-point difference and (1). For the second, first transfer one endpoint difference using the antisymmetry of (3), which gives
$C\lambda^{3(k+1)/2}\int_0^{t_*}\langle u\rangle^{-1}du$. This holds for any legal starting edge. The same estimate allows additional far annihilation operators, with the source set taken to be the initial sites. This is because, before applying $e^{u\tau}$, the terms consisting only of annihilation operators satisfy the global bound, and normally ordered terms with local creation operators can be commuted directly at places far from these creation operators; after cutting off the tail of the kernel, use the far version of §3.3. Below, $O_{\rm far,*}$ denotes simultaneously the vector bound and this far control. The default source set consists of the starting points listed, and short-time kernel displacements are truncated within a fixed multiple of $\lambda^{-1-\delta}$, with an error smaller than any power.

For an edge $x,x+e$, $\nabla a_x=a_{x+e}-a_x$. When $Z$ does not touch the sites of this edge, $A_Z\nabla a_x$ is precisely a one-step difference of $|Z|+1$ bodies. For all $Z$ and $0\le s\le Ct_*$ we have
$$
\|A_Z e^{s\tau}\nabla a_x\|\lesssim_*
\lambda^{3(|Z|+1)/2}\big(\lambda+\langle s\rangle^{-3/4}\big).
\tag{7}
$$
When $Z$ is empty, use (6) and the high-spectrum bound. Otherwise iterate (4), where the square of the initial value is at most $C_*\lambda^{3(|Z|+1)}$ times $\lambda^2$ plus the indicator of touching the edge. In the initial-value terms with $q$ additions, fix the times of the additions, the parent labels and the relative displacements, and for each final label trace back its ancestors. The kernels can be realized by the labelled exchange process, and when only one label is tracked in each segment the marginal is the one-body kernel. If the displacement at a branching is defined as mapping the specified parent slot to a specified neighboring slot or slot at the same site, the spatial multiplicity is bounded. After dropping the restriction that excludes paths with illegal additions, the terminal mass touching the edge is at most $C_q\langle s\rangle^{-3/2}$: there are $q+1$ segments in total, the longest has length at least $s/(q+1)$, and the supremum of the marginal of that segment remains of the same order after passing through the other kernels and maps of fixed bounded multiplicity. More formally, one can pull back the terminal indicator function segment by segment, assigning zero when the added position is already occupied, and use as an upper bound a nonnegative function depending only on the tracked parent slot; neither independent labels nor conditional marginal estimates are needed. The remaining cost of summation and integration is $C_q(s\lambda^3)^q$. For the truncation use the rough global initial bound of §3.3, with $N$ taken large enough to absorb an additional $\lambda^2$. If annihilation operators are added only far away, the factor $\lambda$ can be kept directly from the initial difference in (6) and far propagation.

Moreover,
$$
e^{u\tau}A_X-A_X=
O_{\rm far,*}\!\left(\lambda^{3k/2}
[\lambda^2(1+u)+\lambda^{3/2}\sqrt{1+u}]\right),\qquad u\le C t_* .
\tag{8}
$$
By (6), first split into $e^{u\tau}(I-P_u^k)A$ and the negative of the integral term, and integrate the latter using the row sum of the endpoint difference. For the $A$ in the former use (6) again, with time $t_*$. To estimate the first term, use the symmetric edge weights of the configuration graph and write
$$
 \partial_t P_t^k=-P_{t/2}^k L_k P_{t/2}^k,\qquad
 \|\partial_t P_t^k\|_{\infty\to\infty}\le C\langle t\rangle^{-1}.
$$
Write the $L_k$ in the middle as a quadratic form in edge differences; the row sum of the endpoint difference of the left kernel and the row sum of the starting-point difference of the right kernel are each given by §3.1 as $C\langle t\rangle^{-1/2}$. Integration shows that the absolute row sum of $P_{t_*}^k-P_{t_*+u}^k$ is at most $Cu/\langle t_*\rangle$. In the integral term, the row sum of the endpoint difference of $P_v-P_{v+u}$ is at most
$$
C\left[\min(1,u/\langle v\rangle)\langle v\rangle^{-1/2}+\langle v\rangle^{-1}\right].
$$
Here, for the endpoint difference of the independent kernel, we use the time-derivative bound of §3.1, and the comparison errors at the two times are each estimated by $C\langle v\rangle^{-1}$, so no derivative of the error kernel is needed. The cost of the integration is at most $C(\sqrt{1+u}+\log(2+t_*))$. In each kernel sum, applying §3.3 term by term before taking the absolute sum preserves the far control.

## 4  Packets and short-time propagation

### 4.1  Normal ordering and summation over positions

A packet of scale $r$ is a kernel satisfying $|\nabla^d f_r(x)|\le C_{d,N} r^{3+d}(1+r|x|)^{-N}$, where translations and frequency modulations of modulus at most $Cr$ are allowed. The values of $r$ used lie between some fixed power of $\lambda$ and a constant. Inverse transforms of smoothly scaled frequency cutoffs satisfy this bound, directly by integration by parts. The basic estimate below only requires $\|f_r\|_1\lesssim1,\ \|f_r\|_\infty\lesssim r^3$.

Let $X$ have $m\ge1$ slots, and let $K_y(X)=K(X-y)$ be a translation kernel whose support is at distance at most $C\lambda^{-1-\delta}$ from $y$. Finitely or countably many additional parameters are allowed, and their absolute mass is included in $|K|$. Write
$$
L=\sup_y\sum_X|K_y(X)|,\qquad H=\sup_X\sum_y|K_y(X)|.
$$
The latter quantity is controlled by an upper bound for the absolute mass after all relative positions are fixed. Take $B$ in the polynomial range described in §3.3. Suppose that, uniformly in all $y,X$, one has $\|v_{y,X}\|\le B$, together with the near moments relative to $B$ and the far control with source $y$ of §3.3, the far threshold being denoted by $c^\prime\lambda^{-1-\delta}$. Then
$$
\left\|\sum_{y,X}f_r(y) K_y(X) A_X^\dagger v_{y,X}\right\|
\lesssim_* B\big(L\lambda^{3m/2}+r^{3/2}\sqrt{LH}\big). \tag{9}
$$
If $L\le1$, for $1\le d\le m$ let $h_d$ be the supremum over all $d$-slot sets $U$ of the following total mass: fix the center $y=0$ and sum $\sum_X |K_y(X)|$ only over those $X$ that contain some common translate of $U$. Since a finite nonempty slot set has no nontrivial translation period, $H=h_m$, and (9) immediately gives
$$
C_* B\left(\lambda^{3m/2}+r^{3/2}\sum_{d=1}^m\sqrt{h_d}\right).
\tag{9a}
$$
If $L\le1$ and $H\lesssim_*\langle s\rangle^{-3(m-1)/2}$, then the upper bound is
$$
C_* B\big(\lambda^{3m/2}+r^{3/2}\langle s\rangle^{-3(m-1)/4}\big).
\tag{9b}
$$

Proof of (9). Expand the square and write the two sets of indices as $y,X$ and $y',X'$. If the two centers are more than $(2C+c^\prime)\lambda^{-1-\delta}$ apart ($C$ being the kernel support constant), then $A_X A_{X'}^\dagger=A_{X'}^\dagger A_X$. Let $A_{X'}$ act on $v_{y,X}$ and $A_X$ act on $v_{y',X'}$. The far control gives $C_*B^2\lambda^{3m}$, and then the two row sums are taken.

In the near part, $A_X A_{X'}^\dagger$ is normal ordered site by site. Specifically, when some site carries $i$ annihilation operators and $j$ creation operators, the local operator can be written as
$$
\sum_{h=0}^{\min(i,j)} (a^\dagger)^{j-h}F_{ijh}(n)\, a^{i-h}
$$
times a normalization constant, with all $F$ bounded. This formula is obtained by using $[a,a^\dagger]=1/l-2n/l^2$ repeatedly and moving the diagonal factors. The order $h$ deletes $h$ slots from each side at the same site. After combining all sites, the absolute value of the inner product of each term is at most
$$
C_m\left(\|A_{X'\setminus J'}v_{y,X}\|^2+
          \|A_{X\setminus J}v_{y',X'}\|^2\right),
$$
where $J,J'$ have the same site multiplicities; the normalization only changes constants. We treat the first of the two terms. Once $y,X$ and the slots deleted in $X$ are fixed, the positions of the deleted part of $X'$ are fixed, and there are boundedly many choices of slot labels. If in addition the remainder $W=X'\setminus J'$ is fixed, then $X'$ also has only boundedly many possibilities, and the total of the absolute values of the coefficients after summing over $y'$ is at most $C r^3 H$. If there is no contraction, then $W=X'$ and the same bound holds. Here
$$
\sum_{W\subset\mathcal B,\, |W|=m-|J|}\|A_Wv_{y,X}\|^2
\le C_m\langle v_{y,X},(1+N_{\mathcal B})^{m-|J|}v_{y,X}\rangle
\lesssim_* B^2 ,
$$
where $\mathcal B$ is taken to be the ball centered at $y$ of radius a fixed multiple of $\lambda^{-1-\delta}$. The final sum over $y,X$ costs $C L$. For the other term the two sets of labels are exchanged, so (9) holds. The key point is that the vector retained by the square is fixed, while the annihilation positions come from the other set of indices. If far annihilation operators are to be added, it is only required that they be far from all effective creation operators and source points. They are first commuted to the side of $v_{y,X}$, and then the interpolation of §3.3 is applied. For long-wave superpositions over the whole space that do not satisfy this positional condition, this formula asserts only the displayed norm bound.

For $P_s^m$ started from the translates of a fixed $m$-slot shape, $L=1$ and $H\lesssim_*\langle s\rangle^{-3(m-1)/2}$. The repulsive kernel is symmetric with respect to counting measure, because the rates in the two directions of each configuration edge are equal. The probability of prescribing all endpoints is at most $C_m\langle s\rangle^{-3m/2}$, and after the relative positions are fixed the effective number of common translations is at most $C_m\langle s\rangle^{3/2}\log^6(1/\lambda)$, by truncation with the one-body tails of §3.1. The tail sum over all translations is equivalent to summing over different endpoints with the starting point fixed, so the probability tail can be used. The endpoint edge difference kernel has $L\lesssim\langle s\rangle^{-1/2}$, and for $H$ the bound without differences can still be used. Suppose a fixed number of slots is added to the existing $m$ slots, the original slots are retained, the additional conditional kernel has bounded row sums, and, given the final slot set, the original slots can be identified in only boundedly many ways. Then $H$ is still counted with the original $m$. This allows the additional conditional kernel to vary with the original shape.


### 4.2  Propagation of creation operators

Taking the adjoint of (3) gives $\tau A_X^\dagger=-(L_mA^\dagger)_X+D_X^\dagger$. For an admissible vector $F$, differentiating $e^{(s-u)\tau}(P_u^m A^\dagger)_X e^{u\tau}F$ gives
$$
e^{s\tau} A_X^\dagger F=(P_s^m A^\dagger)_X e^{s\tau}F+
\int_0^s e^{(s-u)\tau}\sum_Y P_u^m(X,Y)D_Y^\dagger e^{u\tau}F\,du .
\tag{10}
$$
Another frequently used identity is
$$
A_X e^{s\tau}F=e^{s\tau}(P_s^m A)_X F+
\int_0^s e^{(s-u)\tau}\sum_Y P_{s-u}^m(X,Y)D_Y e^{u\tau}F\,du .
$$
This is obtained by differentiating $e^{(s-u)\tau}(P_{s-u}^m A)_X e^{u\tau}F$. Both formulas hold for $s\le Ct_*$.

If $F=A_Z\Omega,\ |Z|=k$, then
$$
e^{s\tau}a_x^\dagger F=(P_s^1 a^\dagger)_x F+
O_{\rm far,*}(\lambda^{3(k+1)/2}).\tag{11}
$$
Here the source set of the far control is $x$ together with all sites of $Z$. We first treat $G=(e^{s\tau}-1)F$ in the first term of (10). Let $p$ be the corresponding row of the one-body site kernel. By a single commutator,
$$
\|a^\dagger(p)G\|\le C\|p\|_2\|G\|+\|a(\bar p)G\|
$$
(with conjugates taken according to the linear summation convention). For the first term we use $\|p\|_2\le C\langle s\rangle^{-3/4}$ and (8), since $\lambda^2\langle s\rangle^{1/4}+\lambda^{3/2}\langle s\rangle^{-1/4}\le C\lambda^{3/2}$. For the second term we use the global propagation of §3.3 for $F$, which allows one additional slot at any position.

For the integral, first use the divergence and write it as coefficients $c_i$ times $A_V^\dagger A_U e^{u\tau}F$ near each $i$, with $|V|=1+|U|\ge2$. One has $\|c\|_1\le C\langle u\rangle^{-1/2}$ and $\|c\|_2\le C\langle u\rangle^{-5/4}$. The outermost $e^{(s-u)\tau}$ is not applied at first. In the expansion of the square, if the distance between the two centers is bounded, the global bound $\lambda^{3(k+1)/2}$ is used on both sides, and the sum of the coefficients is at most $C\|c\|_2^2$. The remaining terms have no contraction, and crossing to the other side adds at least two more annihilation operators on each side. Hence the norm is at most
$$
C\left[\langle u\rangle^{-5/4}\lambda^{3(k+1)/2}
+\langle u\rangle^{-1/2}\lambda^{3(k+3)/2}\right].
$$
Its integral over $[0,Ct_*]$ suffices. If an arbitrary fixed set of slots located far from $x,Z$ is added first, then after truncating the tails it can be commuted past all the creation operators. For the first term of $G$ we use the far bound of (8), and the second term is again handled by global propagation. The same computation in the integral also holds for far slot sets, with an extra $\lambda^{3/2}$ per slot. Finally, the far propagation of §3.3 preserves this bound, so the outermost exponential can be added.

### 4.3  Short-time expansion of annihilation operators

Let $K_0=\lambda^{1-\delta}$ and $s_0=\lambda^{-2+3\delta}$, let $\chi_0$ be a smooth real even cutoff equal to one for $|p|\le K_0$ and zero for $|p|\ge2K_0$, and let $a^0=\chi_0 a$. Let
$$
B_{s,X}=\prod_{i\in X}(e^{sL_1}a^0)_{x_i}
$$
be the ordinary product, even when different slots are at the same site. For $k=|X|=1,2$ and $0\le s\le s_0$ one has
$$
e^{s\tau} A_X=B_{s,X}+
\int_0^{t_*}\sum_{Y,ij,z}
(\partial_{ij}P_u^k)(X,Y)c_{Yijz}
(P_{u+s}^1 a^\dagger)_z A_{Y+j}\,du+E_{s,X},
\qquad
\partial_c^q E_{s,X}=O_{\rm far,*}(\lambda^{3k/2+2+q}),\quad q=0,1 .
\tag{12}
$$
Here $\partial_{ij}$ is the endpoint configuration edge difference, each undirected edge is taken once, and $i\in Y,\ j\sim i,\ j\notin Y$. The site $z$ is one of the two end sites, $c_{Yijz}$ is the actual coefficient of (3) when $|U|=1$ is retained in the triangular expansion of §3.1, and its sign depends on the orientation. The orientation can be chosen along the positive spatial direction so as to preserve translation equivariance. $\partial_c$ is the difference under a simultaneous translation of all starting points by one step.

Proof. Take $t=t_*$ in (6) and then apply $e^{s\tau}$. In the integral, the terms with $|U|\ge2$ are controlled directly by (1) and far propagation. The terms with $|U|=1$ have the multiplicities $V=Y+j$, and (11) is used for one replacement. The errors of the two together are at most
$$
C_*\lambda^{3(k+2)/2}\int_0^{t_*}\langle u\rangle^{-(1+q)/2}du
\lesssim_*\lambda^{3k/2+2+q}.
$$
Here we use the joint row sum bound for the difference under translation of all starting points and the endpoint difference.

For the first term of (6), first replace $A_Y$ at legal endpoints by the ordinary product. The difference occurs only when two slots are at the same site, and §3.1 gives row mass $O(\langle t_*\rangle^{-3/2})$, which is enough even for $q=1$. Next, by the kernel bound for $E_t$ in §3.1 and its translation difference, the repulsive kernel is replaced by the independent kernel at cost $C\lambda^{3k/2}\langle t_*\rangle^{-1-q/2}$. The part of the one-body kernel above $K_0$ is smaller than any power, because $t_*K_0^2=\lambda^{-\delta}$ and multiplier derivatives of any fixed order add only a polynomial cost. The first term has now become
$$
F(t_*+s),\qquad
F(v)=e^{v\tau}\prod_{i\in X}(e^{(s-v)L_1}a^0)_{x_i}.
$$
$F(0)=B_{s,X}$. Differentiate for $0\le v\le t_*+s$. The $L_1$ terms of the legs cancel by (3), and what remains replaces one leg at a time by $-D$, still summed against the smooth kernel of that leg. Each kernel row has bounded absolute sum, supremum $O(K_0^3)$ and $\ell^2$ norm $O(K_0^{3/2})$, and each difference gives the corresponding additional power of $K_0$. This follows from $s_0K_0^2\le1$, integration by parts on the multiplier, and the convolution contraction in the positive heat time range. The divergence in $D$ provides $K_0$ on its own leg, and when the difference under translation of all points falls on any leg kernel by the product difference rule, it gives a further $K_0^q$.

We now estimate the vector inside $e^{v\tau}$ in the derivative. Put the creation operators on the left. If $D$ contains $m\ge2$ creation operators, the uncontracted part has $k+m$ annihilation operators, so (1) gives $C K_0^{1+q}\lambda^{3(k+2)/2}$. If $m=1$ and there is no contraction, fix the summation positions of the other legs. Expand the square according to the site of $D$: the part at bounded distance uses the $\ell^2$ norm of the kernel of its own leg, and the far part has one more annihilation operator from crossing sides. The bound is therefore
$$
C K_0^{1+q}\lambda^{3(k+1)/2}(K_0^{3/2}+\lambda^{3/2}).
$$
If a contraction occurs, the only possibility is that $k=2$ and the other leg meets one of the creation operators of $D$, in which case the supremum of the kernel of the other leg provides $K_0^3$. The contraction removes one pair, leaving $m-1$ creation operators and $k+m-1\ge k$ annihilation operators. Here the diagonal factors sandwiched between the creation and annihilation operators are controlled only by their operator norms. Hence the cost is at most $C K_0^{1+q+3}\lambda^{3k/2}$. All three bounds are $O_*(\lambda^{3k/2+4+q})$. All kernels can be truncated to a neighborhood of the source points of radius a fixed multiple of $\lambda^{-1-\delta}$, since $v\le Ct_*$ and the frequency cutoff is smooth. The same estimate is made with arbitrary additional far annihilation operators, and the far propagation of §3.3 is applied to restore $e^{v\tau}$. The time integral costs at most $C\lambda^{-2}$, which proves (12).

The same differentiation method applies to any smaller cutoff scale $K\le C K_0$, provided that the inverse heat time multiplied by $K^2$ is bounded and the positive heat time is at most $Ct_*$. If the far conclusion is needed, one must also ensure that the kernels can be truncated within the prescribed far scale. For example, $K=\lambda^{1-0.6\delta}$ satisfies this condition. Each additional difference falling on a leg gives one more factor $K$ in the above bounds.

## 5  Current packets and KMS integration by parts

Let $e$ be a positive coordinate vector, $\nabla a_x=a_{x+e}-a_x$, $j_x=n_{x+e}a_x-n_xa_{x+e}$, and $j(f)=\sum_x f(x)j_x$. Take a packet $f=f_r$ of scale $r\le C K_0$ with frequency support in $|p|\le Cr$. Below, sums over finitely many directions with a different packet in each are allowed, and the squared norm and the vacuum term are taken for the total sum. All estimates are uniform in the packet centers. Let
$$
 B_0(y,z)=a^0_y a^0_z,\quad b_{s,x}=\nabla(e^{sL_1}a^0)_x,
 \quad C_{s,x}=(P_s^2 A)_{x,x+e},
$$
$$
 J_s(f)=l\sum_x f(x)b_{s,x}^\dagger(P_s^2 B_0)_{x,x+e},
 \qquad V_s(f)=l\sum_x \overline{f(x)}C_{s,x}^\dagger b_{s,x}.
$$
Here $b_{s,x}$ is a field, to be distinguished from the Bose function $b_p$. Real even cutoffs are used. Let $C_f$ satisfy $\operatorname{supp}\widehat f\subset\{|p|\le C_f K_0\}$. When $J_0$ is used to approximate $j$, the real even cutoff of the first leg alone is enlarged so as to be identically one on $|p|\le(C_f+5)K_0$, which covers the sum of the frequencies of the outer packet and the two annihilation legs. In $V_s$ the cutoff is never enlarged. Define
$$
 Q_s=l^2\sum_{x,x'} \overline{f(x)}f(x')
 \omega_{\rm vac}(C_{s,x'} C_{s,x}^\dagger)
 \omega(b_{s,x'}^\dagger b_{s,x}),
 \qquad E_s=r^{3/2}\lambda^3(\langle s\rangle^{-1/2}+\lambda).
$$
Here $\omega_{\rm vac}$ is the all-up spin state. For $0\le s\le s_0$ we have to prove
$$
 \|j(f)\|+\|J_s(f)\|\lesssim_* A(r),
 \quad A(r)=\lambda^{15/2}+\lambda^{9/2}r+\lambda^4r^{3/2}, \tag{13}
$$
$$
 \big|\|e^{s\tau}j(f)^\dagger\|^2-Q_s\big|
 \lesssim_* A(r)^2+r^3\lambda^8+E_s^2+
 (\lambda^{15/2}+E_s)\sqrt{Q_s}. \tag{14}
$$
We first derive one KMS estimate from rough versions of (13) and (14), and then substitute it back to improve these bounds.

### 5.1  Multiplication cost of smooth fields

Let $v=F\Omega$, where $F$ is a sum of local monomials with a uniformly bounded number of factors, with no restriction on the distances between the sites of the factors, with absolute coefficient sum $\le\lambda^{-D}$, each monomial containing a bounded number of $a_z,a_z^\dagger,n_z$. Suppose $\|v\|\lesssim_* B$ and $B\ge\lambda^{D'}$, with $D,D'$ fixed. If $h$ satisfies, with an arbitrary center $z_0$,
$$
 |h(z)|\lesssim_{N,*} k^3(1+k|z-z_0|)^{-N},\qquad 0<k\le C K_0,
$$
then, whether $a^\#(h)$ is taken to be annihilation or creation,
$$
 \|a^\#(h)v\|\lesssim_* \lambda^{3/2} B .
$$
Only a sufficiently large fixed $N$ is needed. For the lattice ball $D_R$ of radius $R\ge1$ write $N_R=\sum_{z\in D_R}n_z$. Expanding ordinary moments into falling factorial moments by (1) gives $\|(1+N_R)^j\Omega\|\le C_j(1+\lambda^3R^3)^j$. Moving each monomial past $N_R$ only produces a shift by a bounded integer, so the same bound holds for $v$ with an additional factor $\lambda^{-D}$. Interpolating by spectral Hölder between orders zero and $j$ and taking $j>(D+D'+1)/\delta$, we get
$$
 \|(1+N_R)^{1/2}v\|\lesssim_* (1+\lambda^3R^3)^{1/2}B .
$$
For $h$ truncated to the ball, $\|a(h)v\|^2\le C\|h\|_2^2\langle v,N_Rv\rangle$, by $a_z^\dagger a_z\le C n_z$. A creation operator adds at most $C\|h\|_2^2\|v\|^2$, using $[a_z,a_w^\dagger]=\delta_{zw}(1/l-2n_z/l^2)$. Summing over the dyadic shells $R=2^j/k$ gives the cost $C_*(k^{3/2}+\lambda^{3/2})$. This method applies to a fixed number of successive actions, also with arbitrary bounded spin monomials at fixed sites inserted in between. It is only necessary to carry along an explicit polynomial lower bound as the scale of the estimate; the vector itself need not have a lower bound on its norm.


### 5.2  Reductions on the two sides

**Annihilation side.** Normal ordering gives $j_x=l(\nabla a_x)^\dagger A_{x,x+e}$ plus local terms with $m\ge2$ creation operators and $m+1$ annihilation operators. The latter are estimated by (9) as $O_*(\lambda^{15/2}+\lambda^{9/2}r^{3/2})$. For the main term take $k=2,s=0$ in (12). In the integral and in the error term, move the creation operator difference onto $f$ and onto the starting points of the whole pair, which gives $r$ and $\partial_c$ respectively. The total row sum of the integral kernel is therefore at most
$$
 C\int_0^{t_*}(r\langle u\rangle^{-1/2}+\langle u\rangle^{-1})du\lesssim_*1 .
$$
The new terms have two creation operators and three annihilation operators, and (9) gives the same bound. When the two creation operators are at the same site they can be merged into $A^\dagger$ times a bounded constant, which is zero if the capacity is exceeded. After differencing, the $E_{0,X}$ part has far bound $\lesssim_*\lambda^6$, and multiplying by one creation operator by means of (9) is also sufficient. In the retained low-frequency term, because of the supports of $f$ and of the two annihilation legs, the enlarged cutoff can be inserted on the creation leg, and we obtain
$$
 \|j(f)-J_0(f)\|\lesssim_*\lambda^{15/2}+\lambda^{9/2}r^{3/2}.
$$
The identity for inserting the cutoff can be checked for each fixed choice of the two annihilation sites by summing over $x$; the remaining coefficient as a function of the creation site is a product of three band-limited functions.

**Creation side.** We prove
$$
 \|e^{s\tau}j(f)^\dagger-V_s(f)\|\lesssim_*\lambda^{15/2}+E_s .\tag{15}
$$
We first estimate translated clusters $A_{X+x}^\dagger F_x$ with $m\ge3$ creation operators, where $F_x$ satisfies the global bound $\|A_Z F_x\|\lesssim_* B\lambda^{3|Z|/2}$, including $Z=\varnothing$, and can be propagated for short times. All displacements that occur are truncated to a fixed multiple of $\lambda^{-1-\delta}$, and the remaining tails are negligible to any power. Propagate the packet superposition for time $v$ using (10). The first term is controlled by (9) as
$$
 C_*B\big[\lambda^{3m/2}+r^{3/2}\langle v\rangle^{-3(m-1)/4}\big].
$$
In the integral, perform one summation by parts of the divergence at $w$. The new terms contain the original $m$ slots, and at least one creation operator and one annihilation operator are added. By §4.1, the kernel parameters can be taken as $L\lesssim\langle w\rangle^{-1/2}$ and $H\lesssim_*\langle w\rangle^{-3(m-1)/2}$. Using first the short-time spectral bound for the outermost propagation and (9) for the inside, the integral part is at most
$$
 C_* B\lambda^{3/2}\int_0^v
 \big[\lambda^{3(m+1)/2}\langle w\rangle^{-1/2}
 +r^{3/2}\langle w\rangle^{-1/4-3(m-1)/4}\big]\,dw.
$$
Hence the total is at most $C_* B[\lambda^{9/2}+r^{3/2}(\langle v\rangle^{-3/2}+\lambda^{3/2})]$. Here $m\ge3$ makes the second integral uniformly bounded. For the higher normal-ordered terms in $j^\dagger$ we can take $B=\lambda^{3(m-1)/2}$ and $v=s$, which is within (15).

For the main term $l A_{x,x+e}^\dagger\nabla a_x$ use (10), and retain the superposition of the first terms
$$
 U_s=l\sum_x\overline{f(x)}C_{s,x}^\dagger e^{s\tau}\nabla a_x .
$$
In the integral at $u$, after using the divergence, the kernel row sum is $\lesssim\langle u\rangle^{-1/2}$. Fix the relative displacement of this step. The new terms have $m\ge3$ creation operators, and the incoming vector is $A_W e^{u\tau}\nabla a_x$ with $|W|=m-2$. By (7), in the previous paragraph we can take
$$
 v=s-u,\qquad B=\lambda^{3(m-1)/2}(\lambda+\langle u\rangle^{-3/4}).
$$
The integral of $w(u)=\langle u\rangle^{-1/2}(\lambda+\langle u\rangle^{-3/4})$ over $[0,s_0]$ is bounded, and its convolution with $\langle s-u\rangle^{-3/2}$ is at most $C\langle s\rangle^{-1/2}$, as is seen by separating $u\le s/2$ from the rest. Thus this part is also within (15).

In $U_s$ apply to the last leg the one-body starting point difference of (12). The far bound of the difference term of $E_{s,X}$ is $\lambda^{9/2}$, and multiplying by the two creation operators of $P_s^2$ costs, by (9), at most $C_*\lambda^{9/2}(\lambda^3+r^{3/2}\langle s\rangle^{-3/4})$. The kernel of the integral term has row sum $C\langle u\rangle^{-1}$ because of the double difference, and the first two of the three creation operators still retain $P_s^2$, so $H\lesssim_*\langle u\rangle^{-1}\langle s\rangle^{-3/2}$. By (9) this is estimated as
$$
 C_*\lambda^3(\lambda^{9/2}+r^{3/2}\langle s\rangle^{-3/4})
 \int_0^{t_*}\langle u\rangle^{-1}du .
$$
What remains is exactly $V_s$, which proves (15).

In the reverse direction, apply the two-body form of (12) to $V_s^\dagger$ to obtain
$$
 \|V_s^\dagger-J_s\|\lesssim_*\lambda^{15/2}+\lambda^{9/2} r^{3/2}
$$
(here the non-enlarged version of $J_0$ is used also at $s=0$). Indeed, the coefficient row sum of $b_{s,x}^\dagger$ is $\lesssim_* \lambda$, because $s K_0^2\le1$. It compensates $\int_0^{t_*}\langle u\rangle^{-1/2}du\le C\lambda^{-1}$ from the integral, and then (9) is used with two creation and three annihilation operators. The far bound $\lambda^5$ of the error $E_{0,Y}$ is likewise multiplied by this derivative and then estimated with one creation operator.

### 5.3  Double contraction and rough bounds

One has
$$
 \|V_s\|^2-\|V_s^\dagger\|^2=Q_s+O_*(r^3\lambda^8),
 \qquad 0\le Q_s\lesssim_* r^3\lambda^5\langle s\rangle^{-3/2}. \tag{16}
$$
Term by term we use
$$
 [b'^\dagger C',C^\dagger b]
 =b'^\dagger[C',C^\dagger]b-C^\dagger[b,b'^\dagger]C'.
$$
Fix the displacements of the two copies of the endpoints of $P_s^2$ relative to their starting points, and the displacements of the two gradient legs. In the first term, arrange $A_{Y'} A_Y^\dagger$ by the single-site formula in the proof of (9). $[A_{Y'},A_Y^\dagger]$ is zero when the two groups of sites are disjoint. After the vacuum expectation is subtracted, the remainder consists of bounded coefficients times at least one normal-ordered pair of creation and annihilation operators with bounded diagonal factors in between. The reason is that a diagonal term with no remaining legs, if it vanishes in the all-up state, can be expanded in falling factorial polynomials site by site, each nonzero monomial contains at least one $n_z$, and the normal-ordered expansion of §3 is then used. After multiplication by $b'^\dagger,b$ there are at least two legs on each side, and the expectation at fixed sites is bounded by $C\lambda^6$ by (1). In the second term the diagonal factor of $[b,b'^\dagger]$ at a fixed site is bounded, and the $C$ on the two sides also give $C\lambda^6$. After the above displacements are fixed, each same-site condition uniquely determines $x-x^\prime$, and this difference need not be bounded. Summing first over the two starting points and then over the absolute row sums of the displacement kernels, the cost of the two copies of $f$ is at most $\|f\|_1\|f\|_\infty\lesssim r^3$, and the product of the row sums of the two gradient coefficients is $\lesssim_*\lambda^2$. This gives the error in the first formula.

The vacuum expectation requires the two multisets of endpoint sites to coincide completely. Once the endpoints of one copy are fixed, summing the other copy over translations gives, by §4.1, an additional $\langle s\rangle^{-3/2}$, and by (1) the pairing of the two gradient fields is at most $C_*\lambda^5$. Nonnegativity holds because $Q_s$ is the squared modulus of a superposition of tensor products of the vacuum two-creation vector and the actual gradient vector. If several directions are present, positivity is used for the total sum, and the absolute values of the cross terms still have the same upper bound. The sum of the vector errors of (15) over the directions, together with the present commutator expansion for the total sum, gives the mixed-direction version of (14).

By the three smooth legs of §5.1 and the single gradient, $\|J_s\|\lesssim_*\lambda^{11/2}$, including the version with enlarged cutoff. By the reductions on the two sides and (16), if $A_*$ is simultaneously an upper bound for all versions of $\|J_s\|$ and for $\lambda^{15/2}+\lambda^{9/2}r^{3/2}$, then (13) and (14) hold for $A_*$, starred losses being allowed. Indeed
$$
 \|V_s\|\le\sqrt{Q_s}+C_*(A_*+\lambda^4 r^{3/2})
$$
and after (15) is multiplied by this bound, the cross terms not containing $\sqrt{Q_s}$ are handled by a sum of squares. For now we take $A_*=\lambda^{11/2}$.

### 5.4  One KMS integration by parts

If $g$ is a smooth packet of scale $K\le C K_0$ with frequency support in $|p|\asymp K$, then
$$
 \omega(Xa(g))=\omega([a(bg),X])
 +O_*\left((\|X\|+\|X^\dagger\|)\lambda^{11/2}/K\right). \tag{17}
$$
Here $bg$ denotes Fourier multiplication by $b_p$. Taking complex conjugates gives the version for a leftmost creation operator. The proof uses the joint spectrum of the energy $t$ and the translation momentum $p$. The KMS relation between the two ends writes $\omega(a(bg)X)$ as the integral of $e^{\beta t}$ against the cross spectrum of $X^\dagger$ and $a(bg)$. Hence the remainder equals the integral of the following multiplier against the cross spectrum of $X^\dagger$ and $D(g)$, where $D=(\epsilon_p-t)a$ by (3),
$$
 F(p,t)=\frac{e^{\beta\epsilon_p}-e^{\beta t}}{(e^{\beta\epsilon_p}-1)(\epsilon_p-t)} .
$$
On $t=\epsilon_p$ the weight $1+b_p-b_p e^{\beta t}$ of the original cross spectrum is zero. Therefore no contribution on this set is lost in passing to $D(g)$, and the difference quotient takes its value by continuous extension. All the exponentials above can be understood in the sense of quadratic forms, first cutting off the spectrum and then removing the cutoff, with the norm of $e^{\beta\tau/2}$ controlled by the adjoint vector.

Write $x=\beta\epsilon_p,y=\beta t$. For $y\le0$ the difference quotient of the exponential increases with $y$, so $0\le F\le1/\epsilon_p$. For $y\ge0$, $e^{-y}F$ decreases with $y$ (that is, it is monotone nonincreasing in $y$), and it is also at most $1/\epsilon_p$. For $y>2(x+1)$ one has $e^{-y}F\le 2\beta/[(e^x-1)y]\le2/(\epsilon_p y)$. Combined with $x\lesssim\lambda^{-2\delta}$, this gives $e^{-y}F\lesssim_* K^{-2}/(1+y)$. For the positive part put $e^{\beta\tau/2}$ on each of the two vectors, and use adjoint reflection and Cauchy. Since $s_0/\beta=\lambda^{3\delta}\le1$, one has
$$
 (1+\beta t)^{-1}\le C s_0^{-1}\int_0^{s_0}e^{-ut}du\qquad (t\ge0),
$$
and the absolute value of the complete remainder is at most
$$
 C_* K^{-2}\left[
 \|X^\dagger\|\ \|D(g)\|
 +\|X\|s_0^{-1}\int_0^{s_0}\|e^{u\tau}D(g)^\dagger\|du\right].
$$
Here the positive spectral projection is first applied on the $D(g)$ side. By KMS spectral reflection,
$$
 \|1_{\tau\ge0}e^{(\beta/2-u)\tau}D(g)\|
 =\|1_{\tau\le0}e^{u\tau}D(g)^\dagger\|
 \le \|e^{u\tau}D(g)^\dagger\|.
$$
Applying the triangle inequality to the time integral gives the norm average above. The whole estimate uses the joint spectrum directly, and there is no need to take pointwise values of the cross spectrum momentum by momentum.

$D(g)$ is a finite sum of $j(f_K)$ multiplied by $K$, and after $K$ is extracted from the divergence the seminorms of the packets are still bounded. The rough versions of (13)–(16) and
$$
 s_0^{-1}\int_0^{s_0}\sqrt{Q_u}\,du
 \lesssim_* K^{3/2}\lambda^{5/2}s_0^{-3/4}
 \lesssim_* K^{3/2}\lambda^4
$$
give (17). In particular, once (13) is proved, the same argument allows $\lambda^{11/2}$ in (17) to be replaced by $A(K)+\lambda^4K^{3/2}$, which also implies (22), needed later.

### 5.5  Improvement for the cubic packet

Below we fix $s$ and the choice of cutoff in $J=J_s(f)$, and write
$$
 B=\|J\|+\lambda^{15/2}+\lambda^4r^{3/2}.
$$
We first explain a summation fact needed for same-site conditions. For two independently translated smooth legs, fix the heat propagation displacements relative to their respective starting points, and let the normalized leg kernels be $h(z-x),h'(z-x')$, each with bounded absolute sum. If the first leg has scale $K$, then
$$
 \sum_{x,x',z}|f(x) f(x') h(z-x) h'(z-x')|
 \lesssim_*\min(K,r)^3 .
$$
On the one hand one uses $\|h\|_\infty$, and on the other hand one sums first over $x$ using $\|f\|_\infty\|h\|_1$. The displacements do not change the upper bound. For an additional outer leg without a summation over $f(x)$, the $r^3$ of the other packet can still be used. The same-site factor given by one commutator is the bounded $1/l-2n_z/l^2$. After this position is fixed, the remaining smooth legs, in any order, can be applied one by one as in §5.1 without further commutation, so each still gives $\lambda^{3/2}$. In this argument the row sum factors of all gradients are extracted first.

In $\omega([J,J^\dagger])$ use the product rule for commutators. Each term has one same-site condition and four remaining legs, and the two gradients each give $K_0$, so $|\|J^\dagger\|^2-\|J\|^2|\lesssim_* r^3\lambda^8$. Here both annihilation legs of $J_s$ are band-limited to $2K_0$, and in a double contraction the second same-site condition can also use the supremum $O(K_0^3)$ of a smooth kernel. In (16), by contrast, the two-creation part of $V_s$ comes from $P_s^2 A^\dagger$ without frequency cutoff, so $Q_s$ must be retained separately. If $F,G$ are arbitrary normalized smooth legs, both of scale at most $C K_0$, then
$$
 \|J^\dagger FG\|+\|(J^\dagger FG)^\dagger\|\lesssim_*\lambda^3 B .
$$
Indeed, for $FGJ^\dagger$ and $G^\dagger F^\dagger J$ use §5.1 directly. Each term of the commutator $[J^\dagger,F]G+F[J^\dagger,G]$ has one same-site condition, three remaining smooth legs and one gradient, so its norm is $\lesssim_* r^3\lambda^{11/2}\lesssim_*\lambda^3 B$, where the last step uses $r\lesssim_*\lambda$.

In $\omega(J^\dagger J)$ decompose only the $J$ on the right. Make a smooth dyadic decomposition according to the largest frequency of the three legs, each piece having scale $K\le C K_0$. Specifically, take the product of three copies of a real even low-pass multiplier, subtract its value at $K/2$ from that at $K$, and telescope over the three factors leg by leg. Each term designates a difference leg lying in the annulus, and the remaining legs lie in $|p|\le C K$. The initial largest low-pass covers all supports, and the last block with $K<\lambda^{10}$ has norm $O_*(\lambda^{29/2})$ by §5.1 and the gradient row sum $O(\lambda^{10})$. Before the decomposition, the two legs in the final state of the heat kernel are put in uniformly random order, so that the inversion symmetry about the midpoint of the edge is retained. After the displacements of the endpoints of the two legs are fixed, the legs are each independently smooth, the gradient yields $K$, and the remaining normalized packets are uniformly bounded at scale $K$. This uses $s_0 K_0^2\le1$ and integration by parts on the multiplier. When the designated annulus leg is multiplied by $b_p$, a further $C_*\lambda^2/K^2$ is extracted, because the $x\partial_x$ derivatives of $x/(e^x-1)$ of any fixed order are bounded on $x\ge0$. Later, in moving past $J^\dagger$, unweighted terms also occur, and since $K\le CK_0$ their coefficient satisfies $1\lesssim_*\lambda^2/K^2$.

If the designated leg is an annihilation operator, move it to the far right among the two annihilation operators on the right-hand side. If it is a creation operator, first move it past $J^\dagger$ to the far left, retaining the commutators. For the extreme leg use (17) or its conjugate, the remaining factors being in each case $X=J^\dagger FG$. This formula is used term by term for fixed centers and heat propagation displacements. For the errors, absolute sums can be taken according to $\|f\|_1$ and the total mass of the displacements, whereas the constant main term of an inner contraction must keep its sign and is first summed over displacements and centers. The KMS error of each piece is therefore at most
$$
 C_* K\cdot \lambda^{11/2} K^{-1}\lambda^3 B=C_*\lambda^{17/2}B .
$$
The main commutators are estimated in the following three classes, where the unweighted commutators produced by moving past $J^\dagger$ are included in the first class.

**Crossing to the cubic expression on the left.** The designated leg is at the same site as a leg on the left. By the summation fact at the beginning of this subsection, the remaining four legs cost $\lambda^6$, and the two gradients give only $K$ and $K_0$ respectively, so each piece is at most
$$
 C_*\min(K,r)^3\,\lambda^6\,K K_0\,\frac{\lambda^2}{K^2}
 \lesssim_* \lambda^9\frac{\min(K,r)^3}{K}
 \le \lambda^9 r^2\, C_* .
$$
This includes the $n_z$ in the diagonal factor. For $K<r$ we use $K^3$ and for $K\ge r$ we use $r^3$, and nowhere is it necessary to improve the gradient on the left to $K$.

**Spin part of the inner contraction on the right.** This occurs between the designated leg and a leg of the opposite type on the same right-hand side, leaving one annihilation leg. After $K$ and the weight factor are extracted, the product of the coefficients of the two contracted legs at the same site $z$ has absolute sum $\lesssim_*K^3$ and supremum $\lesssim_*K^6$. Extract a further $K^3$ and denote the remaining coefficient by $H(z)$. For any fixed remaining site $y$,
$$
 \left\|\sum_z H(z)n_z a_y\right\|^2
 \lesssim \sum_{z,z'} |H(z)H(z')|
    \big(\lambda^9+{\bf1}_{z=z'}\lambda^6\big)
 \lesssim_*\lambda^9 .
$$
Indeed, for $\omega(a_y^\dagger n_z n_{z'}a_y)$ with $z\ne z'$, (1) is used with three slots, and in the coincident case with two slots and three slots. If $y=z$, then $n_z$ acts after the annihilation and automatically takes the value $n_y-1$, so the same holds. In the reverse order $a_y n_z$ the additional commutator costs $|H(y)|\|a_y\|\lesssim_*K^3\lambda^{3/2}$, which also suffices. Summing the remaining leg by its row sum and then using Cauchy for $J^\dagger$, the cost of each piece is
$$
 C_* B\,\lambda^{9/2}\,K^3 K\,\lambda^2/K^2
 \lesssim_* \lambda^{17/2}B .
$$

**Constant part of the inner contraction on the right.** Here one must first average over the heat propagation displacements. Fix the starting point $x=0$ and denote by $L(y)$ the total coefficient of the remaining leg, including the gradient and the weight but not $f$. Under the inversion $y\mapsto e-y$, the distribution of the two-particle heat kernel started from the unordered edge is invariant, the two endpoints are put in uniformly random order, and the multipliers of all pieces and weights are even. The gradient is an odd kernel about the midpoint of this edge, and the same-site condition is preserved under the inversion, so $L(e-y)=-L(y)$. In particular $\sum_y L(y)=0$. Exactly one of the two contracted legs is the gradient leg, so
$$
 \sum_y |L(y)|\lesssim_* K^3 K\,\lambda^2/K^2,\qquad
 \sum_y |y|\,|L(y)|\lesssim_* K^3\,\lambda^2/K^2 .
$$
The second formula uses the first moment $O_*(K^{-1})$ of the kernel of the remaining leg relative to its endpoint, the first moment $O(1+\sqrt{s})$ of the distance from the heat propagation endpoint to the origin (by the single-label second moment), and $K\sqrt{s}\lesssim1$. The bound for the absolute sum of the two contracted legs is uniform in each heat displacement, so no conditional moments are needed here. Using the zero sum to cancel the constant term of $f$, together with $\|\nabla f\|_1\lesssim r$,
$$
 \|f*L\|_1\le C r \sum_y |y|\,|L(y)|\lesssim_*\lambda^3 r .
$$
For the last leg we use the fixed-site norm $O(\lambda^{3/2})$, so the cost of each piece is $\lesssim_* \lambda^{9/2}r B$.

The directions can be treated independently in proving (13) and then added. For (14), the vector remainders of (15) and the commutator computation of (16) should be applied to the total sum, and the cross pairings between directions retained. The number of dyadic pieces is $O(1+|\log\lambda|)$, and after absorbing it we get
$$
 B^2\lesssim_* A(r)^2+A(r)B .
$$
The quadratic inequality gives $B\lesssim_* A(r)$, and substituting back into §§5.2–5.4 yields (13)–(17) and the improvement stated there. Throughout, the starred power losses pass only through a fixed number of multiplications and square roots, and the summation over pieces involves no repeated iteration by scale.

## 6  The low-momentum part of the one-body spectrum

### 6.1  Notation and inputs

Write $l=2S,\ T=\lambda^2,\ \beta=1/T$, let $dp$ be the normalized Haar measure of the three-dimensional torus, and set
$$
 \epsilon_p=l\sum_i(1-\cos p_i),\quad b_p=(e^{\beta\epsilon_p}-1)^{-1},
 \quad d_p=\beta b_p(1+b_p),\quad
 \rho=\int b_p\,dp,\quad I=\int (1-\cos p_1)b_p\,dp .
$$
We use $\|\,\cdot\,\|$ for the vector norm under the zero-field KMS state $\omega$, which is invariant under translations and the cubic group, and $\tau=[\,\cdot\,,H]$. Let $a_x=S_x^+/l,\ n_x=S-S_x^z$, and define $A_X=\prod_x (S_x^+)^{m_x}/(l)_{m_x}$ for legal slot sets, where $m_x$ is the number of slots at the lattice site $x$. For $\delta>0$ sufficiently small let
$$
 K_0=\lambda^{1-\delta},\quad r_0=\lambda^{3.1},\quad
 t_*=\lambda^{-2+\delta},\quad s_1=\lambda^{-2+1.5\delta},\quad
 s_0=\lambda^{-2+3\delta}.
$$
The symbol $\lesssim_*$ allows only logarithms to a fixed power and $\lambda^{-C\delta}$, where all $C$ can be chosen independently of the small $\delta$. Conclusions without a star do not carry these losses. In integrals, $|p|$ denotes the torus distance to zero.

The upstream inputs needed are the following.

1. The equal-time factorial moments (1) of any fixed order, and the static bound (2) for nonnegative $\ell^1$ packets. If only the finite-support version of the latter is known, one can truncate and pass to the limit, with control by $\epsilon^{-1}\in L^1$.
2. The equations of motion (3) and (6), the short-time truncation of the high positive spectrum $\|e^{v\tau}F\|\le 2\|F\|+O(\lambda^M)$ (total time $\le C t_*$, $M$ arbitrary but given), and the bound given by (4),
$$
 \|A_W e^{v\tau}A_Z\|\le C\lambda^{1.5(|W|+|Z|)} .
$$
Here only $|Z|\le 2$ is needed, and $W$ has any required fixed size and may intersect $Z$. We use the one-body and two-body gradient row sums and the neighbor-collision bound of §3, as well as the mixed gradient formula for the two-body defect, which is restated below.
3. For smooth packets $f_r$ with $c r_0\le r\le C K_0$, take over finitely many directions the sum $J=\sum_i j_i(f_{r,i})$ of the currents $j_i(x)=n_{x+e_i}a_x-n_xa_{x+e_i}$. Each packet is the inverse transform of a smooth multiplier of scale $r$ with compact frequency support, and may be translated. The following form of (13)–(16) is needed, where for mixed directions the vacuum quadratic form of the same sum is used.
$$
\begin{aligned}
 A(r)&=\lambda^{7.5}+\lambda^{4.5}r+\lambda^4r^{1.5},
 &E_s&=r^{1.5}\lambda^3((1+s)^{-1/2}+\lambda),\\
 \|J\|&\lesssim_* A(r),
 &0\le Q_s&\lesssim_* r^3\lambda^5(1+s)^{-3/2},\\
 \left|\|e^{s\tau}J^\dagger\|^2-Q_s\right|
 &\lesssim_* A(r)^2+r^3\lambda^8+E_s^2+
 (E_s+\lambda^{7.5})\sqrt{Q_s},
 &&0\le s\le s_0 .
\end{aligned}
$$
$Q_s$ is the part of the squared norm of $\sum_{x,i} l\overline{f_{r,i}(x)}(P_s^2 A^\dagger)_{x,x+e_i}\nabla_i(e^{sL_1}a^0)_x$ in which the two creation operators are fully vacuum contracted and the remaining two legs take the actual covariance. Here $P_s^k=e^{-sL_k}$, and $a^0$ is cut off to $2K_0$ and is the identity within $K_0$. The rough bound for $Q_s$ uses only $\mu(\mathbb T^3)=O(\lambda^3)$, the two gradients supplied by the cutoff, and the upper bound for the heat kernel of the relative position, and therefore does not need the total variation estimate below.

### 6.2  The remainder measure and the very soft region

Let $\nu(dp,dt)$ denote the joint spectrum of $a_0$ for momentum and $\tau$, whose momentum marginal is $\mu$. By KMS, the spectrum of the adjoint vector after reflection of both variables is $e^{\beta t}\nu$. By (3), the spectrum of $D_0=(L_1 a)_0-\tau a_0$ is $\nu_D=(\epsilon_p-t)^2\nu$. Write $\bar n=\omega(n_0)$ and $M=(1-2\bar n/l)/l$. The spectra of the two commutators are respectively
$$
 \int_t(e^{\beta t}-1)\nu=M\,dp,\qquad
 \int_t(\epsilon_p-t)(e^{\beta t}-1)\nu=K(p)\,dp,
$$
$$
 K(p)=\frac{2\epsilon_p}{l}
 \left[\frac{\bar n}l-\omega(a_e^\dagger a_0)-\frac{2}{l^2}\omega(n_e n_0)\right] .
$$
Indeed, $[a,a^\dagger]=1/l-2n/l^2$ and $[n,a^\dagger]=a^\dagger$. Each edge $0,e$ contributes the bracket in $[D_0,a_0^\dagger]$ and its negative in $[D_e,a_0^\dagger]$, and other starting points do not contribute. By (1), $|K|\le C\lambda^3\epsilon$.

After the contributions of the two commutators are subtracted, the remainder measure
$$
 \sigma=\mu-(Mb_p+d_p K(p))\,dp
$$
is nonnegative. At the origin it retains the atom of $\mu$, and the rest is exactly
$$
 \sigma(dp)=\int_t R(p,t)\nu_D(dp,dt),\qquad
 R(p,t)=\frac{1-(e^{\beta t}-1)[b_p+d_p(\epsilon_p-t)]}{(\epsilon_p-t)^2} .
 \tag{18}
$$
At $t=\epsilon_p>0$ the continuous value is taken. On the positive half-axis one uses the convexity of $b$ in the energy and the tangent lower bound, and on the negative half-axis the numerator is checked directly.

For $0<r\le\lambda$, take $\|f\|_1=1,\ f\ge0$, such that $|\widehat f|\ge c$ on $|p|\le r$ and the support lies in $|p|\le Cr$. One can take the squared modulus of the inverse transform of a nonnegative smooth frequency packet of radius $3r$ and then normalize. The Duhamel quantity $T\chi(f)$ is the integral of $|\widehat f|^2(e^{\beta t}-1)/(\beta t)$ against $\nu$. From
$$
 \left|\tfrac12\coth(x/2)-1/x\right|\le C|x|,\qquad
 \int_t t(e^{\beta t}-1)\nu=(\epsilon_p M-K(p))\,dp
$$
and the commutator mass we get
$$
 \mu(|\widehat f|^2)\le T\chi(f)+C(r^3+\beta r^5).
$$
At $t=0$ this comparison holds by taking the limit. By the last part of §2.6 and the strip convergence of §1.1, (2) passes to $\omega$ at fixed $\beta$, first through the thermodynamic limit in positive field and then through $h\downarrow0$, and for the $\ell^1$ packets of this section the truncation of §6.1 is used in addition. Hence (2) gives $\mu(B_r)\lesssim\lambda^2 r+\lambda^{18}$. Moreover $|b_p-T/\epsilon_p|\le1$ and $d_p\le T/\epsilon_p^2$, so
$$
 \sigma(B_r)\lesssim\lambda^5r+r^3+\lambda^{18},\qquad
 \sigma(B_{Cr_0})=o(\lambda^8).
 \tag{19}
$$
The term $\lambda^5r$ includes the deviation between $M$ and the coefficient of the first term of (2), and the integral of $d_p K$.

### 6.3  Rough high-pass bound

Take $w$ to be a smooth low-pass, equal to one for $|p|\le K_0$ and zero for $|p|\ge2K_0$, such that both $w$ and $1-w$ admit smooth square roots of scale $K_0$ (sine and cosine in the transition region). Let $\theta=1-w$. Without using §7, one can prove
$$
 \int\theta\,d\mu=O(\lambda^6).
$$
Indeed, for any $f\in\ell^1$,
$$
 \|j_i(f)\|\le C(\lambda^3\|f\|_2+\lambda^{4.5}\|f\|_1).
$$
On one edge $j_i$ contains at least one creation and two annihilation operators, and by (1) its norm is $\le C\lambda^3$. In the square, terms in which the two edges intersect are estimated by this bound and the $\ell^2$ translation invariance. When the two edges are disjoint, there are at least three annihilation operators on each side after normal ordering, and (1) and Cauchy give $C\lambda^9$.

Apply $\theta^{1/2}$ to the one-body form of (6), with time $t_*$. The first term has norm $O(\lambda^\infty)$, by the truncation of the high positive spectrum and $t_*K_0^2=\lambda^{-\delta}$. In the integral term $D_x=\sum_i(j_i(x)-j_i(x-e_i))$, and the one-body gradient heat kernel multiplied by $\theta^{1/2}$ has $\ell^2$ norm $\lesssim(1+u)^{-5/4}$ and $\ell^1$ norm $\lesssim(1+u)^{-1/2}$, since the spatial kernel of $\theta^{1/2}$ is uniformly bounded in $\ell^1$. Using the short-time truncation once more and integrating the above bound, we get
$\|\theta^{1/2}a_0\|\lesssim \lambda^3+\lambda^{4.5}\sqrt{t_*}\lesssim\lambda^3$. Here and below, momentum multipliers written on fields always act through the translation spectrum.

### 6.4  Only the vacuum double contraction remains on the annuli

Inside $w$ decompose into pieces by a smooth partition into squares. Apart from one piece supported in $B_{Cr_0}$, the pieces $\phi_r^2$ are located at $|p|\asymp r$ with $c r_0\le r\le C K_0$, taken at dyadic scales, with uniformly bounded scaled derivatives of fixed order. For $t\le0$ one has $0\le R\le C\epsilon_p^{-2}$. For $t\ge0$ one has
$$
 \left|e^{-\beta t}R(p,t)-d_p\int_0^{s_0}e^{-ut}du\right|
 \lesssim_* \epsilon_p^{-2}(1+s_0t)^{-2}.
 \tag{20}
$$
For the verification put $x=\beta\epsilon_p,\ y=\beta t,\ a=s_0T,\ h=b_p(1+b_p)$. On the negative half-axis the numerator is at most $1+\min(1,|y|)[x^{-1}+(x+|y|)x^{-2}]$. On the positive half-axis the first term divided by $\beta^2$ is
$$
 \frac{N(y)}{(x-y)^2},\qquad
 N(y)=e^{-y}-(1-e^{-y})[b_p+h(x-y)] .
$$
One has $N(x)=N'(x)=0$, and $|N''(y)|\lesssim_* x^{-2}$ for $0\le y\le 2(1+x)$, because $x\lesssim\lambda^{-2\delta}$, $b_p\le x^{-1}$ and $h\le x^{-2}$. In this range $1+ay$ is bounded, and the term to be subtracted is $h(1-e^{-ay})/y$, which is controlled in the same way. In the remaining range write the fraction as
$$
 \frac{e^{-y}-(1-e^{-y})b_p}{(x-y)^2}
 +\frac{(1-e^{-y})h}{y-x},
$$
subtract the above term, and use $|1/(y-x)-1/y|\le 2x/y^2$ and $\sup_{y>0} y e^{-ay}\le a^{-1}$.

Let $D(g)$ denote $D$ tested against the frequency multiplier $g$. For $\phi_r$, $D(\phi_r)$ is $r$ times an allowed family of current packets. For $\phi_r\sqrt{d_p}$ the corresponding factor becomes $\lambda/r$. Indeed $d_p^{1/2}=(\sqrt\beta)/(2\sinh(x/2))$, and after multiplication by the divergence symbol and division by $\lambda/r$ the scaled derivatives are bounded. Convert the part $t\ge0$ of (18) to the adjoint spectrum $e^{\beta t}\nu_D$ and use (20). After the adjoint spectrum on $t<0$ is added to it, the main term becomes
$$
 \int_0^{s_0}\|e^{(u/2)\tau}D(\phi_r\sqrt{d_p})^\dagger\|^2du.
$$
The absolute errors from the original negative spectrum term and from this addition are both $\lesssim_* r^{-2}A(r)^2$, because $e^{\beta t}\int_0^{s_0}e^{-ut}du\le s_0$ on the negative half-axis and $s_0d_p\le\epsilon_p^{-2}$. For the remainder on the positive spectrum use
$$
 (1+s_0t)^{-2}\le C s_0^{-2}\int_0^{s_0}u e^{-ut}du
$$
and then add the full adjoint spectrum. Its bound is
$$
 C_*r^{-4}s_0^{-2}\int_0^{s_0}u\|e^{(u/2)\tau}D(\phi_r)^\dagger\|^2du .
$$
Below, $C_*$ denotes a factor in which starred losses are allowed. Up to this point everything is a pointwise comparison on nonnegative spectra, and no spatial Fourier expansion of the remainder kernel is needed.

Now use the current estimates of §6.1. Let $\mathcal A$ denote $s_0^{-1}\int_0^{s_0}du$. In the formula below, $Q,E$ are taken at time $u/2$, and the outer factor $r$ or $\lambda/r$ has been removed from the current packets. Direct integration gives
$$
\begin{aligned}
 \mathcal A E^2&\lesssim_* r^3\lambda^8,\qquad
 \mathcal A(E\sqrt Q)\lesssim_* r^3\lambda^{7.5},\\
 \mathcal A(\lambda^{7.5}\sqrt Q)&\lesssim_*\lambda^{11.5}r^{1.5},
 &\mathcal A[(u/s_0)Q]&\lesssim_* r^3\lambda^8 .
\end{aligned}
$$
For example, the two time averages used for the second item are $O(s_0^{-1})$ and $O(\lambda s_0^{-3/4})$. Since $s_0\lambda^2\le1$, the sum of the error of replacing the main term by $Q$ and all the remainders is at most
$$
 C_*r^{-2}\big[A(r)^2+r^3\lambda^8+r^3\lambda^{7.5}+
                  r^{1.5}\lambda^{11.5}\big].
$$
Here $r^{-2}A(r)^2\lesssim \lambda^{15}/r^2+\lambda^9+\lambda^8 r$. Substituting the endpoints, the smallest power without losses is $8.5$, so the sum is $o(\lambda^8)$. On the other hand $\mathcal A Q\lesssim_* r^3\lambda^7$, and the total of the main terms is roughly estimated by $\lesssim_*\sum_r r\lambda^7\lesssim_*\lambda^8$.

Then (19) gives $\int w\,d\sigma\lesssim_*\lambda^8+O(\lambda^{8.1})$. From $M-1/l=O(\lambda^3)$, $|K|\lesssim\lambda^3\epsilon$ and $\rho,\int d_p\epsilon_p\,dp=O(\lambda^3)$, combined with the rough high-pass bound, we obtain
$$
 \|\mu-b_p\,dp/l\|_{\rm TV}=O(\lambda^6).
$$
By $n_x=l a_x^\dagger a_x+O((n_x)_2)$ and (1), $\bar n=l\mu(\mathbb T^3)+O(\lambda^6)=\rho+O(\lambda^6)$. Consequently
$$
 K(p)=2\epsilon_p I/l^2+O(\epsilon_p\lambda^6).
$$
The order of the derivation here guarantees that the rough bound does not depend on the exact coefficient of the next subsection.

### 6.5  The constant of the double contraction

Let $H_{ij}(u,z)$ be the total probability under $P_u^2$ of passing from the two prescribed slots at $0,e_i$ to the pair of sites $z,z+e_j$ (with arbitrary final slots, without regard to order), and let $h_{ij}(u)=\sum_z H_{ij}(u,z)$. This is the probability that the relative walk goes from $e_i$ to $\{\pm e_j\}$. Let
$$
 G=\int_0^\infty h_{11}(u)du.
$$
By the neighbor-collision bound, $h_{ij}(u)\le C(1+u)^{-3/2}$. In the two-slot space, with the all-up state as the vacuum, the matrix $\langle A_U A_V^\dagger\rangle_{\rm vac}$ is exactly the averaging projection $\Pi$ over the slot permutations at each site. When the site occupations differ the matrix element is zero, and when they agree,
$\|(S^-)^m|\!\uparrow\rangle\|^2=m!(l)_m$ gives $\prod_x\binom{l}{m_x}^{-1}$. Hence $P_{u/2}^2\Pi P_{u/2}^2=P_u^2\Pi$. For prescribed slots at adjacent distinct sites at both ends, the matrix element is $H_{ij}(u,z)/l^2$, which cancels the two current coefficients $l$.

Use $\widehat f(p)=\sum_x f(x)e^{ip\cdot x}$ and $c_i(p)=1-e^{-ip_i}$, and let $\chi_0$ denote the cutoff of $a^0$. Let $W=\sum_r\phi_r^2$, that is, $w$ with the softest piece removed. The sum of the integrals of $Q$ in the main term of the previous subsection equals
$$
 \int W(p)d_p\sum_{ij}c_i(p)\overline{c_j(p)}
 \int_0^{s_0}\sum_z e^{ip\cdot z}H_{ij}(u,z)B_{ij}(u,z)\,du\,dp ,
$$
$$
 B_{ij}(u,z)=\int e^{iq\cdot z}(e^{-iq_i}-1)(e^{iq_j}-1)
           e^{u\epsilon_q}|\chi_0(q)|^2\mu(dq).
$$
Here the two translation points are written as $x,x+z$, one sums over $x$, and then $p,q$ are reflected simultaneously. The pieces are taken real and even, and cubic symmetry ensures that $\mu$ is an even measure. Since $s_0K_0^2=O(1)$ and $\int|q|^2\mu(dq)=O(\lambda^5)$, one has $|B_{ij}|\le C\lambda^5$. For each fixed $u,z$, the total variation approximation, scaling by $\lambda$, and the coordinate reflection symmetry give
$$
 B_{ij}(u,z)=2I\,\delta_{ij}/l+o(\lambda^5).
$$
On the diagonal $|e^{iq_i}-1|^2=2(1-\cos q_i)$. Off the diagonal the second-order leading term is odd in either of the relevant coordinates. Since $\int d_p|p|^2dp=O(\lambda^3)$ and $d_p|p|^2dp$ divided by $\lambda^3$ concentrates near $p=0$, the phase at fixed $z$ can be replaced by one. The total mass of this weight on $1-W$ is $O(\lambda^2r_0)+O(\lambda^\infty)$. The above replacements are dominated in $(u,z)$ by the integrable $H_{ij}$, which allows $s_0\to\infty$. Finally $\sum_i|c_i(p)|^2=2\epsilon_p/l$, so
$$
 \int w\,d\sigma=\frac{4GI}{l^2}\int d_p\epsilon_p\,dp+o(\lambda^8).
 \tag{21}
$$
Substituting the improved formula for $K$ back into (18) gives
$$
 \int w\,d\mu=M\rho+\frac{2I}{l^2}(1+2G)\int d_p\epsilon_p\,dp+o(\lambda^8).
$$

## 7  Two-body contact correlations to second order

### 7.1  One KMS integration by parts

On the annulus $|p|\asymp K$ with $c r_0\le K\le C K_0$, take a smooth packet $g$ of scale $K$. For a local operator $X$, or an absolutely summable superposition of such operators, one has
$$
 \left|\omega(Xa(g))-\omega([a(bg),X])\right|
 \lesssim_* \frac{\|X\|+\|X^\dagger\|}{K}
 \left[A(K)+\lambda^{3.5}K^{1.5}\right].
 \tag{22}
$$
Here $bg$ denotes multiplication by the frequency weight $b_p$, and the conjugate formula can also be used to move the leftmost creation operator. To make the required uniformity clear, let $E(dp,dt)$ be the joint spectral projection of momentum and $\tau$. By KMS, the difference inside the absolute value on the left equals the integral with respect to $\langle X^\dagger,E(dp,dt)D(g)\rangle$ of the multiplier
$$
 m(p,t)=\frac{e^{\beta\epsilon_p}-e^{\beta t}}
 {(e^{\beta\epsilon_p}-1)(\epsilon_p-t)}
$$
For $t\le0$ one has $|m|\lesssim_* K^{-2}$, which follows since the difference quotient of the numerator is $\le e^{\beta\epsilon_p}$ (in dimensionless variables). For $t\ge0$ we use instead the cross spectrum reflected by taking adjoints, the multiplier becomes $e^{-\beta t}m$, and
$$
 |e^{-\beta t}m|\lesssim_* K^{-2}(1+\beta t)^{-1}.
$$
Within $y=\beta t\le2(1+\beta\epsilon_p)$ the difference quotient is used in the same way, with $1+y\lesssim_*1$. In the remaining range use $|1-e^{\beta\epsilon_p-y}|\le1$ and $|\beta\epsilon_p-y|\ge y/2$. Apply Cauchy for the joint spectrum directly to the two ranges, with the multiplier bound acting on the side of $D(g)$, which already carries the packet. For the negative range (13) gives the norm bound $K A(K)$. The square of the weighted norm needed for the positive range is at most
$$
 \frac{C}{s_0}\int_0^{s_0}
   \|e^{(u/2)\tau}D(g)^\dagger\|^2du
 \ \lesssim_*\ K^2[A(K)^2+\lambda^7K^3],
$$
because $(1+\beta t)^{-2}\le C s_0^{-1}\int_0^{s_0}e^{-ut}du$ on the positive range, and after reflection the full spectrum can be added. The right-hand side uses the estimates of §6.1, $2ab\le a^2+b^2$, and the time averages of §6.4. This proves (22), and translations of $g$ involve no additional cost.

### 7.2  Smooth four-point functions

Consider an equal-time normal-ordered product of two creation and two annihilation operators, each leg being a smooth packet with frequency support in $|p|\le Ck$ and scale $r_0\le k\le C K_0$, with arbitrarily translated centers. Below we only need the case in which all legs have the same original scale and uniformly bounded scaled derivatives. The conclusion is the sum of the two Wick pairings plus $o(\lambda^8)$, with covariance $b_p/l$, and the error is uniform in the translations of the packets. When a leg is multiplied by a smooth low-pass or annulus of smaller scale, the absolute sum of the spatial coefficients is bounded and the supremum is $O(K^3)$, where $K$ is the actual smaller scale.

We first give two norm estimates. For any smooth monomial with at most three legs, including those that are not normal ordered, if the coefficients have bounded absolute sum and supremum $\lesssim_* \lambda^3$, then its vector norm and the norm of its adjoint are both $\lesssim_*\lambda^{1.5m}$, where $m$ is the number of legs. After squaring, commute legs of opposite type into normal order. A constant contraction forces the lattice sites to coincide and gives $\lesssim_*\lambda^3$. The $n_x$ part of the commutator can be expanded in same-site normal-ordered polynomials. More directly, group by the equality relations among the $2m$ positions. If there are $d$ different positions, the total absolute value of the coefficients is $\lesssim_*\lambda^{3(2m-d)}$. The local monomial at each position can be expanded in normal-ordered polynomials with the same change of particle number, and a constant term can occur only at positions where the net change is zero. Hence the total number of remaining normal-ordered legs is at least the number of positions that occur singly, that is, at least $2d-2m$, and (1) and Cauchy suffice. This argument also applies to a larger fixed number of legs.

Next, if $v=a(f)\Omega$ is a low-pass leg of scale $K\asymp r_0$, with $\Omega$ the state vector, then $\|v\|\lesssim\lambda\sqrt K$ by the ball bound before (19). Acting once more with $a(g)$ of the same scale gives an additional $\lesssim_*\lambda^{1.5}$. To prove this, group into the central ball and dyadically growing balls. For a ball $B$ of radius $R=2^j/K$,
$$
 \left\|\sum_{x\in B}g_xa_xv\right\|
 \le C\|g|_B\|_2\langle v,N_B v\rangle^{1/2},\qquad N_B=\sum_{x\in B}n_x .
$$
For any fixed $m$, $\langle v,N_B^m v\rangle\le C_m(1+\lambda^3 R^3)^m$, because each $a_x$ only lowers the particle number, $a_x^\dagger a_x$ is bounded, and (1) controls the moments of $N_B^m$. Interpolation gives
$\langle v,N_B v\rangle^{1/2}\le C_m\|v\|^{1-1/m}(1+\lambda^3R^3)^{1/2}$.
Using shell by shell the $\ell^2$ coefficients $C_NK^{1.5}2^{-Nj}$ and taking $m\ge 3/\delta$ gives the stated estimate. The loss is computed relative to the upper bound $\lambda\sqrt K$, and no lower bound on $\|v\|$ is needed.

Reduce the common low-pass of the four legs step by step from $C K_0$ to $r_0$, and telescope the product in the differences between adjacent scales. Each term has one annulus leg, and the other three legs have frequencies $\lesssim K$. Since at the start one can additionally apply a low-pass that is identically one on the support of the original packets, the sum is exact. If the original packets have a smaller scale, one can start directly from that scale. Below we take $k\ge r_0$, which is enough to cover all later uses. For the all-low block, the square of the two-annihilation norm of the previous paragraph gives $O_*(\lambda^5r_0)=O_*(\lambda^{8.1})$. For the free pairing, $\int_{B_{Cr_0}} b_p dp=O(\lambda^2r_0)$ also suffices.

In each annulus block, move the selected leg past the legs of the same type to the outermost position and use (22) or its conjugate. The other three legs give a factor $\lambda^{4.5}$, and the error is at most
$$
 C_*\lambda^{4.5} K^{-1}\left[A(K)+\lambda^{3.5}K^{1.5}\right]
 \lesssim_*\lambda^{8.5}
$$
(the terms are in order $\lambda^{12}/K,\lambda^9,\lambda^{8.5}\sqrt K,\lambda^8\sqrt K$). For the $n$ correction in the commutator, the absolute sum of the contraction coefficients is $\lesssim_*\lambda^2 K$, obtained from the supremum $K^3T/K^2$ of the weighted leg. If the one creation and one annihilation operator left over together with $n_x$ are already normal ordered, their expectation is controlled by (1) as $O(\lambda^6)$. If $n_x$ still has to be moved past a leg, the commutator term forces that leg to the same site and gives a further $K^3$, and the remaining pair is controlled by (1) as $O(\lambda^3)$. The total cost is $\lesssim_*\lambda^9$.

The constant commutator gives the free covariance of the selected leg with the two legs of opposite type, and the remaining pair is replaced by the free covariance using the total variation estimate of §6. The absolute value of the first pair is $\lesssim\int_{|p|\asymp K} b_p dp$, whose sum with finite overlap is $O(\lambda^3)$, and the replacement error for the remaining pair is $O(\lambda^6)$. Combining all annuli with the all-low block proves the conclusion for smooth four-point functions.

### 7.3  Two-body smoothing and scalar errors

For legal two-slot configurations $X,Y$ write
$$
 \psi_{xy}(a,b)=\frac{e^{i(a\cdot x+b\cdot y)}+e^{i(b\cdot x+a\cdot y)}}2 .
$$
**Two-body contact estimate.** For any legal two-slot configurations $X,Y$ and $0\le s\le s_1$, one has
$$
 \langle A_X,e^{s\tau}A_Y\rangle
 =\frac{2}{l^2}\int b_a b_b\, e^{s(\epsilon_a+\epsilon_b)}
       \overline{\psi_X(a,b)}\psi_Y(a,b)\,da\,db+R_\lambda(X,Y;s),
 \tag{23}
$$
where the remainder satisfies the two-level estimate
$$
 \sup_{X,Y,\ 0\le s\le s_1}|R_\lambda(X,Y;s)|\le C\lambda^8,\qquad
 \lim_{\lambda\downarrow0}\lambda^{-8}R_\lambda(X,Y;s)=0.
$$
The first formula is uniform over all legal configurations, and in the second the two configurations and the nonnegative time are fixed. Below, every starred error is first kept with a power strictly greater than 8, and no star is used for the final $O(\lambda^8)$.

We first establish, for $|Z|=2$ and $0\le v\le C t_*$, the one-body gradient bound
$$
 \|\nabla a_x\,e^{v\tau}A_Z\|
 \lesssim_* \lambda^{4.5}\big[(1+v)^{-1/2}+\lambda^{1.5}\big].
 \tag{23a}
$$
Differentiating $e^{u\tau}(P_u^1a)_x e^{(v-u)\tau}A_Z$, using (3) and integrating, we get
$$
 a_x e^{v\tau}A_Z=e^{v\tau}(P_v^1 a)_x A_Z+
 \int_0^v e^{u\tau}(P_u^1D)_x e^{(v-u)\tau} A_Z\,du.
$$
After differencing in the starting point, the first term is handled by the gradient row sum of the one-body kernel, (1), and the short-time truncation. In the integral $D$ is a divergence, and the row sum of the two gradients at the starting point and the endpoint is $\lesssim(1+u)^{-1}$. The normal-ordered expansion of the current has at least two annihilation operators, so the mixed-time bound of (4) gives $O(\lambda^6)$. The outer evolution costs only a constant, so the integral is $O_*(\lambda^6)$. If $A_Z$ is replaced by a bounded $\ell^1$ superposition of ordinary products $a_xa_y$, (23a) still holds. When the two points are at the same site, the ordinary product equals $(1-1/l)A_{xx}$ or is zero.
Put $t=t_*$. Using (6) successively at the two ends, we get
$$
 \langle A_X,e^{s\tau}A_Y\rangle
  =\langle(P_t^2 A)_X,e^{(s+2t)\tau}(P_t^2 A)_Y\rangle
    +O_*(\lambda^9).
 \tag{23b}
$$
Specifically, the error of one replacement is the pairing of $(P_u^2 D^{(2)})_X$ with $e^{(s'+u)\tau}A_Z$, integrated from $0$ to $t$, with $s'=s$ or $s+t$, where in addition a probability average over $Z$ may be taken. Sum $D^{(2)}$ over the repulsive edges, using the sign reversal along edges. If at either end of the transition the two sites are at distance at most 2, then at both ends the distance is at most 3. For these edges the sum of the absolute values of the heat kernel at the two ends is $\lesssim(1+u)^{-3/2}$, by the probability bound for any fixed relative displacement. Each term has $\ge3$ annihilation operators on one side and, on the other side, $\ge1$ annihilation operator acting on two slots, and (1) and (4) give $O(\lambda^9)$. For the remaining edges the two particles are separated. Project (3) directly for a single slot edge $i\to j$, with starting and ending sites $x,x+e$ and the other particle at $y$. Since the three sites are distinct, $D_{Y,ij}=l^{-1}(n_{x+e}a_x-n_xa_{x+e})a_y$, where the same-site symmetric projection is used to replace slot occupations by $n/l$ and slot annihilation by $a$. Hence the single-creation term of each slot edge is $(a_{x+e}^\dagger-a_x^\dagger)a_xa_{x+e}a_y$, and the higher-order terms have at least four annihilation and two creation operators and pair to $O(\lambda^{12})$. The gradient of the single creation operator is moved to the other side and (23a) is then used. The gradient row sum of the heat kernel after the sign reversal over edges is $\lesssim(1+u)^{-1/2}$, so the total cost of the integral is at most
$$
 C_*\int_0^t(1+u)^{-1/2}
 \left[\lambda^9((1+u)^{-1/2}+\lambda^{1.5})+\lambda^{12}\right]du
 \lesssim_*\lambda^9 .
$$
In the differentiation formula, one can first take finite superpositions of the operators. The product rule holds in real time, and by means of the KMS strip, or of finite-volume vector identities followed by a limit, it can be used for the imaginary times here. All total times are $\le C t_*=o(\beta)$, and the errors of arbitrary power from rough tail truncation absorb polynomial costs of fixed degree.

### 7.4  The independent heat kernel and the defect

Let $F_{ij}=a_{x(i)}a_{x(j)}$ be defined for all pairs of slots, where $x(i)$ denotes the site of the slot $i$. Let $\mathcal I$ be the restriction to distinct slots, $Q_v^2$ the independent heat kernel of two slots, and $L_{\rm ind}$ the corresponding positive generator. Replacing $A$ by $\mathcal I F$ in $(P_t^2A)_X$ changes only the same-site terms, of mass $O((1+t)^{-3/2})$. The scalar cost in (23b) is $O_*(\lambda^9)$, because each end has a vector bound $O(\lambda^3)$. We use the exact identity
$$
 P_t^2\mathcal I-\mathcal I Q_t^2
  =\int_0^t P_u^2\,V Q_{t-u}^2\,du,\qquad
 V=\mathcal I L_{\rm ind}-L_2\mathcal I .
$$
For a symmetric function $B$, on neighboring slots $i,j$ one has
$$
 (VB)_{ij}=B_{ij}-(B_{ii}+B_{jj})/2,
$$
and it is zero at other positions. This is the sum of the two independent transitions running into the other's slot, each with coefficient $1/2$. For $B_{ij}=b_i b_j$ with the $b_i$ commuting with one another, the above expression is $-(b_i-b_j)^2/2$. In general, the same subtraction in the two rows of the independent heat kernel gives two one-body gradients. Hence the absolute row sum of the defect is controlled by the quantity
$$
 C\int_0^t (1+u)^{-3/2}(1+t-u)^{-1}du\lesssim(1+t)^{-1}
$$
The part $u\ge s_1$ is $O(t^{-1}s_1^{-1/2}+t^{-3/2}\log(2+t))$. For the terms with defects at both ends, the product of the row sums is $O(t^{-2})$. These tails and double defects, multiplied by the product $O(\lambda^6)$ of the norms at the two ends, are all $o(\lambda^8)$. Thus only the independent term and the defects at a single end with $u\le s_1$ remain. This defect carries a mixture over translations and directions of integrable total mass $\lesssim(1+u)^{-3/2}du$, and its two legs are differences along the same edge.

### 7.5  From imaginary-time evolution to the leg-by-leg inverse heat multiplier

Take $k_*=\lambda^{1-0.6\delta}$ and a smooth low-pass $\chi$ equal to one on $|p|\le k_*$ and supported in $|p|\le2k_*$. Let $h=t+s/2$, and split $e^{2h\tau}$ in (23b) equally between the two ends. Each end is a product of two independent legs, or a defect with two gradients. For the defect, first fix the neighboring configuration and direction given by $P_u^2$, and then sum with their probabilities. Once these are fixed, both kinds of terms can be written as
$$
 e^{h\tau}\prod_{j=1}^2 (e^{-(t-u)L_1}a)_{x_j},\qquad
 u=0\ \text{or}\ 0\le u\le s_1 ,
$$
with gradients applied as needed. One can insert $\chi$ on each leg with an error of arbitrary power, because $(t-s_1)k_*^2\gtrsim\lambda^{-0.2\delta}$ and the Fourier derivatives of fixed order of the outer tail of the heat multiplier are still of arbitrary power, hence so is the spatial kernel in $\ell^1$. On functions that depend only on the lattice site, the slot kernel is exactly the one-body heat kernel of the lattice.

Put $\alpha=u+s/2$ and define
$$
 F_v=\prod_{j=1}^2 \big[e^{(\alpha-v)L_1}\chi a\big]_{x_j},
 \qquad 0\le v\le h .
$$
In the defect case each leg has in addition the corresponding spatial difference. Consider $e^{v\tau}F_v$. All coefficient packets have $\ell^1$ norm $\lesssim_*1$ and supremum $\lesssim_* k_*^3$, and each spatial difference gives an additional $k_*$. Indeed $\alpha k_*^2=O(1)$ and $v k_*^2\lesssim\lambda^{-0.2\delta}$, so scaled derivatives of fixed order lose only powers that are fixed multiples of $\delta$. At each end, $e^{h\tau}F_h$ is to be changed into $F_0$. In the successive replacements the other end is always $e^{w\tau}G$, where $w=h$ or 0 and $G$ is an unevolved product of the same type.

Differentiate $\langle e^{v\tau}F_v,e^{w\tau}G\rangle$. The linear terms cancel, and the derivative is minus the sum of the pairings of the following two terms with $e^{(v+w)\tau}G$, where $f,g$ are the coefficients of the two legs of $F_v$.
$$
 D(f)a(g),\qquad a(f)D(g).
$$
Write the second term as $D(g)a(f)+[a(f),D(g)]$. The estimates below do not at first use the defect gradients. If gradients are present, the coefficient bounds at each end only improve.

For $D(f)a(g)$, the divergence gives $k_*$. The edge difference of the single-creation term is moved to the other side, and by (23a) and the vector bound for three annihilation operators the integral is at most
$$
 C_*\lambda^9 k_*\int_0^h\big[(1+v)^{-1/2}+\lambda^{1.5}\big]dv
 \lesssim_*\lambda^9 .
$$
The higher-order terms have at least four annihilation and two creation operators, and (4) gives $C_*\lambda^{12}k_* h$. The case with $f,g$ exchanged is the same.

To check the cost of the commutator, use for an edge $x,y$ the exact relation
$$
 [a(f),n_y a_x-n_xa_y]=(f_y-f_x)a_xa_y .
$$
Therefore the total absolute value of the coefficients of $[a(f),D(g)]$ is $\lesssim_* k_*^5$, because the $\ell^\infty$ and $\ell^1$ norms of the two gradients are $O_*(k_*^4)$ and $O_*(k_*)$ respectively. Pairing the remaining two annihilation operators with the other end gives $O_*(\lambda^6)$, and the cost of the integral is $O_*(\lambda^6 k_*^5 h)=O_*(\lambda^9)$. This exact commutator already contains all higher normal-ordered terms. The estimates are uniform in the displacements, so they can also be summed against the integrable kernel of the single defect.

### 7.6  Wick pairing and vanishing of the single defect

Now apply §7.2 to the $F_0$ at each end. Here $\alpha k_*^2=O(1)$ and the scaled seminorms are uniform, so the four-point replacement error is uniformly $o(\lambda^8)$, and this remains true after summation against the integrable kernel of the single defect. The two free pairings of the independent term, averaged under the exchange of $a,b$, are the main expression in (23), with cutoff weight $\chi(a)^2\chi(b)^2$, where $\chi$ is taken real and even. Since $s\le s_1=o(\beta)$ and $\beta k_*^2$ grows as a power, the cutoff can be removed with an error of arbitrary power.

In the single-defect term, one end contains two differences along the same lattice edge. For example, for the sites $z,z+e$, apart from the constant $-1/2$, the symmetric wave function at this end becomes
$$
 e^{i(a+b)\cdot z}(e^{ia\cdot e}-1)(e^{ib\cdot e}-1)
$$
or its conjugate. The total inverse heat weight in time is $e^{(s+u)(\epsilon_a+\epsilon_b)}$, with $s+u\le2s_1$. The absolute integral is therefore controlled uniformly by the quantity
$$
 C\left(\int |a|\,b_a e^{2s_1\epsilon_a}da\right)^2=O(\lambda^8)
$$
If $X,Y,s$ are all fixed, first fix $u,z,e$ and scale by $a=\lambda A,b=\lambda B$. In the limit after division by $\lambda^8$ the phases are one, the leading term of the differences is $-(A\cdot e)(B\cdot e)$, and the rest of the limiting weight is even in each of the two variables separately, so the integral is zero. As dominating function one can take
$$
 C|A|^{-1}|B|^{-1} e^{-c(|A|^2+|B|^2)}
$$
times the neighbor-collision kernel started from the fixed endpoint, which is integrable over $u,z,e$. This also allows $s_1\to\infty$ and the summation over displacements. The single defect at the other end is treated in the same way. This establishes (23), and gives the little $o$ for fixed endpoints. The above cancellation can also be quantified. Let $D_{XY}$ be the diameter of the set of all sites of the two configurations. For each leg in the single defect, let $w$ be the displacement from the starting point of the defect edge to the site paired with it at the other end, and let $\sigma=s+u\le2s_1$. By evenness, the constant-phase part of the sine integrates to zero, so
$$
 \left|\int_a b_a e^{\sigma\epsilon_a} e^{ia\cdot w}(e^{ia\cdot e}-1)\right|
 \le C(1+|w|)\int_a |a|^2 b_a e^{2s_1\epsilon_a}
 \le C\lambda^5(1+|w|).
$$
In the above formula $e$ is taken in the direction of the corresponding edge, and the sign of $w$ depends on the order of the pairing. Here we used $|e^{ia\cdot w}-1|\le |a|\,|w|$. If the defect starts from $X$, take a site $x$ of $X$. By the joint occupation upper bound of §3.1, the probability of the defect edge $z,z+e$ is at most $C p_u(z)p_u(z+e)$, where $p_u$ is the sum of the site marginals obtained by letting the two slots of $X$ walk independently. Estimating with the supremum of one factor and the second displacement moment of the other factor (the single-label jump rate is bounded and the steps are symmetric),
$$
 \sum_z (1+D_{XY}^2+|z-x|^2)p_u(z)p_u(z+e)
 \le C(1+u)^{-3/2}(1+D_{XY}^2+u).
$$
Multiplying the two legs and integrating, the contribution of the single defect is at most $C\lambda^{10}(1+D_{XY}^2+\sqrt{s_1})$, and the other end is treated in the same way. For arbitrary moving endpoints, the uniform $O(\lambda^8)$ bound above can still be used.

## 8  High momenta and the magnetization count

This section keeps the notation of (1)–(23). All $O$ constants may depend on the fixed $\delta,l$, but **the propagation estimates of this section allow no $\lambda^{-C\delta}$ loss**. Let $\theta$ be the smooth high-pass complementary to the cutoff of §6; it is zero below $K_0=\lambda^{1-\delta}$ and one above $2K_0$, and $s_1=\lambda^{-2+3\delta/2}$. Take a sufficiently small fixed $\delta>0$.

### 8.1  From the spectrum to a short-time pairing

Since $\nu_D=(\epsilon_p-t)^2\nu$,
$$
\mu(\theta)=\int_0^{s_1}s\,ds\int \theta(p)e^{-s\epsilon_p}e^{st}d\nu_D(p,t)+O(\lambda^\infty). \tag{24}
$$
Indeed, for $t\le\epsilon_p/2$ the relative error of the time tail is $(1+x)e^{-x}$, where $x=s_1(\epsilon_p-t)\gtrsim\lambda^{-\delta/2}$. For the rest of the spectrum we use that the total masses of $e^{\beta t}d\nu$ and $e^{\beta t}d\nu_D$ are bounded and that $(\beta-s_1)t\gtrsim\lambda^{-2\delta}$. Here $O(\lambda^\infty)$ means that the bound holds for every fixed power.

On a smooth dyadic shell of radius $r\gtrsim K_0$, let $\theta_r$ be the weight obtained from the partition. Take the positive edges $e_i$; $D$ is the lattice divergence of $j_i$. Take a pair of directions $i,j$, and let the kernel $W_s$ be the inverse transform of the two divergence multipliers together with $\theta_r e^{-s\epsilon_p}$. Let $d_r=r^2e^{-csr^2}$. Then
$$
\|W_s\|_1\le C d_r,\qquad \|W_s\|_\infty\le C r^3d_r.
$$
This is obtained by scaling and then integrating by parts; any fixed-degree polynomial in $sr^2$ can be absorbed into the exponential. Hence the pairings below may use the kernel $W_s/d_r$: one absolute summation over spatial translations costs a constant, and once the translation vector is prescribed the cost is $Cr^3$. If a vector Cauchy inequality is to be used, the multiplier is split into the inner product of two smooth packets, each taking one divergence and half of the heat factor, one side using $\theta_r$ and the other a slightly wider cutoff that is identically one on its support. After division by $r e^{-csr^2/2}$, each has bounded spatial $\ell^1$ norm and $\ell^\infty$ norm $\le Cr^3$. This also applies to the outermost finitely many coordinate patches of the torus. All row-sum costs below are computed outside these two packets.

### 8.2  Expanding the propagation only once at each end

We call a translation family $A_X^\dagger F$ a term of order $m$ if $F$ is an admissible vector in the sense of §3.2, $|X|=m\ge1$, and for every required fixed $Z$
$$
\|A_ZF\|\le C\lambda^{3(m+1+|Z|)/2}.
$$
This includes the empty set. Absolutely summable superpositions, taken after fixing the relative displacements, are allowed. By (1) and the finite normal-ordered expansion of $n$,
$$
j_i(x)=l(a_{x+e_i}^\dagger-a_x^\dagger)A_{x,x+e_i}+\text{terms of order at least two}.
$$
The first term is of order one. Only the following two rules are needed.

1. Pair terms of orders $m,n$, to which no outer propagation has been applied, with the spatial kernel above. If $q$ contractions occur in the commutation, $0\le q\le \min(m,n)$, the bound is
$$
C\lambda^{3(m+n+1-q)}
\begin{cases}1,&q=0,\\ r^3,&q>0.\end{cases} \tag{8a}
$$
It suffices to reorder the two strings $A_X A_Y^\dagger$. On a single site we use $[a,a^\dagger]=1/l-2n/l^2$ repeatedly and move the resulting diagonal polynomials to the middle; the coefficients are bounded. The uncontracted annihilation operators act on the $F$ of the opposite side, and any contraction fixes the relative translation. In particular, the squared norm of terms of order two or more carrying a spatial packet is at most $C(\lambda^{15}+r^3\lambda^9)$. If the outer layer is propagated further by any $v\le s_1$, this bound on the squared norm still holds by the high positive-spectrum cutoff of §3, where the superpolynomially small errors are omitted. The spatial correlation kernel of the squared packet here likewise satisfies the two norm conditions above.

2. Use (10) to propagate one term for time $w$. The zeroth-order term is still of order $m$, and its kernel row sum is at most one. The integral term is
$$
\int_0^w e^{(w-u)\tau}\sum_Y P_u^m(X,Y) D_Y^\dagger e^{u\tau} F\,du .
$$
After removal of the outer propagation each term has order at least $m+1$, and the accumulated absolute coefficient is $\le C\sqrt{1+w}$. This is indeed so because the monomials of $D_Y^\dagger$ in (3) are $A_V^\dagger A_U$, $|V|=m+|U|$. For $A_U e^{u\tau}F$ we use the version of (4) valid at all positions, which gives all moment bounds with the additional annihilation operators. When a superposition of occupied positions is legal, the multiplication changes only constants; otherwise the result is zero. The coefficients are first combined, by the sign reversal along edges, into endpoint differences of the repulsive kernel, with absolute row sum $\le C(1+u)^{-1/2}$. These estimates do not depend on the internal relative displacements. The high positive-spectrum cutoff can be carried out after the displacements have been fixed, and the operator-norm cost required is uniformly bounded or at most polynomial.

Concretely, in $\langle j_i,e^{s\tau}j_j\rangle$ we first expand the right end. For the zeroth-order term at the right end we use (8a) directly. In the integral term at the right end the time $s-u$ is moved to the left end by self-adjointness, and the left end is then expanded once. When the zeroth-order term at the left end occurs we again use (8a); when the integral term at the left end occurs both sides have order at least two, and we use the vector norm bound of rule 1 and Cauchy. The time cost of this operation is at most $C(1+s)$. Whenever at least one side has order two, the uncontracted terms are at most $C\lambda^{12}$ and the contracted terms are at most $Cr^3\lambda^9$.

There remains only the pairing in which both ends are of order one and the right end is of zeroth order. The uncontracted part carries $\lambda^9$ by (8a), and in addition the differenced heat kernel at the right end gives $\|\nabla P_s^1\|_1\le C(1+s)^{-1/2}$, because here $F=A_{x,x+e_j}$ does not depend on which endpoint of the edge the creation operator takes. The $n$ correction to the single contraction is at most $Cr^3\lambda^9$; here we use $n\le C a^\dagger a$ and one additional annihilation on each side. Hence only the constant contraction is left, that is, the one-body heat kernel $P_s^1/l$ between the two differences, multiplied by two factors $l$ and by $\langle A_X,e^{s\tau}A_Y\rangle$. The total error per shell of the above operations does not exceed
$$
C r^2\int_0^\infty s e^{-csr^2}
\big[(1+s)(\lambda^{12}+r^3\lambda^9)+\lambda^9(1+s)^{-1/2}\big]\,ds
\le C(\lambda^{12} r^{-4}+\lambda^9 r^{-1}).
$$
Summed over the shells this is $O(\lambda^{8+4\delta}+\lambda^{8+\delta})=o(\lambda^8)$. In particular, this method needs a heat-kernel difference on one side only. If only an a priori rough bound is wanted, the retained constant contraction is, by (4) and Cauchy, at most $Cr\lambda^6$ per shell, so (24) independently gives $\mu(\theta)=O(\lambda^6)$, without using (23).

### 8.3  The main term and the parity cancellation

Substitute (23). Since the one-body contraction fixes one relative position in the translation sum (the absolute sum of the heat kernel is one), the uniform error of (23) is multiplied on each shell by
$r^5\int_0^\infty s e^{-csr^2}ds\le Cr$. For each fixed shell and fixed time the one-body heat kernel is summable, and the little $o$ of (23) is used term by term. By the exponential control in time and the geometric summability over shells, the total error is $o(\lambda^8)$.

Write $k=a+b-p$, with momenta taken modulo the torus periods. On an edge the two-body plane wave gives $e^{i(a+b)x}(e^{ia_i}+e^{ib_i})/2$, and the creation leg supplies $e^{-ik_i}-1$, so the remaining integral is
$$
\frac{2}{l^3}\int_{a,b,p}\theta(p)b_a b_b\,|V|^2\int_0^{s_1}s e^{-sH}\,ds ,
\qquad H=\epsilon_p+\epsilon_k-\epsilon_a-\epsilon_b,
$$
$$
V=l\sum_i(1-e^{-ip_i})(e^{-ik_i}-1)(e^{ia_i}+e^{ib_i})/2
=l\sum_i[\cos(p_i-a_i)+\cos(p_i-b_i)-\cos a_i-\cos b_i].
$$
Here the two-body pairing gives $2/l^2$, the one-body contraction gives $1/l$, and the $l$ of the two currents has been put into $V$. When $|a|+|b|>c_0K_0$, since $s_1=o(\beta)$, the two Bose factors absorb the inverse heat exponential and still give a superpolynomially small quantity. With $c_0$ fixed sufficiently small, $H\ge c|p|^2$ on the remaining region, and the time integral can be replaced by $H^{-2}$, again with a superpolynomially small error.

Let $F=V+H$. We have identically $F(p,0,b)=F(p,a,0)=0$, and the mixed second derivatives are uniformly bounded, so
$$
\left||V|^2/H^2-1\right|
=\left|-2F/H+F^2/H^2\right|\le C|a||b|/|p|^2 .
$$
Put $a=\lambda A,\ b=\lambda B$; the measure gives $\lambda^6$. The difference in the bars divided by $\lambda^2$ tends, for fixed $p\ne0$, to
$-2 A^{\mathsf T}(\partial_a\partial_b F)(p,0,0)B/(2\epsilon_p)$.
After multiplication by the Bose factors it is dominated by $C |p|^{-2}\prod_{X=A,B}|X|/(\exp(c|X|^2)-1)$. The limit is odd in $A$, and its integral is zero. The low ball removed from the constant term contributes at most $C\rho^2 K_0^3=o(\lambda^8)$. Therefore
$$
\mu(\theta)=2\rho^2/l^3+o(\lambda^8). \tag{25}
$$

### 8.4  The magnetization count

On a single site $l a^\dagger a=n-n(n-1)/l$. When $l>1$, substituting one by one in the eigenspaces $n=0,1,2$ gives $n(n-1)/l=(l-1)A_{xx}^\dagger A_{xx}$, and the error from the other eigenspaces is $O(\lambda^9)$ by (1). When $l=1$ this difference is identically zero. Using the same-site, same-time value of (23),
$$
\bar n=l\mu(\mathbb T^3)+(l-1)2\rho^2/l^2+o(\lambda^8).
$$
We combine this with the last formula of §6.5 and (25), and use $w+\theta=1$. On the support of $\theta$ we have $\beta\epsilon_p\gtrsim\lambda^{-2\delta}$, so the high-pass integral of $Mb_p+d_pK$ is smaller than any power. The quadratic terms combine to
$-2\bar n\rho/l+2\rho^2/l^2+2(l-1)\rho^2/l^2=-2(\bar n-\rho)\rho/l=O(\lambda^9)$,
where $\bar n=\rho+O(\lambda^6)$ has already been obtained in §6. The linear term of $K$ and (21) then give
$$
\bar n-\rho=\frac{2I}{l}(1+2G)\int_p d_p\epsilon_p+o(\lambda^8).
$$
By $\epsilon_{\lambda q}/T\to S|q|^2$ and Gaussian integrals, expanding the Bose series and integrating term by term gives
$I\sim T^{5/2}\zeta(5/2)/[4S(4\pi S)^{3/2}]$,
$\int d_p\epsilon_p\sim (3/2) T^{3/2}\zeta(3/2)/(4\pi S)^{3/2}$. For domination one can use $C|q|^2/(\exp(c|q|^2)-1)$ and $C(1+|q|^{-2})e^{-c|q|^2}$ respectively. Finally,
$$
C_S=\frac{3\zeta(3/2)\zeta(5/2)}{512\pi^3 S^5}(1+2G). \tag{26}
$$

## 9  The two-body constant of the simple cubic lattice and Dyson's original formula

This section independently evaluates the return-time integral of §6 and compares it item by item with the coefficient obtained from Dyson's two-body scattering equation. Obtaining the magnetization limit itself still requires the preceding proof of (26). No conclusion of Dyson about the remainder of the many-body terms is assumed here.

### 9.1  The return-time integral

Write $l=2S$, let $\int_p$ denote the normalized Haar integral on the three-dimensional torus, and let
$$
g(z)=\int_p\frac{\cos(p\cdot z)}{2\sum_{i=1}^3(1-\cos p_i)},\qquad
\alpha=6g(0)-1,\qquad \Gamma=6[g(e_1)-g(e_1+e_2)]. \tag{27}
$$
This integral converges absolutely, and $g$ tends to zero and is the fundamental solution of the positive lattice Laplacian $D f(z)=\sum_{\delta=\pm e_i}(f(z)-f(z+\delta))$. Write $g_1=g(e_1)$, $g_{11}=g(e_1+e_2)$. Evaluation at $0,e_1$ gives
$$
\alpha=6g_1=g(0)+g(2e_1)+4g_{11}.
$$
The matrix $B_{ij}=g(e_i-e_j)+g(e_i+e_j)$ has eigenvalues $\alpha,\Gamma$ on constant vectors and on zero-sum vectors, respectively. Write $c_i=\cos p_i,\ q=(c_1+c_2+c_3)/3$. Then
$$
\Gamma=\int_p\frac{c_1(1-c_2)}{1-q}
=\frac16\int_p\frac{(c_1-c_2)^2}{1-q}
=\frac16\int_p\frac{(c_1-c_2)^2}{1-q^2}.
$$
The second equality uses $\int_p c_1=0$ and permutation symmetry, and the last one reverses the signs of the three cosines simultaneously. Since $|c_1-c_2|\le 3(1-|q|)$ and $|c_1-c_2|\le 2$, we have $0<\Gamma<1$.

Consider the action of the relative lattice coordinate of two repulsive slots on even functions. When the displacement vector is nonzero and the sites are not nearest neighbors, the rate in each direction is $l$ (each end contributes $l/2$). When they are adjacent, the rate toward zero becomes $l-1$, and a direct interchange of the two slots has no effect on even functions. At zero, the jumps out still occur at rate $l$ in each direction. For $l=1$ zero is not reachable, and as an auxiliary definition its exit rates are given the same value. Let $u(z)$ be the total expected occupation time of $\{\pm e_1\}$ starting from $z$, and $u_i=u(e_i),u_0=u(0)$. Then $G=u_1$. The neighbor-collision estimate gives a uniform integrable time bound $C(1+t)^{-3/2}$, and the hitting probability at a fixed time from infinity tends to zero, so $u$ is finite and tends to zero. Applying the positive generator to the time integral gives
$$
u_0=\tfrac13\sum_i u_i,\qquad
lDu=\mathbf 1_{\{\pm e_1\}}+
\sum_i(u_i-u_0)\mathbf 1_{\{\pm e_i\}}.
$$
Convolution with $g$ gives the unique solution tending to zero, uniqueness being by the maximum principle. Hence $lu_0=2g_1$, and the neighbor values satisfy $l(u_i)_i=B e_1+B(u_i-u_0)_i$, where $e_1$ on the right-hand side is the standard basis vector in three dimensions. Projecting this onto the zero-sum space,
$$
G=\frac{\alpha}{3l}+\frac{2\Gamma}{3(l-\Gamma)},\qquad
Q:=1+2G=1+\frac{\alpha}{3S}+\frac{4\Gamma}{3(2S-\Gamma)}. \tag{28}
$$

### 9.2  Units of the original papers and direct comparison

We cite Freeman J. Dyson, [I, General Theory of Spin-Wave Interactions](https://doi.org/10.1103/PhysRev.102.1217) and [II, Thermodynamic Behavior of an Ideal Ferromagnet](https://doi.org/10.1103/PhysRev.102.1230), both in Physical Review **102** (1956). The prefixes I and II before equation numbers refer to these two papers. The computation below needs only the symbol definitions of the original papers and the terms they retain. The key places for the comparison are [I, pages 1219–1220](https://electronicsandbooks.com/edt/manual/Magazine/P/Physical%20Review/Physical%20Review%201954-1956/root/data/PhysRev%201954-1956/pdf/PR/v102/i5/PR_v102_p1217_1.pdf#page=3), [I, page 1224](https://electronicsandbooks.com/edt/manual/Magazine/P/Physical%20Review/Physical%20Review%201954-1956/root/data/PhysRev%201954-1956/pdf/PR/v102/i5/PR_v102_p1217_1.pdf#page=8), [II, page 1241](https://electronicsandbooks.com/edt/manual/Magazine/P/Physical%20Review/Physical%20Review%201954-1956/root/data/PhysRev%201954-1956/pdf/PR/v102/i5/PR_v102_p1230_1.pdf#page=12) and [II, page 1243](https://electronicsandbooks.com/edt/manual/Magazine/P/Physical%20Review/Physical%20Review%201954-1956/root/data/PhysRev%201954-1956/pdf/PR/v102/i5/PR_v102_p1230_1.pdf#page=14).

* I (5) sums over $j$ and all directed neighbor vectors $\delta$ with coefficient $-J/2$. I (17),(24) give $\gamma_p=2\sum_i\cos p_i,\ \epsilon_p=JS(\gamma_0-\gamma_p)$. In our problem each undirected edge is counted once, so **Dyson's $J=1$**, and the energy shift does not affect the density. The lattice spacing, the volume per primitive cell and the Boltzmann constant are all taken to be one. For the simple cubic lattice $\gamma_0=6,\ v=1$, and I (107)–(109) with II (135) give $\theta=3T/(2\pi JS\gamma_0v)=T/(4\pi S)$.
* The field in I (6),(7),(12) points along negative $z$. After rotation of the spin axes $L=h$, and one quantum of spin deviation from saturation increases the field energy by $h$. Denote the atomic saturation moment by $m_{\rm at}$; the magnetization per atom $M$ of the original papers has to be divided by $m_{\rm at}/S$ to be in the units of our problem. The square bracket on the right-hand side of II (143) is exactly in these units, with leading term $S$.
* $G_0,\Gamma^s$ in I (74),(85),(90)–(92) equal $g,\Gamma$ respectively, and $\alpha$ in II (44)–(46) equals the $\alpha$ of (27). I (103) gives $\lambda_1=0,\lambda_2=1$ for the simple cubic lattice, so that only one traceless channel is present. In [II, page 1243, equations (138)–(140)](https://electronicsandbooks.com/edt/manual/Magazine/P/Physical%20Review/Physical%20Review%201954-1956/root/data/PhysRev%201954-1956/pdf/PR/v102/i5/PR_v102_p1230_1.pdf#page=14), denote the geometric parameter by $G_{\rm D}$ to distinguish it from the occupation time $G$. Substituting the integral of I (85) into II (139), we have $G_{\rm D}=2/\Gamma=10.79695\ldots$ for the simple cubic lattice, where the tabulated value is $10$. Substitution into (138) gives
$$
Q_{\rm D}=1+\frac{4}{3(G_{\rm D}S-1)}+\frac{\alpha}{3S}=Q .
$$
* The combination of II (136),(138),(143),(147) is $C_1=3\pi/4,\ C_3=Q_{\rm D}C_1,\ a_3=2\zeta(3/2)\zeta(5/2)C_3$. Hence the first interaction term of the deficit is the same as II (122),
$$
\frac{a_3}{S}\theta^4
=\frac{3\zeta(3/2)\zeta(5/2)}{512\pi^3 S^5}Q\,T^4 .
$$
Here $C_1$ can also be computed directly from the quartic term $-S\sum_i p_i^4/12$ of the one-particle dispersion. Relative to the free Gaussian heat kernel, the first correction for duration $n/T$ is $3T/(16nS)=3\pi\theta/(4n)$. The entire free term contains only $T^{3/2+j}$, with $j$ a nonnegative integer. Concretely, in $\int_p e^{-n\epsilon_p/T}$ make the change of variables $z_i=2\sin(p_i/2)$ at the zero point and expand the volume density $\prod_i(1-z_i^2/4)^{-1/2}$ to fourth order. The remainder is $O(|z|^6)$ near the zero point and exponentially small outside. The integrated remainder is $O((T/n)^{9/2})$, which is summable, so subtracting the whole term $\rho_{\rm free,S}$ indeed does not change the $T^4$ coefficient.

**Conclusion of the comparison.** (26) agrees with the fourth-order coefficient evaluated exactly from Dyson's two-body scattering equation with the lattice integrals retained. The value $1.68$ of II (118), and the values $10,0.52$ listed for the simple cubic lattice in II (139),(140), are approximate numbers. If the latter two numbers were used as exact input, the coefficients for all $S$ would be strictly too large; see §9.4 for details.

### 9.3  Recomputation from Dyson's scattering amplitude

To check independently the geometric factors in the summary formulas, we now recompute directly from I (69)–(73) and II (107)–(109), without using the fractional coefficients or tabulated approximate values of I (82) and II (115).

Let the incoming momenta be $a,b$, with half sum and half difference $P=(a+b)/2,\ r=(a-b)/2$. Write $C_\delta=\cos(P\cdot\delta),\ R_\delta=\cos(r\cdot\delta)$, where all $\delta,\Delta$ range over the six neighbor vectors, and $d=a\cdot b,\ \eta=|a|+|b|$. Denote
$$
\mathcal G(z)=\int_p
 \frac{\cos(p\cdot z)}
 {2\sum_i\cos P_i(\cos r_i-\cos p_i)-i0}.
$$
This is the lattice kernel of I (70) after division by the energy unit. With the center-of-mass phase removed as in I (71), the wave function is $\cos(r\cdot z)+\sum_\delta A_\delta\mathcal G(z-\delta)$, $A_{-\delta}=A_\delta$. Using I (72),(73), that is, subtracting from the value of the wave function at displacement $\Delta$ its value at zero multiplied by $C_\Delta$, we obtain
$$
l A_\Delta=R_\Delta-C_\Delta+
 \sum_\delta A_\delta\left[\tfrac12\mathcal G(\delta+\Delta)
 +\tfrac12\mathcal G(\delta-\Delta)-C_\Delta\mathcal G(\delta)\right]. \tag{D1}
$$

For fixed $z$ we have $\mathcal G(z)=g(z)+o(1)$. To see this, near the zero point use $w_i=2\sqrt{\cos P_i}\sin(p_i/2)$; the denominator becomes $|w|^2-E-i0$, $E=2\sum_i\cos P_i(1-\cos r_i)$. In a fixed small ball $|w|\le R$, write the smooth density after spherical averaging as $F_P(t)$, $t=|w|$; it is uniformly bounded and uniformly Lipschitz for small $P$. The difference between the radial integral and its value at $E=0$ equals
$$
E\,\operatorname{pv}\int_0^R\frac{F_P(t)}{t^2-E}\,dt
 +i\pi\sqrt E F_P(\sqrt E)/2.
$$
In the principal value, subtract and add back $F_P(\sqrt E)$. The nonconstant part is $O(E|\log E|)$ (including the outer factor $E$), and for the constant part $\log|(R-\sqrt E)/(R+\sqrt E)|/(2\sqrt E)$ gives $O(E)$. Outside the ball there is no singularity, so the claim holds. Taking the opposite boundary-value convention does not affect this conclusion.

The limiting matrix of the linear term on the right-hand side of (D1) is $B-2g_1\mathbf 1\mathbf 1^{\mathsf T}$, with eigenvalues $0,\Gamma,\Gamma$. Since $l\ge1>\Gamma$, it can be inverted continuously. Using $R_{\pm e_i}-C_{\pm e_i}=a_i b_i/2+O(\eta^4)$ we get
$$
A_{\pm e_i}=
\frac{a_i b_i-d/3}{2(l-\Gamma)}+\frac{d}{6l}+o(\eta^2).
\tag{D2}
$$
To find $\sum R_\delta A_\delta$ to fourth order, one cannot substitute (D2) directly into the whole sum. Multiply (D1) by $C_\Delta$ and sum. By the difference equation of $\mathcal G$, for $\delta\ne0$ we have
$\sum_\Delta C_\Delta\mathcal G(\delta-\Delta)=(\sum_\Delta C_\Delta R_\Delta)\mathcal G(\delta)$, so
$$
l\sum_\delta C_\delta A_\delta=
\left[\sum_\delta C_\delta(R_\delta-C_\delta)\right]
\left[1+\sum_\delta A_\delta\mathcal G(\delta)\right]. \tag{D3}
$$
This is II (109). The second bracket is $1+g_1d/l+o(\eta^2)$. The first bracket equals
$\sum_i[\cos a_i+\cos b_i-1-\cos(a_i+b_i)]$, whose quadratic term is $d$ and whose quartic term, after taking the even part in $a,b$ separately, is $-\sum_i a_i^2 b_i^2/4$.

Let $\langle\cdot\rangle$ denote the independent average over the two directions at fixed lengths. Let $B_0=|a|^2|b|^2$; then $\langle d^2\rangle=\langle\sum_i a_i^2 b_i^2\rangle=B_0/3$. From (D3) and (D2) we obtain in turn
$$
\begin{aligned}
\left\langle\sum C_\delta A_\delta\right\rangle
 &=B_0\left[-\frac1{12l}+\frac{g_1}{3l^2}\right]+o(\eta^4),\\
\left\langle\sum(R_\delta-C_\delta)A_\delta\right\rangle
 &=B_0\left[\frac1{9(l-\Gamma)}+\frac1{18l}\right]+o(\eta^4).
\end{aligned}
$$
Summation gives $B_0 Q/(12l)+o(\eta^4)$. The quadratic term $d/l$ vanishes under any weight symmetric under independent sign reversals, so the product of the lattice-dispersion correction to the radial weight with the quadratic term gives no fourth-order contribution either.

In II (108) the amplitude is $-4SJ\sum R_\delta A_\delta/N$, where $N$ is the number of lattice sites, so its fourth-order angular average is $-JQB_0/(6N)$, in agreement with $\gamma_0=6$ in II (114). II (107) sums over the two momenta with $(2N)^{-1}$, and the field weight is two Bose factors. Write $Z_s(x)=\sum_{n\ge1}e^{-nx}/n^s$. Then in the units of our problem the free-energy term extracted by Dyson is
$$
-\frac{Q}{12}\left(\int_{\mathbb R^3}
\frac{|p|^2}{\exp((S|p|^2+h)/T)-1}\frac{d^3p}{(2\pi)^3}\right)^2
=-\frac{3Q}{16S^2}\frac{T^5}{(4\pi S)^3}Z_{5/2}(h/T)^2 .
$$
Taking the right derivative at $h=0$ of this explicit term only, with $Z_{5/2}'(0+)=-\zeta(3/2)$, the result is exactly (26) times $T^4$. This comparison does not differentiate the unknown remainder; the actual magnetization deficit is computed in the zero-field state by the preceding sections.

We make one more check of the units. [Hofmann, equations (2.3),(3.2)–(3.5)](https://arxiv.org/pdf/1510.08930#page=9) takes the dispersion curvature $2SJ_{\rm H}$, so $J_{\rm H}=1/2$. There $l_3=S^2J_{\rm H}/20$, $(8l_1+6l_2)/(5S^2J_{\rm H})=[(10S-1)\alpha+4S]/[60(10S-1)S]$. Substitution into the free-energy term $-3(8l_1+6l_2+5l_3)T^5 Z_{5/2}^2/(128\pi^3 S^7)$ of (2.3) gives the factor $1+\alpha/(3S)+4/[3(10S-1)]$, that is, (28) with $\Gamma$ replaced by the approximate value $1/5$.


### 9.4  Reproducible rigorous numerical intervals

This section only checks rounding errors and is not used to prove the existence of the limit. [dyson_bounds.py](./dyson_bounds.py) uses only the integer and rational arithmetic of the Python standard library and gives
$$
\begin{aligned}
0.51638605915197 &<\alpha<0.51638605915198,\\
0.18523745702555 &<\Gamma<0.18523745702556,\\
1.64739265821251 &<Q(1/2)<1.64739265821252 .
\end{aligned}
$$
Since (28) is strictly increasing in $\alpha,\Gamma$, the approximation $G_{\rm D}=10,\alpha=0.52$ in the summary table of the original paper gives too large a value for every admissible $S$. We now describe the interval algorithm used.

$\alpha+1$ and $\Gamma$ are, respectively, $\int_p W/(1-q^2)$ with $W=1$ or $(c_1-c_2)^2/6$. In the geometric series take $0\le n<N=80$. Write
$$
v_{nk}=6^{-2n}\binom{2n}{2k}\binom{2k}{k}^2
         \binom{2n-2k}{n-k}.
$$
For the two weights $\int_p Wq^{2n}$ is $\sum_{k=0}^n v_{nk}$ and $\sum_{k=0}^n v_{nk}/[6(k+1)^2]$, respectively. Indeed, setting $(p_1,p_2)=(u+v,u-v)$ preserves the normalized Haar distribution, the sum of cosines becomes $2\cos u\cos v$, and the difference of cosines is $-2\sin u\sin v$. The claim follows from $\int\cos^{2k}u=\binom{2k}k4^{-k}$ and $\int\cos^{2k}u\sin^2u=(2k+2)^{-1}\int\cos^{2k}u$.

The part of the remainder with $|q|\le2/3$ is at most $4(2/3)^{2N}$. For the rest, by symmetry, take $q>2/3$ and double. Put $x_i=\sin(p_i/2)$, $y=2|x|^2/3=1-q$, $\omega=x/|x|$; then the ball $|x|^2<1/2$ lies entirely in the domain of the variables. With $d^3p/(2\pi)^3=\pi^{-3}\prod_i(1-x_i^2)^{-1/2}d^3x$ the doubled integral is
$$
\frac{3\sqrt 6}{2\pi^2}\,c\int_0^{1/3}
 y^{j-1/2}(1-y)^{2N}
 \left\langle \frac{U(\omega)}{1-y/2}
 \prod_{i=1}^3(1-\tfrac32 y\omega_i^2)^{-1/2}\right\rangle_{\omega}\,dy ,
$$
where for the two weights $(c,j,U)$ is $(1,0,1)$ and $(3/2,2,(\omega_1^2-\omega_2^2)^2)$, respectively.

Write the angular average as $\sum_{d\ge0}b_d y^d$. By the binomial formula and the moments of the unit sphere
$$
\left\langle\prod_i\omega_i^{2k_i}\right\rangle
=\frac{\prod_i(2k_i-1)!!}{(2\sum_i k_i+1)!!}
$$
it can be computed rationally. The sphere moments follow directly from the independence of the direction and length of a three-dimensional standard Gaussian vector. We have $0\le U\le1$, each binomial coefficient satisfies $\binom{2k}k/4^k\le1$, and $\sum_{|k|=n}\prod_i\omega_i^{2k_i}\le(\sum_i\omega_i^2)^n=1$, so $b_d\le(3/2)^{d}\sum_{m\ge0}3^{-m}=(3/2)^{d+1}$.

Take $M=16$ and let $\mathcal B_s=B(s+1/2,2N+1)$. Replace the radial integral above by $\sum_{d<M}b_d\mathcal B_{j+d}$. The omitted positive tail is at most $3(3/2)^M\mathcal B_{j+M}$, because $3y/2\le1/2$. The excess from extending the integral to $1$ is at most $2(2/3)^{2N}\sum_{d<M}b_d$. All these bounds are rational numbers, and $\mathcal B_s$ can be found by integration by parts. In the outer factor, $\sqrt6$ is enclosed by integer square roots, and $\pi$ is enclosed by the first 40 and 41 terms of the alternating series in Machin's formula $16\arctan(1/5)-4\arctan(1/239)$. Finally the script rounds the lower and upper bounds outward to $10^{-14}$.

## Appendix A  Finite-volume proof of the pinning input

Here we prove the probabilistic propositions required in §1.2. The multi-pin test and the return identity follow [P](https://github.com/openai/math/blob/main/preprints/Spontaneous-magnetization-in-the-quantum-Heisenberg-ferromagnet-September-24-2026/paper.pdf) §§3–4, and the sparse induction uses the ideas of P §§5–7. We prove only the version needed for the present problem; the time grid may be refined separately for each finite volume, and the energy comparison is completed over one period. The deterministic local Nash inequality and unit-flow bound are given in §2.4a, whose construction uses only the lattice paths of §2.4. Of the argument of §1.3 we invoke below only the deterministic estimates valid once the regularity event is given and the unconditional path count obtained from the point-insertion formula, so neither (1) nor (2) is presupposed.

### A.1  Simultaneous test

First suppose that there are only finitely many pins. Take $T_0$ to be $m\ge1$ same-time slot points disjoint from $D$, and let $P'=D\cup T_0$. Following the cycles of the actual graph from each point of $P'$ to the next pin at strictly positive duration, we obtain a permutation $\sigma$. Let
$$
mr=\mathbb E_{P'}|T_0\cap\sigma(T_0)|.
$$
We have to prove $\mathbb P_D(T_0\subset B_D)\le(2r)^m$.

We call a polynomial stable if it is nonzero whenever all variables take values in the open upper half-plane. The following elementary facts are used.

* Coefficientwise limits of bounded degree, setting variables to real values, and partial differentiation all preserve stability or give the zero polynomial. For limits, take a one-dimensional complex slice through an assumed zero on which the polynomial is not identically zero and use Rouché's theorem; real specialization follows by taking a limit. For partial differentiation, first set the variable equal to $iR$ and divide by $(iR)^k$, where $k$ is the degree in this variable. The limiting leading coefficient is stable, so after the other variables have been fixed in the upper half-plane the degree is still $k$. If $k>0$, the logarithmic derivative is $\sum_j(z-\zeta_j)^{-1}$, $\operatorname{Im}\zeta_j\le0$, and its imaginary part is strictly negative.
* For a multi-affine stable polynomial, interchanging any two variables at random with probability $u$ and taking the expectation again gives a stable polynomial. Fix the other variables and write $q=a+bz+cw+ezw$. Stability gives $\operatorname{Im}((a+bz)\overline{(c+ez)})\ge0$, because the root in $w$ is not in the upper half-plane; the same holds after interchanging $b,c$. Substituting $b_u=(1-u)b+uc,\ c_u=(1-u)c+ub$ into this imaginary part, the result is the weighted sum of the two imaginary parts above plus $u(1-u)|b-c|^2\operatorname{Im}z$. If the mixture is nontrivial and $b\ne c$, the result is strictly positive, the denominator is nonzero and the root is in the lower half-plane. The other cases are immediate.

Cut the time circle at all pin times and at the time seam, let $V$ be the disjoint union of the slot slices, and let $\pi$ be the permutation that carries each slice to the next slice along one segment. Under the reference law
$$
\mathbb E_b\prod_{i\in V}(x_i+y_{\pi(i)})
$$
is stable. Indeed the intervals are independent, and the permutation of each segment can be approximated by products of independent Bernoulli transpositions and deterministic permutations. Poisson exchanges are approximated, after subdivision, by whether each edge has a mark in each small segment; in finite volume the total probability that two marks occur in a small segment tends to zero. A uniform on-site permutation is the long-time limit of the Poisson process of all transpositions within the site, because on the finite group every permutation has positive probability in unit time and the uniform distribution is stationary. The layered permutation is just the composition of these independent blocks with a deterministic layer shift. Hence, starting from the stable polynomial of the identity permutation, we apply the second fact successively in the $y$ variables, and in the limit the value with all variables equal to one is nonzero.

Delete the points $q\notin P'$ one by one: set $x_q=y_q=t$ and take the coefficient of first degree in $t$, which preserves stability. If $i\to q\to j$ in the permutation, the two corresponding factors become $(x_i+t)(t+y_j)$, and the extraction gives $x_i+y_j$; if $q$ is a fixed point it gives a factor two. Hence we finally obtain
$$
\mathbb E_b 2^{c_{P'}}\prod_{i\in P'}(x_i+y_{\sigma(i)}).
$$
Differentiating once in each $x_i$ with $i\in P'\setminus T_0$, then setting all $x_i=0$ and normalizing, we obtain the stable generating polynomial of the random subset $\sigma(T_0)$ under $\mathbb P_{P'}$.

If we condition on certain specified points having been selected, the remaining subset still has a stable generating polynomial, because the conditioning involves only differentiation, real specialization and normalization by a positive number. Take any two of the remaining points and set the other variables to one; the coefficients of the bivariate polynomial $a+bz+cw+ezw$ are nonnegative real numbers with sum one. The inequality for the imaginary part above is just $bc\ge ae$, so the covariance of the two selection indicators is $ae-bc\le0$. Removing the conditions one by one, the probability that all specified points are selected simultaneously is at most the product of the single-point probabilities. Hence
$$
\mathbb P_{P'}(\sigma(T_0)=T_0)\le
\prod_{j\in T_0}\mathbb P_{P'}(j\in\sigma(T_0))\le r^m .
$$
The event on the left equals $T_0\subset B_D$. Removing $m$ pins increases the graph weight by a factor of at most $2^m$ and does not decrease the partition function, so the claim follows. For the boundary pinned at all times, take the limit along increasing dense sets of cut points. In a graph of fixed volume the number of jumps is almost surely finite, each stay of a cycle at the boundary has positive duration, and the time along the actual graph from $T_0$ until the next return to $T_0$ is finite, so all the events involved and the bounded weights converge.

### A.2  From actual cycles to return probabilities resampled in each period

Under $\mathbb P_{P'}$ expose all trajectories of $B_{P'}$. By the decomposition of §2.2, conditionally on the exposure $a$, the remaining graph has the law $Q_a$ of independent hole exchanges, forced transport and uniform seam completion, further conditioned on all remaining cycles hitting pins, and the $Q_a$ probability of the latter event is almost everywhere positive. This decomposition uses only the base law and graph-by-graph counting.

First take a finite pin set $J$, cut at all pin times and at the seam, and write the union of the hole slices as $J\sqcup U$. Under $Q_a$ let the layered permutation matrix be $\Pi$ and its mean $K$, both transferring by columns. By the exterior-power identity of §2.3,
$\mathbb E_{Q_a}\det(I-D'\Pi)=\det(I-D'K)$ holds for every deterministic matrix $D'$. Take $D'=\operatorname{diag}(W,I_U)$. If there is a cycle lying entirely in $U$, its indicator is an invariant vector of $D'\Pi$. If all cycles hit $J$, an event we denote by $G_J$, then $\Pi_{UU}$ is nilpotent and Schur elimination gives $\det(I-D'\Pi)=\det(I-W\Sigma)$, where $\Sigma$ is the permutation matrix to the next pin. Therefore $Q_a(G_J)=\det(I-K_{UU})$. When this quantity is positive, $K_{UU}$ is a nonnegative substochastic matrix with spectral radius less than one, and comparing the first-degree terms in $W$ after elimination gives
$$
\mathbb E_{Q_a}[\Sigma\mid G_J]=K_{JJ}+K_{JU}(I-K_{UU})^{-1}K_{UJ}.
$$
The right-hand side is the kernel of the first hit of $J$ at strictly positive time by the one-body hole walk resampled in each segment.

For the all-time boundary, fix the above actual exposure and let $J_n$ consist of all the finitely many extra pins, $T_0$ and increasing dense boundary cut points. $G_{J_n}$ increases to the event that all remaining cycles hit $P'$, so sufficiently far along the sequence the identity can be used. On the left, the mass from $i\in T_0$ to $T_0$ passes to the limit by the finite return of the actual trajectory and bounded convergence. On the right, couple one and the same unkilled resampled hole walk for all $n$; the events of hitting $T_0$ first at strictly positive time are decreasing. A trajectory belonging to their intersection already has a finite first positive return time, and if it had touched the boundary before that, this would be detected by the dense cut points. Hence the intersection is almost surely the event of hitting $T_0$ before the all-time boundary and the other pins. Averaging over the exposure gives $mr=\sum_{i\in T_0}\mathbb E_{P'}q_i$ of §1.2. Here the exterior-power identity can be applied only before conditioning on pin-free cycles.

### A.3  Sparse test and the regularity event

Let $\alpha_0=1/100,\ \nu_0=1/300,\ p=\beta^{-13/10}$. We call a set of distinct same-time slots sparse if the number of its slots in every maximum-norm ball $B_h(x)$ is at most $L(1+h)^{\alpha_0}$, where $L$ is a sufficiently large fixed constant. We prove that every deterministic same-time sparse set $T_0$ satisfies
$$
\mathbb P_D(T_0\subset B_D)\le p^{|T_0|}.
\tag{A1}
$$
Here $p$ is smaller than the $(5/\beta)^{10/11}$ required in §1.2.

In each fixed volume take a finite grid on the circle that contains the time seam, all specified extra pin times and the query times, and that is so fine that under any pinning the probability of at least one actual transposition in any given grid segment does not exceed $p^6$. This is possible by the point-insertion estimate of §1.3 and the finiteness of the volume. We now use induction on the total number of interior slot points on the grid that are not yet pinned; the assertion is that (A1) holds for all grid sparse sets. The initial case, with everything pinned, is obvious. In the induction step for $T_0$ nonempty and disjoint from $D$, (A1) is known under $P'=D\cup T_0$. Under this law we first prove the regularity probability with respect to an arbitrary anchor point.

At a grid time, a fully blocked site has its designated first slot as an obstacle. The probability that the local regularity condition fails is at most $C R^3 p^6$, because for $L\ge6$ the representative slots of any six sites are sparse. Next we prove that for fixed $z$
$$
\mathbb P_{P'}(z\text{ is blocked and lies in a cluster whose radius about }z\text{ is}\ge d)
\le C e^{-c d^\gamma},\qquad \gamma>0 .
$$
Take a fixed integer $b\ge 16$ so large that $\gamma=\log_b2\le\alpha_0$, and level scales $d_j=64 b^j$. If there is a blocked path with steps of length at most eight from $z$ to a point at distance at least $d_j$, $j\ge1$, take as the two child roots $z$ and the path point at which distance $d_j/2$ is first reached. Each of the two child roots has a continuation along the original path that reaches distance $d_{j-1}$. Repeating this down to level zero gives $2^j$ leaves. At the first crossing of a radius threshold the overshoot is at most eight lattice units. By $d_i/2+8+(d_{i-1}+8)\le d_i+8$ and induction over the levels, the leaves of a level $i$ subtree are at distance at most $d_i+8$ from its root. When $i\ge1$, $b\ge16$ and $d_i\ge1024$, so the leaf sets of the two children are at distance at least $d_i/2-2(d_{i-1}+8)\ge d_i/4$. Hence a ball of radius $h$ sees at most $2^i$ leaves, where $i$ is the smallest nonnegative integer with $d_{i+1}>8h$; if $i\ge j$ we take the trivial bound. Therefore the set of leaf slots satisfies the sparseness condition, provided only that a sufficiently large $L$ has been fixed in advance. For each level $i$ root there are at most $C d_i^3$ choices of the second child root, so the total number of leaf sets with a fixed root is at most
$$
\prod_{i=1}^j(Cd_i^3)^{2^{j-i}}\le C_b^{2^j}.
$$
Taking $d_j\le d<d_{j+1}$, the induction hypothesis and the union bound give the stated stretched-exponential tail, with the constant increased for small $d$. For all sites at distance $r>10R$ from the anchor point, substituting $d=(1+r)^{\nu_0}$ and summing shows that the probability that the second regularity condition alone fails is at most $C e^{-cR^{\gamma\nu_0}}$.

The integrals in the induction involve times off the grid. If there is no actual transposition between a given deterministic time and the grid point preceding it, the obstacle status of the slots is the same, because the time seam is already in the grid. Hence the total probability of irregularity is at most
$$
\Delta=C R^3 p^6+C e^{-cR^{\gamma\nu_0}}+p^6 .
$$
This additional term is used only within the current induction. After the induction has been completed, any specified query time can be listed directly as a grid point, so the second condition still retains its separate stretched-exponential tail, without $p^6$.


### A.4  Multi-source energy comparison closes the induction

Take $R=\lceil C_0\beta\rceil$, with $C_0$ as in §1.3. We keep the $U,Q,\eta_0,f,g,e_g$ of that section; $m=|T_0|$ may now grow with the volume. By A.1–A.2,
$$
mr\le \mathbb E_{P'}[\langle\eta_0,Q\eta_0\rangle+
\langle(U+U^*)\eta_0,g\rangle-e_g].
$$
Localize the forward or backward propagation from each source $j$ in its own $R$ ball; the expected loss of mass is at most $Ce^{-c\beta}$. For each source, the probability that the total irregular duration exceeds $\beta/100$ is at most $100\Delta$. Each source pays each of these two costs at most once, because the target functions $\eta_0,g$ and their later-stage propagations have supremum at most one. By the midpoint splitting of §1.3 a single entry of the remaining full propagation is $C\beta^{-3/2}$, and the corresponding endpoints lie in the $R$ ball and number at most $C R^{\alpha_0}$. Therefore
$$
\mathbb E_{P'}\langle\eta_0,Q\eta_0\rangle
\le C m(\Delta+e^{-c\beta}+R^{\alpha_0}\beta^{-3/2}).
$$

For the cross term, split at a time in the middle third of the period and average. For each source, the expected total cost of localization, bad total duration and irregularity at the splitting time is still at most $C(\Delta+e^{-c\beta})$. For fixed exposure and splitting time, all retained sources share one and the same unlocalized later-stage adjoint function $Y$. Let $\mu_j$ be the localized mass of each retained source at the intermediate time, and $J_j$ the sum of the unit flows of §1.3 weighted by this mass. By the Young inequality of that section, $\|J_j\|_2\le C\beta^{-1/4}$. We now prove
$$
\left\|\sum_j J_j\right\|_2^2\le C m R^{\alpha_0}\beta^{-1/2}.
$$
At most $C R^{\alpha_0}$ sources lie at distance at most $4R$ from a given source $j$, and for these Cauchy applied pair by pair suffices. If two sources are at distance $d>4R$, any support points of the two localized masses are at distance at least $d/2$. The self-convolution of the unit-flow envelope $(1+|x|)^{-1.99}$ at this distance is at most $C d^{-0.98}$, as is seen by splitting into the balls of half the distance around the two ends and the remaining doubling annuli and summing. Both masses are at most one, so the same bound controls the absolute pairing of this pair of flows. For each source, group the far sources by $2^a R$; the sum is at most $C R^{\alpha_0-0.98}$, which suffices. This proves the bound on the sum of the flows.

Hence at each splitting time the sum of the retained pairings is at most
$C\sqrt{m R^{\alpha_0}}\beta^{-1/4}\sqrt{\mathcal E(Y)}$. After averaging in time, the energy-loss formula of §1.3 gives
$C\sqrt{m R^{\alpha_0}}\beta^{-3/4}\sqrt{e_g}$. Adding the two directions and absorbing $e_g$, we obtain that
$$
r\le C(\Delta+e^{-c\beta}+R^{\alpha_0}\beta^{-3/2})
\le C(\beta^{-4.8}+\beta^{-1.49})\le p/2
$$
holds uniformly for sufficiently large $\beta$. Here $\Delta\le C\beta^{-4.8}+Ce^{-c^\prime\beta^{\gamma\nu_0}}$. With $b$ fixed, $\gamma\nu_0>0$, so we can choose $\beta_0$ such that $c^\prime\beta^{\gamma\nu_0}\ge4.8\log\beta$ for all $\beta\ge\beta_0$, and then increase the threshold so that the last step of the above display holds. Using A.1 closes (A1). All constants are independent of the grid size, the volume and $m$. By A.3 the geometric probability bounds of §1.2 can be used for any deterministic pin set and at any deterministic time. By §1.3 we then obtain (1) for any fixed order, without requiring sparseness.
