# PC-1972: UV-Safe $\mathrm{PG}(2,q)$ Gauge–Yukawa Fixed Points with Finite Flavor Stabilizer, 2-Loop Persistence, Moduli-Lifting, and Stability Theorems

**Classification:** Partial result (rigorous analytical proofs, exact rational/SymPy identities, 80-dps `mpmath.iv` Krawczyk interval certificates, independent C++17 verification, and primary-source audit).

## Executive Summary

Physics Commons **PC-1972** (`PC-001972`) asks whether, in four-dimensional renormalizable non-Abelian gauge–Yukawa theories with repeated fermion or scalar representations and positive-dimensional effective flavor group $G_F$, every perturbatively controlled interacting fixed point of the two-loop gauge and one-loop Yukawa beta functions (keeping all gauge-invariant Yukawa tensor components) must retain a positive-dimensional flavor stabilizer.

The accepted Grade-B submission **#3259** (Qian & Yu, `bfe3f4378ae726166d6cf1ddd3e3377c632b07ab`) answered this negatively using an **IR Banks–Zaks** $\mathrm{SO}(13)$ theory with $n=60$ Weyl vectors and $n_S=2$ neutral real scalars ($\alpha_* = 131/606466$, $y^2/g^2 = 12/131$). The verification report on #3259 explicitly recorded three open limitations: (i) `check.py` hardcoded `'continuous stabilizer dimension 0'` instead of computing matrix rank; (ii) the fixed point is non-isolated (continuous moduli of inequivalent fixed points) and is an IR Banks–Zaks point rather than a UV asymptotically safe point; and (iii) persistence beyond two-loop gauge / one-loop Yukawa was not addressed.

This **partial result** is 100% disjoint from #3259 and resolves those open questions while adding general theorems:

1. **Theorem 1 (Exact UV-safe $\mathrm{PG}(2,q)$ family at 2-1-0 order):** An infinite family of anomaly-free four-dimensional $SU(N_c)$ **UV asymptotically safe** ($b_0 < 0$, $b_1^{\mathrm{gauge}} < 0$, $b_1^{\mathrm{tot}} > 0$) gauge–Yukawa fixed points built from the point–line incidence geometry of the finite projective plane $\mathrm{PG}(2,q)$ ($q \ge 7$ prime power, $N_F = q^2+q+1$ Dirac fundamentals, $n_S = N_F^2 + q^2 N_F$ neutral real scalars), with exact closed-form rational couplings, **proved 0-dimensional (finite) flavor stabilizer** in $G_F = (U(N_F)_L \times U(N_F)_R \times SO(n_S))/U(1)_B$, and parametric weak-coupling control ($b_0 = -2/3$, $N_c\alpha_* = O(11^{-2m}) \to 0$ along $q = 11^m$).
2. **Theorem 2 ($PGL(3,q)$ all-loop invariance & exact 3-2-0 persistence):** Proof that the two-coupling Yukawa subspace $(y_1, y_2)$ is invariant under RG flow to all loop orders; exact symbolic verification of Luo–Wang–Xiao (`hep-ph/0211440`) Eq. (35) and Pickering–Gracey–Jones (`hep-ph/0104247`) Eq. (33) (`thrloopspole`) against Litim–Sannino (`arXiv:1406.2337`), TVZ 3-loop QCD, and SM 2-loop top Yukawa (all differences identically `0`); Krawczyk-certified exact **3-2-0** UV-safe fixed points for $q = 19, 25, 29, 31, 121$ (plus explanation of the $\epsilon_{\max}(3\text{-}2\text{-}0) \in (0.030, 0.035)$ merger); and a separately labeled **hybrid 3-2-1** check using the leading-$1/q$ Litim–Sannino single-trace quartic proxy $\alpha_h$.
3. **Theorem 3 (General bipartite UV-safety threshold):** Exact necessary and sufficient condition $\rho = d/N_F > 3/22$ (equivalently $n_S/N_F^2 > 25/22$) for perturbative UV asymptotic safety in the Veneziano limit of the $d$-regular bipartite $SU(N_c)$ family.
4. **Theorem 4 (Complete audit of #3259 + minimal IR $\mathrm{SO}(5)$, $n=16$ trivial-line-set fixed point):** Computed stabilizer rank (`3601/3601`), exact finite stabilizer orders ($2^{62}$ in $(U(60)\times SO(2))/\mathbb{Z}_2$ and $2^{60}$ in $(SU(60)\times SO(2))/\mathbb{Z}_2$), full 7320-dimensional Yukawa stability spectrum and 5×5 quartic stability matrix, exact diagonal moduli-space dimension $(n-n_S-1)(n_S-1)$ and $m=4$ lifting from $n-3$ to $n-5$ at 1-loop quartic + 2-loop Yukawa, the $n=5,6$ harmonic obstruction proving $n=7$ is minimal for trivial line-set stabilizer in $O(2)$, an explicit `5+11` $\mathrm{SO}(5)$, $n=16$ realization, and certified exact **3-2-1** persistence for $\mathrm{SO}(13)$ ($n=60$), $\mathrm{SO}(5)$ ($n=16$), and $\mathrm{SO}(101)$ ($n=544$).

**Honest non-claims:** We do **not** solve the full multi-orbit $PGL(3,q)$-invariant 1-loop scalar quartic system $\beta_{\lambda_{abcd}}^{(1)}=0$ at finite $q$, do **not** prove nonperturbative UV completeness or Borel summability, and do **not** classify all four-dimensional gauge–Yukawa fixed points with discrete flavor stabilizers.

---

## Conventions and Field-Theory Equations

We follow Luo, Wang, and Xiao (`hep-ph/0211440`, *Phys. Rev. D* 67, 065019 (2003)) with real scalars $\phi_a$ ($a=1,\dots,n_S$), two-component left-handed Weyl fermions $\psi_j$, and $\kappa = 1/2$:
$$\mathcal{L}_0 = -\tfrac{1}{4} F_{\mu\nu}^A F^{A\mu\nu} + \tfrac{1}{2} D^\mu\phi_a D_\mu\phi_a + i\psi_j^\dagger \sigma^\mu D_\mu\psi_j - \tfrac{1}{2}\left(Y_{jk}^a \psi_j \zeta \psi_k \phi_a + \mathrm{h.c.}\right) - \tfrac{1}{4!}\lambda_{abcd}\phi_a\phi_b\phi_c\phi_d.$$
For neutral scalars ($\theta^A = 0$, $C_2(S) = 0$, $S_2(S) = 0$), the two-loop gauge and one-loop Yukawa beta functions (`hep-ph/0211440` Eqs. (19), (30)–(34), e-print numbering) are
$$\beta(g) = -\frac{g^3}{(4\pi)^2}\left[\frac{11}{3}C_2(G) - \frac{2}{3}S_2(F)\right] - \frac{g^5}{(4\pi)^4}\left[\frac{34}{3}C_2(G)^2 - \left(2C_2(F) + \frac{10}{3}C_2(G)\right)S_2(F)\right] - \frac{g^3}{(4\pi)^4} Y_4(F),$$
where $Y_4(F) = d(G)^{-1}\mathrm{Tr}[C_2(F) Y^a Y^{\dagger a}]$, and
$$\beta_I^a = \tfrac{1}{2}\left[Y_2^\dagger(F) Y^a + Y^a Y_2(F)\right] + 2 Y^b Y^{\dagger a} Y^b + Y^b Y_2^{ab}(S) - 3 g^2 \{C_2(F), Y^a\},$$
with $Y_2(F) = Y^{\dagger a} Y^a$ and $Y_2^{ab}(S) = \frac{1}{2}\mathrm{Tr}(Y^{\dagger a} Y^b + Y^{\dagger b} Y^a)$. Note the convention $\beta_g = -g\alpha[b_0 + (b_1^{\mathrm{gauge}} + b_1^{\mathrm{Yuk}})\alpha]$ with $\alpha = g^2/(16\pi^2)$:
- **IR Banks–Zaks fixed point:** $b_0 > 0$, $b_1^{\mathrm{gauge}} < 0$, $b_1^{\mathrm{tot}} = b_1^{\mathrm{gauge}} + b_1^{\mathrm{Yuk}} < 0$.
- **UV asymptotically safe fixed point:** $b_0 < 0$ (infrared free at Gaussian!), $b_1^{\mathrm{gauge}} < 0$, and $b_1^{\mathrm{tot}} = b_1^{\mathrm{gauge}} + b_1^{\mathrm{Yuk}} > 0$ (Yukawas flip the sign of the effective two-loop gauge coefficient).

Notice that the SM top-Yukawa convention is recovered exactly: for one complex Higgs doublet component $M^h = (y_t/\sqrt{2})I_{N_c}$, $Y_2^{hh}(S) = 2 N_c (y_t^2/2) = N_c y_t^2 = 3 y_t^2$. In addition, for $N_f$ Dirac fermions and a single real scalar $M^h = y I_1$, we get $Y_2^{hh}(S) = 2$, $Y_2(F) = 1$, $2\cdot\text{vertex} = 2$, giving $\beta_y^I = 5 y^3$, matching the GNY fixed point $y^2 = \varepsilon/(N+6)$ at $N = 4N_D = 4$ in Pannell & Stergiou (`arXiv:2305.14417v4`).

For $SU(N_c)$ with $N_F$ Dirac fundamentals ($\psi_L^p \in \mathbf{N_c}$, $\psi_R^q \in \overline{\mathbf{N_c}}$, $p,q=1,\dots,N_F$) and $n_S$ gauge-singlet real scalars $\phi_a$, all gauge-invariant Yukawa matrices take the block-symmetric form
$$Y^a = \begin{pmatrix} 0 & M^a \otimes I_{N_c} \\ (M^a)^\top \otimes I_{N_c} & 0 \end{pmatrix}, \qquad M^a \in \mathrm{Mat}_{N_F}(\mathbb{C}).$$
There are no perturbative gauge anomalies (vectorlike representation) and $\pi_4(SU(N_c)) = 0$ for all $N_c \ge 3$ (no Witten anomaly). Here $C_2(G) = N_c$, $C_2(F) = (N_c^2-1)/(2N_c)$, $d(G) = N_c^2-1$, $S_2(F) = 2 N_F \cdot \frac{1}{2} = N_F$, and $Y_2^{ab}(S) = 2 N_c \mathrm{Re}\,\mathrm{Tr}(M^{a\dagger} M^b)$.

---

## Theorem 1: Exact UV-Safe $\mathrm{PG}(2,q)$ Family with Finite Flavor Stabilizer

**Setup.** Let $q$ be any prime power, and let $\mathrm{PG}(2,q)$ be the projective plane of order $q$ with $N_F = q^2 + q + 1$ points (indexed by $p$) and $N_F$ lines (indexed by $\ell$). Let $A \in \{0,1\}^{N_F \times N_F}$ be the point–line incidence matrix ($A_{p\ell} = 1$ iff $p \in \ell$), satisfying
$$A \mathbf{1} = A^\top \mathbf{1} = (q+1)\mathbf{1}, \qquad A A^\top = A^\top A = q I_{N_F} + J_{N_F}.$$
Partition the $N_F^2$ pairs $(p,\ell)$ into the **anti-flags** $\mathcal{P} = \{(p,\ell) : A_{p\ell} = 0\}$ ($d = q^2$ per row and per column) and the **flags** $\overline{\mathcal{P}} = \{(p,\ell) : A_{p\ell} = 1\}$ ($q+1$ per row and per column). Introduce $n_S = N_F^2 + q^2 N_F = 2N_F^2 - (q+1)N_F$ neutral real scalars:
- For each anti-flag $e = (p,\ell) \in \mathcal{P}$: two real scalars $\phi_e^R, \phi_e^I$ with $M^{R,e} = y_1 E_{p\ell}$ and $M^{I,e} = i y_1 E_{p\ell}$.
- For each flag $f = (p,\ell) \in \overline{\mathcal{P}}$: one real scalar $\phi_f^R$ with $M^{R,f} = y_2 E_{p\ell}$.

Here $y_1, y_2 > 0$, and $E_{p\ell}$ is the matrix unit with $1$ at $(p,\ell)$ and $0$ elsewhere.

**Part (a) — Exact vanishing of all $2 n_S N_F^2$ real components of $\beta_{Y^a}^I$.**
No symmetry restriction is imposed on allowed perturbations. Evaluating each term directly:
1. $Y_2(F_L) = \sum_a M^a M^{a\dagger} = \mathrm{diag}_p\left(2 d y_1^2 + (N_F - d) y_2^2\right) = Y_2^{(0)} I_{N_F}$ and identically $Y_2(F_R) = Y_2^{(0)} I_{N_F}$, where $Y_2^{(0)} = 2 d y_1^2 + (N_F - d) y_2^2$.
2. $Y_2^{ab}(S) = 2 N_c \mathrm{Re}\,\mathrm{Tr}(M^{a\dagger} M^b)$ is strictly diagonal, with eigenvalue $2 N_c y_1^2$ on anti-flag scalars ($R,e$ and $I,e$) and $2 N_c y_2^2$ on flag scalars ($R,f$). Off-diagonal $(R,e)-(I,e)$ terms vanish because $\mathrm{Re}(i y_1^2) = 0$.
3. The vertex sum $\sum_b M^b M^{a\dagger} M^b$ only receives contributions from $b$ sharing the same $(p,\ell)$ entry as $a$:
   - For $a \in \mathcal{P}$: $(y_1^2 + (i y_1)^2) M^a = 0$ (exact cancellation between $\phi_e^R$ and $\phi_e^I$!).
   - For $a \in \overline{\mathcal{P}}$: $y_2^2 M^a$.

Thus $\beta_I^a = 0$ holds identically as a full matrix equation for all $a = 1,\dots,n_S$ iff
$$Y_2^{(0)} + 2 N_c y_1^2 = 6 C_2(F) g^2, \qquad Y_2^{(0)} + (2 N_c + 2) y_2^2 = 6 C_2(F) g^2.$$
Subtracting yields the exact ratio
$$\frac{y_1^2}{y_2^2} = \frac{N_c + 1}{N_c} > 1,$$
and the unique positive solution
$$\frac{y_1^2}{g^2} = \frac{3(N_c+1)(N_c^2-1)}{N_c\,[N_F N_c + 2N_c^2 + q^2 N_c + 2N_c + 2q^2]}, \qquad \frac{y_2^2}{g^2} = \frac{3(N_c^2-1)}{N_F N_c + 2N_c^2 + q^2 N_c + 2N_c + 2q^2}.$$
Verified symbolically in SymPy and directly on all matrices of $\mathrm{PG}(2,2)$ (`max_res = 8.88e-16` in Python, `< 1e-16` in C++17) and $\mathrm{PG}(2,3)$ (`< 1e-16` in C++17).

**Part (b) — Exact UV asymptotic safety and weak-coupling limit.**
Choose $N_c = \lfloor (2N_F - 1)/11 \rfloor$. Then $b_0 = (11 N_c - 2 N_F)/3 < 0$ (infrared free at the Gaussian fixed point!) and $b_1^{\mathrm{gauge}} = \frac{34}{3}N_c^2 - (2C_2(F) + \frac{10}{3}N_c)N_F < 0$. The Yukawa contribution is $b_1^{\mathrm{Yuk}} = Y_4(F)/g^2 = N_F Y_2^{(0)}/g^2 > 0$. For every prime power $q \ge 7$ (checked explicitly for $q = 7, 8, 9, 11, 13, 16, 17, 19, 23, 25, 29, 31, 121$ in exact rational arithmetic in both Python `Fraction` and C++17 `__int128`), $b_1^{\mathrm{tot}} = b_1^{\mathrm{gauge}} + b_1^{\mathrm{Yuk}} > 0$, giving $\alpha_* = -b_0/b_1^{\mathrm{tot}} > 0$.

For the infinite sequence of prime powers $q = 11^m$ ($m = 1, 2, 3, \dots$), $N_F = 11^{2m} + 11^m + 1 \equiv 1 \pmod{11}$, so $N_c = (2N_F - 2)/11 = 2\cdot 11^{2m-1} + 2\cdot 11^{m-1}$ is an exact integer with
$$b_0 = -\frac{2}{3} \quad (\text{identically for all } m \ge 1), \qquad \frac{b_1^{\mathrm{tot}}}{N_c^2} = \frac{19}{13} + O(q^{-1}), \qquad N_c \alpha_* = \frac{26}{57 N_c} + O(N_c^{-2}) = O(11^{-2m}) \to 0.$$
Every loop-expansion parameter $N_c \alpha_*$, $N_c y_{1,2}^2/(4\pi)^2$, and $N_F y_{1,2}^2/(4\pi)^2$ tends uniformly to zero as $m \to \infty$ (with $q=121$, $N_c=2684$ already reaching $N_c \alpha_* = 1.711\times 10^{-4}$).

**Part (c) — Exact proof that $\dim \mathrm{Stab}_{G_F}(Y) = 0$ (finite stabilizer) for all $q \ge 2$.**
The kinetic flavor group acting on $(\psi_L, \psi_R, \phi)$ is $\widetilde{G}_F = U(N_F)_L \times U(N_F)_R \times SO(n_S)$, acting by $\delta M^a = \alpha_L M^a + M^a \alpha_R^\top + \omega_{ab} M^b$ with $\alpha_L^\dagger = -\alpha_L$, $\alpha_R^\dagger = -\alpha_R$, and $\omega^\top = -\omega$ (real). The kernel acting trivially on all allowed $M^a \in \mathrm{Mat}_{N_F}(\mathbb{C})$ is the baryon-number subgroup $U(1)_B = \{(e^{i\theta}I_{N_F}, e^{-i\theta}I_{N_F}, I_{n_S})\}$ (dim 1), so $G_F = \widetilde{G}_F / U(1)_B$ has positive dimension $2N_F^2 + \frac{1}{2}n_S(n_S-1) - 1$.

Suppose $(\alpha_L, \alpha_R, \omega) \in \mathrm{Lie}(\widetilde{G}_F)$ stabilizes $M^a$ ($\delta M^a = 0$ for all $a$):
1. **Off-diagonal $\alpha_L$ vanishes:** Take any distinct rows $p \ne i$. Because $A A^\top = qI + J$, row $p$ and row $i$ share only $1$ flag while each has $q+1 \ge 3$ flags. Hence there exists a column $c$ with $A_{pc} = 1$ (flag, $y_2$) and $A_{ic} = 0$ (anti-flag, $y_1$). Write $(\alpha_L)_{pi} = r + i s$ ($r, s \in \mathbb{R}$), so $(\alpha_L)_{ip} = -r + i s$, and write $\omega_R = \omega_{(R,pc),(R,ic)}$ and $\omega_I = \omega_{(R,pc),(I,ic)}$ (real).
   - Reading the $(i,c)$ entry of $\delta M^{R,(pc)} = 0$ gives $(-r + i s) y_2 + (\omega_R + i \omega_I) y_1 = 0$.
   - Reading the $(p,c)$ entry of $\delta M^{R,(ic)} = 0$ (noting there is no imaginary partner scalar on the flag $(p,c) \in \overline{\mathcal{P}}$ and $\omega_{(R,ic),(R,pc)} = -\omega_R$) gives $(r + i s) y_1 - \omega_R y_2 = 0$.
   - Taking real parts of both equations yields $-r y_2 + \omega_R y_1 = 0$ and $r y_1 - \omega_R y_2 = 0$; the determinant is $y_2^2 - y_1^2 \ne 0$ (since $y_1^2/y_2^2 = (N_c+1)/N_c > 1$), forcing $r = \omega_R = 0$.
   - Taking the imaginary part of the first equation gives $s y_2 + \omega_I y_1 = 0$, while the real part of the $(p,c)$ entry of $\delta M^{I,(ic)} = 0$ (using $M^{I,(ic)} = i y_1 E_{ic}$ and $\omega_{(I,ic),(R,pc)} = -\omega_I$) gives $-s y_1 - \omega_I y_2 = 0$. The determinant is $y_1^2 - y_2^2 \ne 0$, forcing $s = \omega_I = 0$.
   Thus $(\alpha_L)_{pi} = 0$ for all $p \ne i$.
2. **Off-diagonal $\alpha_R$ vanishes:** By point–line duality ($A^\top A = qI + J$), identical reasoning forces $(\alpha_R)_{qj} = 0$ for all $q \ne j$.
3. **Diagonal $\alpha_L, \alpha_R$ lie in $U(1)_B$:** Write $(\alpha_L)_{pp} = i\theta_p$ and $(\alpha_R)_{qq} = i\tilde{\theta}_q$ ($\theta_p, \tilde{\theta}_q \in \mathbb{R}$). On every flag $f = (p,q) \in \overline{\mathcal{P}}$, there is no $I$-scalar partner and $\omega_{ff} = 0$, so the $(p,q)$ entry of $\delta M^{R,f} = 0$ gives $\theta_p + \tilde{\theta}_q = 0$. Because every pair of distinct points in $\mathrm{PG}(2,q)$ lies on a common line (and every line contains $q+1 \ge 3$ points), the flag bipartite graph is connected (diameter 3). Therefore $\theta_1 = \cdots = \theta_{N_F} = -\tilde{\theta}_1 = \cdots = -\tilde{\theta}_{N_F} = c$, which lies in $\mathrm{Lie}(U(1)_B)$!
4. **All $\omega_{ab} = 0$:** With $(\alpha_L, \alpha_R) \in \mathrm{Lie}(U(1)_B)$, the stabilizer condition reduces to $\sum_b \omega_{ab} M^b = 0$. Because $\{M^a\}_{a=1}^{n_S}$ are mutually orthogonal and nonzero under $\mathrm{Re}\,\mathrm{Tr}(M^{a\dagger} M^b)$, this forces $\omega = 0$.

Hence $\mathfrak{stab}_{\mathfrak{g}_F}(Y) = \{0\}$. Since $G_F$ is compact, $\mathrm{Stab}_{G_F}(Y)$ is a closed 0-dimensional subgroup and is therefore **strictly finite** for all prime powers $q \ge 2$. Removing the anomalous axial $U(1)_A$ from $G_F$ only shrinks $\mathrm{Stab}_{G_F}(Y)$, preserving finiteness. (In fact, $\mathrm{Stab}_{G_F}(Y)$ contains the finite collineation group $P\Gamma L(3,q)$ and discrete sign flips $\mathbb{Z}_2^{2N_F-2}$.)

*Independent matrix check on $\mathrm{PG}(2,2)$ ($N_F=7$, $n_S=77$, $N_c=3$):* The reduced Schur-complement stabilizer matrix of size $10{,}549 \times 98$ has exact computed rank `97`, nullity `1` (matching $\dim U(1)_B = 1$), smallest nonzero singular value `0.7651935`, next singular value `2.023e-16` (Python SVD) — independently reproduced by Householder QR in C++17 (`rank = 97`, `nullity = 1`).

*Remark on 1-loop phase flat directions:* At one-loop Yukawa order, shifting the phases of flag matrices $M^{R,f} \to e^{i\alpha_f} M^{R,f}$ preserves $Y_2(F)$, $Y_2(S)$, and the vertex term, giving $N_F(q+1) - (2N_F-1) = N_F(q-1)+1$ phase zero modes beyond the $G_F$ Goldstones. At one-loop quartic order, the fermion box $H_{abcd}$ depends on plaquette fluxes $\cos(\alpha_{p_1q_1}-\alpha_{p_1q_2}+\alpha_{p_2q_2}-\alpha_{p_2q_1})$ for 4-cycles touching $\overline{\mathcal{P}}$, which lifts generic phase shifts away from CP-conserving loci.

---

## Theorem 2: Exact $PGL(3,q)$ All-Loop Invariance and 3-2-0 (plus Hybrid 3-2-1) Persistence

Because $PGL(3,q)$ acts transitively on **all flags** $\overline{\mathcal{P}}$ and transitively on **all anti-flags** $\mathcal{P}$ (it is transitive on ordered triples of non-collinear points, and on pairs $(p,\ell)$ with $p\in\ell$ or $p\notin\ell$), and the discrete sign flips $\mathbb{Z}_2^{2N_F-1}$ plus CP ($\phi_e^I \to -\phi_e^I$) forbid mixing across distinct $(p,\ell)$ entries or between $R$ and $I$ on $\mathcal{P}$, the two-coupling Yukawa subspace $(y_1, y_2)$ is **exact and closed under RG flow at every loop order** (1-loop, 2-loop, 3-loop, and beyond).

We verified this closure directly on all 77 matrices of $\mathrm{PG}(2,2)$ for the pure-Yukawa 2-loop terms of Luo–Wang–Xiao (`hep-ph/0211440` Eq. (35)), obtaining exact proportionality to $Y^a$ with `max_err = 3.553e-15` and exactly two distinct coefficients (`-47.916686` on anti-flag scalars $\mathcal{P}$, `-50.446391` on flag scalars $\overline{\mathcal{P}}$ at the exact $N_c=3$ fixed-point couplings).

### Exact Cross-Checks of Two-Loop Yukawa and Three-Loop Gauge Beta Functions

We evaluate every coefficient of Luo–Wang–Xiao (`hep-ph/0211440` Eq. (35), 2-loop Yukawa) and Pickering–Gracey–Jones (`hep-ph/0104247` Eq. (33) / `thrloopspole`, 3-loop gauge, with $C_2(S)=S_2(S)=0$) on the general $d$-regular bipartite family $(y_1, y_2)$ with $Y_2^{(0)} = 2dy_1^2 + (N_F-d)y_2^2$ and $S_2^{(y)} = 2dy_1^4 + (N_F-d)y_2^4$. In SymPy, we verify **exact symbolic zero difference** against four independent benchmarks:
1. **Litim–Sannino (`arXiv:1406.2337` Eq. (34)) 2-loop Yukawa** ($\Delta\beta_y^{(2)}$ at $d=N_F, y_2=0, N_F=(\frac{11}{2}+\epsilon)N_c, N_c\to\infty$): difference `= 0` across $(20\epsilon-93)/6$, $(49+8\epsilon)$, and $-(\frac{385}{8}+\frac{23}{2}\epsilon+\frac{1}{2}\epsilon^2)$.
2. **Litim–Sannino (`arXiv:1406.2337` Eq. (34)) 3-loop gauge** ($\Delta\beta_g^{(3)}$): difference `= 0` across $(\frac{701}{6}+\frac{53}{3}\epsilon-\frac{112}{27}\epsilon^2)$, $-\frac{27}{8}(11+2\epsilon)^2$, and $\frac{1}{4}(11+2\epsilon)^2(20+3\epsilon)$.
3. **Tarasov–Vladimirov–Zharkov (1980) 3-loop QCD** ($N_c=3, y_1=y_2=0$, arbitrary $n_f$): $b_2 = \frac{2857}{2} - \frac{5033}{18}n_f + \frac{325}{54}n_f^2$, difference `= 0`.
4. **Standard Model 2-loop top Yukawa** ($SU(3)$, $C_F=4/3, C_A=3, S_2(F)=6$, $Y_2(t_L)=1, Y_2(t_R)=2, Y_2(S)=3$): $+36 g_3^2 y_t^2$ and $-108 g_3^4$, exact match, plus direct $SU(3)$ Gell-Mann matrix verification of $H_{2t}^a = 2 C_F Y_2(F) Y^a$ (`err = 4.441e-16`).

### Certified Exact 3-2-0 UV-Safe Fixed Points ($\lambda = 0$, Krawczyk `mpmath.iv` at 80 dps)

All results below solve the exact finite-$(N_c, q)$ 3-loop gauge + 2-loop Yukawa equations in normalized couplings $\alpha_g = N_c g^2/(4\pi)^2$, $\alpha_1 = 2N_c y_1^2/(4\pi)^2$, $\alpha_2 = 2N_c y_2^2/(4\pi)^2$, with residual $\le 8.93\times 10^{-76}$ and a **rigorous Krawczyk interval-arithmetic contraction proof** in `mpmath.iv` on the ball of radius $r = 10^{-40}$ (`krawczyk_bound <= 1.58e-74`, cross-checked against independent C++17 `long double` Newton to `1.735e-17`):

| $q$ | $N_F$ | $N_c$ | $\epsilon$ | $\alpha_g^{(2\text{-}1\text{-}0)}$ | $\alpha_g^{(3\text{-}2\text{-}0)}$ | $\alpha_1^{(3\text{-}2\text{-}0)}$ | $\alpha_2^{(3\text{-}2\text{-}0)}$ | Residual (80 dps) | Krawczyk bound ($r=10^{-40}$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 19 | 381 | 69 | 0.021739 | 0.0105734832 | 0.0134268134 | 0.0063622749 | 0.0062688650 | `1.28e-80` | `4.14e-76` |
| 25 | 651 | 118 | 0.016949 | 0.0081110731 | 0.0095145456 | 0.0044778699 | 0.0044394988 | `1.07e-80` | `4.53e-76` |
| 29 | 871 | 158 | 0.012658 | 0.0060036226 | 0.0066880560 | 0.0031375655 | 0.0031175591 | `2.12e-79` | `5.51e-76` |
| 31 | 993 | 180 | 0.016667 | 0.0079220351 | 0.0092363573 | 0.0043318630 | 0.0043074699 | `3.98e-81` | `4.57e-76` |
| 121 | 14763 | 2684 | 0.000373 | 0.0001710521 | 0.0001714836 | 0.0000794266 | 0.0000793971 | `8.93e-76` | `1.58e-74` |
- Every certified point has **exactly one UV-relevant eigenvalue** ($\vartheta_1 < 0$) and **two UV-irrelevant eigenvalues** ($\vartheta_2, \vartheta_3 > 0$, where the new smaller irrelevant exponent corresponds to the $y_1 - y_2$ splitting mode, confirming $(y_1, y_2)$ is an isolated UV-safe attractor within the $PGL(3,q)$-invariant gauge–Yukawa plane).
- As in pure Litim–Sannino 3-2-0 (where we verify the real positive fixed point exists at $\epsilon = 0.025, 0.030$ and disappears by $\epsilon = 0.035$), the $\lambda = 0$ `PG(2,q)` 3-2-0 branch disappears above $\epsilon_{\max} \approx 0.031$ (so $q = 11$ with $\epsilon = 1/24 \approx 0.0417$, $q=13$ with $\epsilon = 1/22$, and $q=23$ with $\epsilon = 0.030$ lie near or above that $\lambda=0$ boundary).

### Separately Scoped Hybrid 3-2-1 Check (LS-Leading Single-Trace Quartic Proxy)

To test the qualitative effect of turning on a positive single-trace quartic coupling $\alpha_h$ without solving the full multi-orbit $PGL(3,q)$ quartic system, we couple the exact finite-$(N_c,q)$ 3-loop gauge + 2-loop Yukawa equations to the leading-$1/q$ Litim–Sannino single-trace quartic proxy (`-4(N_F/N_c)\alpha_{1,2}\alpha_h + 2\alpha_h^2` in $\beta_{Y_{1,2}}^{II}$ and $\beta_h = -2(N_F/N_c)\langle\alpha^2\rangle + 4\alpha_h(\langle\alpha\rangle + 2\alpha_h)$). This hybrid system admits Krawczyk-certified positive fixed points for $q = 11, 13, 16, 19, 23, 25, 29, 31, 121$ (with one relevant and three irrelevant eigenvalues). **Caveat:** this hybrid check is **not** an exact finite-$q$ solution of the full tensor $\beta_{\lambda_{abcd}}^{(1)}=0$; solving the multi-orbit $PGL(3,q)$ quartic system at finite $q$ remains open.

---

## Theorem 3: General Bipartite Threshold for 4D UV Asymptotic Safety

Consider $SU(N_c)$ with $N_F$ Dirac fundamentals and any $d$-regular bipartite graph $\mathcal{P} \subset \{1,\dots,N_F\}^2$ (2 real scalars on $\mathcal{P}$ with coupling $y_1$, 1 real scalar on $\overline{\mathcal{P}}$ with coupling $y_2$), giving $n_S = N_F^2 + d N_F$ neutral real scalars. At $N_F = \frac{11}{2} N_c$ and $d = \rho N_F$ ($\rho \in (0,1]$), SymPy establishes the exact Veneziano limit:
$$\lim_{N_c\to\infty} \frac{b_1^{\mathrm{tot}}}{N_c^2} = \frac{2(22\rho - 3)}{11\rho + 15}.$$
Therefore, perturbative UV asymptotic safety ($b_1^{\mathrm{tot}} > 0$) holds in the Veneziano limit **if and only if**
$$\rho = \frac{d}{N_F} > \frac{3}{22} \iff \frac{n_S}{N_F^2} > \frac{25}{22}.$$
The two endpoints reproduce real-scalar Litim–Sannino ($\rho = 0$, $n_S = N_F^2$, $b_1^{\mathrm{tot}}/N_c^2 = -2/5 < 0$, **not** UV safe) and complex Litim–Sannino ($\rho = 1$, $n_S = 2N_F^2$, $b_1^{\mathrm{tot}}/N_c^2 = +19/13 > 0$, UV safe). Note also that the $\mathrm{PG}(2,q)$ family satisfies $\rho = q^2/(q^2+q+1) \to 1 > 3/22$, and exceeds $3/22$ already for all $q \ge 1$.

*Remark on Pannell–Stergiou (`arXiv:2305.14417v4`) Eq. (2.67):* We tested whether the ungauged positivity inequality $\mathrm{Tr}[(y_i y_j^* + y_j y_i^*)^2] - \mathrm{Tr}(y_i y_j^* y_j y_i^*) \ge 0$ can be violated. For the non-symmetric quaternion matrix set $\{I_2, i\sigma_1, i\sigma_2, i\sigma_3\}$ the analogous combination vanishes identically (equality `0`), but because four-dimensional Majorana/Weyl Yukawa matrices are strictly **symmetric**, that does not yield a counterexample to Eq. (2.67); all tested symmetric families (including $\{I_N/\sqrt{N}, i T_k\}$ for $N=2,\dots,20$) remained strictly positive.

---

## Theorem 4: Complete Audit of #3259 and Minimal Trivial-Line-Set IR $\mathrm{SO}(5)$, $n=16$

Honoring #3259 (Qian & Yu, `bfe3f4378ae726166d6cf1ddd3e3377c632b07ab`), we independently verify its rational fixed point ($\mathrm{SO}(13)$, $n=60$, $n_S=2$, $b_0=1/3$, $b_1^{\mathrm{gauge}}=-4646/3$, $r=12/131$, $\alpha_*=131/606466$) and resolve each gap noted in its verification report:

1. **Computed stabilizer rank (replacing hardcoded string):** On the 120×61 diagonal+$\mathrm{SO}(2)$ block $2 X_{ii} v_i + \omega J v_i = 0$, Python SVD and C++17 Householder QR both yield exact rank `61/61`; combined with the `1770` off-diagonal pairs (all with $\det(v_i, v_j) \ne 0$, contributing rank `2` each = `3540`), the total Lie-algebra rank in $\mathfrak{u}(60)\oplus\mathfrak{so}(2)$ is **`3601/3601`**, nullity `0`, confirming $\dim \mathrm{Stab}_{G_F}(Y) = 0$.
2. **Exact finite stabilizer order (not trivial!):** Checking all rotations $\phi \in [0,\pi)$ and reflections shows #3259's unordered 60-line set has a **$\mathbb{Z}_4$** rotational stabilizer ($\{0^\circ, 45^\circ, 90^\circ, 135^\circ\}$) and `0` reflections in $O(2)$. Including the $2^{60}$ fermion sign flips and the $\phi \to \phi+\pi$ lift ($U \to iU$), modulo the kernel $\mathbb{Z}_2 = \{(\pm I_{60}, I_2)\}$:
   - In $(U(60)\times SO(2))/\mathbb{Z}_2$: $|\mathrm{Stab}_{G_F}(Y)| = 8\cdot 2^{60}/2 = \mathbf{2^{62}} = 4{,}611{,}686{,}018{,}427{,}387{,}904$.
   - In $(SU(60)\times SO(2))/\mathbb{Z}_2$ (removing the anomalous $U(1)_A$): each of the 15 blocks gives a 4-cycle permutation (sign $-1$) and signs $(+1,+1,+1,-1)$ under $R(\pi/4)$, so $\det(U) = (\pm i)^{15}(-1)^{15} = \pm i \ne 1$. Thus the four odd multiples of $\pi/4$ drop out, leaving $|\mathrm{Stab}| = 4\cdot 2^{59}/2 = \mathbf{2^{60}} = 1{,}152{,}921{,}504{,}606{,}846{,}976$.
3. **Full 7320-dimensional Yukawa stability spectrum & 5×5 quartic stability matrix:** For any diagonal real $Y^a_{ij} = y\delta_{ij}v_{ia}$ ($|v_i|=1$, $\sum v_i v_i^\top = (n/2)I_2$) in $SO(N)$ with $n$ Weyl vectors and $n_S=2$ real scalars:
   - Each off-diagonal pair $i<j$ decouples into two $2\times 2$ real blocks with two exact $U(n)$ Goldstones and exact non-Goldstone eigenvalues
     $$\lambda_R(i,j) = (1 + 5\cos\Delta_{ij})y^2, \qquad \lambda_I(i,j) = (1 - 5\cos\Delta_{ij})y^2.$$
     For #3259 (`3540` non-Goldstone off-diagonal modes): `1320` negative, `0` accidental zeros, `2220` positive.
   - Diagonal imaginary ($120$ modes): `60` exact $U(1)^n$ Goldstones (`0`), `60` modes at `-4 y^2`.
   - Diagonal real ($120$ modes): `1` exact $SO(2)$ Goldstone (`0`), **`57` exact moduli (`0`)**, `57` radial modes (`6 y^2`), `2` conjugate pairs solving $\lambda^2 - (6+Nn)\lambda + 3Nn = 0$ (`2.988462` and `783.011538 y^2` for $Nn=780$), and `1` overall scale mode at `(6+Nn) y^2 = 786 y^2`.
   - Total exact Goldstones: `3540 + 60 + 1 = 3601 = n^2 + 1 = dim G_F`.
   - Full 5×5 quartic stability matrix at #3259's two roots of $20t^2 + 2Nnt - \frac{3}{2}Nn = 0$: at $t_+ \approx 0.7429239$, all 5 eigenvalues are strictly positive (IR-attractive); at $t_- \approx -78.7429239$ (unbounded below), all 5 are strictly negative.
4. **Moduli-space dimension & $m=4$ lifting at 1-loop quartic + 2-loop Yukawa:** For general $(n, n_S)$ unit vectors satisfying $\sum_{i=1}^n v_i v_i^\top = (n/n_S)I_{n_S}$, the diagonal moduli dimension modulo $SO(n_S)$ is $(n - n_S - 1)(n_S - 1)$ (giving $n - 3 = 57$ for $n_S = 2, n = 60$). When the fourth harmonic $h_4 = \sum_i \cos(4\theta_i) \ne 0$ (with $m=2$ still zero), the spin-4 quartic beta function $4(2Nn d_4 + 24 d_4 t - 3 h_4) = 0$ forces $d_4 = \frac{3h_4}{2(Nn+12t)} \ne 0$, feeding back into the 2-loop Yukawa beta function (`-2\lambda_{abcd} Y^b Y^{\dagger c} Y^d`, where $e_\theta \cdot (\lambda v^3) = -d_4 \sin(4\theta)$) as a tangential force $+2 d_4 \sin(4\theta_i)$ that lifts the moduli space from $n-3$ to **$n-5$** ($55$ dimensions for $n=60$). For #3259's specific 4-line blocks, harmonics $m=2,4,6,10,12$ vanish while $m=8$ is nonzero ($|h_8| = 56.5203$).
5. **Exact $n=5,6$ harmonic obstruction & minimal trivial-line-set IR $\mathrm{SO}(5)$, $n=16$:** Letting $z_j = e^{2i\theta_j}$, vanishing $m=2,4$ harmonics correspond to $p_1 = p_2 = 0$, hence $e_1 = e_2 = 0$ (and by unit-circle symmetry $e_{n-k} = e_n \bar{e}_k$, $e_{n-1} = e_{n-2} = 0$). For $n=5$, the polynomial collapses to $z^5 + e_5 = 0$ (unique regular pentagon, $D_5$ stabilizer). For $n=6$, it collapses to $z^6 + e_3 z^3 + e_6 = 0$, always a union of two equilateral triangles ($\mathbb{Z}_3$ stabilizer). Thus **$n = 7$** is minimal for trivial line-set stabilizer in $O(2)$. Among simple $SO(N)$ groups with $b_0 > 0, b_1 < 0, n \ge 7$, $\mathrm{SO}(5)$ with $n=16$ Weyl vectors ($b_0=1/3, b_1=-122, r=12/43, \alpha_*=43/15162 \approx 2.836\times 10^{-3}, C_A\alpha_* \approx 0.00851$) is minimal ($SO(4)$ is semisimple). Taking the union of a regular 5-gon and a rotated regular 11-gon ($\phi = 0.07$) gives **trivial line-set stabilizer in all of $O(2)$** (`so2_stab = 1`, `o2_ref = 0`), vanishing harmonics $m=2,4,6,8$, and no accidental $\cos\Delta_{ij}=\pm 1/5$ modes (`min ||cos Δ| - 1/5| > 0.011`).
6. **Certified exact 3-2-1 persistence of $\mathrm{SO}(N)$ IR fixed points (Krawczyk `mpmath.iv`, 80 dps, cross-checked against C++17 to `3.469e-18`):** All three points persist smoothly at 3-loop gauge + 2-loop Yukawa + 1-loop quartic with small negative shifts:

| Model | $\alpha_*^{(2\text{-}1\text{-}1)}$ | $\alpha_*^{(3\text{-}2\text{-}1)}$ | Shift (%) | Residual (80 dps) | Krawczyk bound ($r=10^{-40}$) |
|---|---:|---:|---:|---:|---:|
| $\mathrm{SO}(13)$, $n=60$ (#3259) | `2.1600551391e-04` | `2.1368679520e-04` | `-1.073453` | `2.57e-78` | `2.62e-75` |
| $\mathrm{SO}(5)$, $n=16$ (`5+11`) | `2.8360374621e-03` | `2.7328320753e-03` | `-3.639070` | `4.14e-74` | `2.05e-76` |
| $\mathrm{SO}(101)$, $n=544$ | `2.7136439673e-06` | `2.7102512067e-06` | `-0.125026` | `6.00e-77` | `1.70e-72` |

---

## Primary-Source Audit

Every cited source below was downloaded and inspected directly (arXiv API + Crossref metadata checked; raw `.tex` sources kept strictly in local scratch and excluded from this repository). Checks are strictly split into **`checked_by_calculation`** vs **`manual_reading_only`**:

| Source | Venue / DOI | `checked_by_calculation` | `manual_reading_only` |
|---|---|---|---|
| **Pelaggi, Sannino, Strumia, Vigiani** (`arXiv:1701.01453`) | *Front. Phys.* 5, 49 (2017), `10.3389/fphy.2017.00049` | `beta_g^{(1,2)}, beta_y^{(1)}` LS large-$N$ benchmark values (`y^2/g^2 = 6/13`, `g_*^2 = (26/57)(4\pi)^2\epsilon/N_c`, `u_LS, v_LS` quartic roots) re-derived and matched identically | Poses PC-1972 question verbatim in Appendix (`"Although we don't know whether this is a generic mathematical result..."`) |
| **Luo, Wang, Xiao** (`hep-ph/0211440`) | *Phys. Rev. D* 67, 065019 (2003), `10.1103/PhysRevD.67.065019` | Eqs. (19), (30)–(35), (38)–(43) (e-print numbering) checked identically against SM 2-loop top Yukawa (`+36, -108`), GNY $N=4$, Litim–Sannino 2-loop Yukawa (`diff=0`), and dense `PG(2,2)` matrix evaluation | Sign/Hermiticity differences relative to Machacek–Vaughn for complex fermions (Sec. II–IV) |
| **Pickering, Gracey, Jones** (`hep-ph/0104247`) | *Phys. Lett. B* 510, 347 (2001); 512, 230 (2001), `10.1016/S0370-2693(01)00718-3` | Eq. (33) (`thrloopspole`, e-print numbering) checked identically against TVZ 3-loop QCD (`diff=0` for all $n_f$) and Litim–Sannino 3-loop gauge (`diff=0`) | Background-field derivation and $\gamma_5$/anomaly-cancellation assumptions |
| **Litim & Sannino** (`arXiv:1406.2337`) | *JHEP* 12 (2014) 178, `10.1007/JHEP12(2014)178` | Eq. (34) (`\label{NNLO}`) 2-loop Yukawa and 3-loop gauge matched symbolically to `0`; 3-2-0 ceiling $\epsilon_{\max} \in (0.030, 0.035)$ verified at 80 dps | Phase-diagram interpretation and Weyl consistency ordering |
| **Bond & Litim** (`arXiv:1608.00519`) | *Eur. Phys. J. C* 77, 429 (2017), `10.1140/epjc/s10052-017-4976-5` | Necessary condition $b_1^{\mathrm{tot}} > 0$ verified directly on all $\mathrm{PG}(2,q)$ models | General no-go theorem statements (Tab. of Thms. a–e) |
| **Davies, Herren, Thomsen** (`arXiv:2110.05496`) | *JHEP* 01 (2022) 051, `10.1007/JHEP01(2022)051` | None (used for literature context on 3-loop Yukawa flavor-improvement ambiguity $\upsilon$, which starts at 3-loop Yukawa) | Sec. 2.2 flavor-improved beta function $B_I = \beta_I - (\upsilon g)_I$ |
| **Jack, Osborn, Steudtner** (`arXiv:2301.10903v3`) | *JHEP* 02 (2024) 038, `10.1007/JHEP02(2024)038` | Keyword count check on v3 `.tex`: `gradient=0`, `gauge-Yukawa=0`, `flavor\|flavour=0` | `settled[1]` mischaracterization documented in open challenge `#10847`: paper treats **ungauged** scalar–fermion theories, not gauge–Yukawa gradient flow |
| **Pannell & Stergiou** (`arXiv:2305.14417v4`) | JHEP (accepted per arXiv v3/v4, revised 31 Jul 2026) | Eq. (2.67) (`\label{assumption}`) positivity tested on symmetric $\{I_N/\sqrt{N}, i T_k\}$ ($N=2,\dots,20$, all positive) and non-symmetric quaternion set (equality `0`); keyword check on v4 `.tex`: `Datafiles/` contains only $(N_s, N_f) \in \{1,2,3,4\}^2$ (`N_f=5` occurs `0` times in v4) | Ungauged $d=4-\varepsilon$ scope; `settled[0]` mentions $N_f = 4, 5$, whereas v4 files inspected cover $N_f \le 4$ |
| **Qian & Yu (`#3259`)** | PC-1972 accepted Grade-B, `bfe3f437` | All rational values (`b0=1/3, b1=-4646/3, r=12/131, alpha=131/606466`), computed stabilizer rank (`3601/3601`), exact finite orders (`2^62`, `2^60`), full 7320-dim Yukawa & 5×5 quartic spectra, harmonics, and 3-2-1 persistence | Verified non-overlap and cited verification report limits |

---

## Limitations and Open Questions

1. **Full finite-$q$ scalar quartic sector of $\mathrm{PG}(2,q)$:** Our exact theorems and Krawczyk certificates cover the 2-1-0 and 3-2-0 gauge–Yukawa systems; the 3-2-1 calculation for $\mathrm{PG}(2,q)$ uses the leading-$1/q$ Litim–Sannino single-trace quartic proxy $\alpha_h$ and is not yet an exact solution of the full multi-orbit $PGL(3,q)$-invariant $\beta_{\lambda_{abcd}}^{(1)} = 0$ equations.
2. **All-orders / nonperturbative persistence:** Fixed points here are certified at 2-1-0, 3-2-0, and (for $\mathrm{SO}(N)$) 3-2-1 loop orders in $\overline{\mathrm{MS}}$; nonperturbative existence, Borel summability, and stability of scalar potentials under higher-loop corrections remain open.
3. **Global classification:** Determining the minimum possible gauge group rank, fermion count, and scalar count across *all* simple gauge groups admitting a UV-safe 4D gauge–Yukawa fixed point with discrete (or strictly trivial) flavor stabilizer remains open.
