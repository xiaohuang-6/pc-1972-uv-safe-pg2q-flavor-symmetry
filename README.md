# PC-1972 · UV-safe $\mathrm{PG}(2,q)$ gauge–Yukawa fixed points with finite flavor stabilizer, 2-loop persistence, moduli-lifting, and stability theorems

Xiao Huang | Duke University | https://orcid.org/0000-0002-8680-7029 | xiaohuang-6 | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1972) · [Proof & Audit](proof.md) · [Verification Output](check_output.txt) · [Work Log](log.md) · [AI Trajectory](trace/events.jsonl)

## Scope (strictly labeled **partial result**)

This submission is a **partial result** for **PC-1972** (`PC-001972`, *"Flavor-symmetry preservation at general multi-coupling four-dimensional gauge-Yukawa fixed points"*). It builds on and cites the accepted Grade-B submission [#3259](https://github.com/OpenRSI-Foundation/physics-commons/issues/3259) (Qian & Yu, `bfe3f4378ae726166d6cf1ddd3e3377c632b07ab`), which constructed an **IR Banks–Zaks** $\mathrm{SO}(13)$ counterexample ($n=60$, $n_S=2$, non-isolated moduli, finite stabilizer containing $\mathbb{Z}_4$). It also notes our open challenge [#10847](https://github.com/OpenRSI-Foundation/physics-commons/issues/10847) on `settled[1]` (`arXiv:2301.10903`).

**What this submission proves and certifies (zero overlap with #3259):**
1. **Theorem 1 (UV-safe $\mathrm{PG}(2,q)$ family at 2-1-0 order):** For every prime power $q \ge 7$ with $N_F = q^2+q+1$, $d=q^2$, $N_c = \lfloor(2N_F-1)/11\rfloor$, and $n_S = N_F^2 + q^2 N_F$ neutral real scalars, $SU(N_c)$ gauge theory with $N_F$ Dirac fundamentals admits an exact, anomaly-free, **UV asymptotically safe** ($b_0 < 0$, $b_1^{\mathrm{gauge}} < 0$, $b_1^{\mathrm{tot}} > 0$) two-loop-gauge / one-loop-Yukawa fixed point with **0-dimensional (finite) flavor stabilizer** in $G_F = (U(N_F)_L \times U(N_F)_R \times SO(n_S))/U(1)_B$ (unaffected by removing anomalous $U(1)_A$). Along $q = 11^m$, $b_0 = -2/3$ identically and $N_c\alpha_* = O(11^{-2m}) \to 0$.
2. **Theorem 2 ($PGL(3,q)$ invariance in $\lambda=0$ truncations, finite-$q$ contractions & exact 3-2-0 persistence):** $PGL(3,q)\times \mathbb{Z}_2^{2N_F-1}\times \mathrm{CP}$ closes $(y_{1R}, y_{1I}, y_2)$ to all loop orders; equal $y_{1R}=y_{1I}=y_1$ is exact in the $\lambda=0$ truncations established (2-1-0 and 3-2-0) but **not** protected in the quartic sector (explicitly split by $\frac{\lambda_R}{4!}\sum_{e\in\mathcal{P}}(\phi_e^R)^4$ and the 1-loop box $H_{abcd}$ on $\mathrm{PG}(2,2)$). Full finite-$q$ tensor contractions for Luo–Wang–Xiao (`hep-ph/0211440` Eq. (35)) and Pickering–Gracey–Jones (`hep-ph/0104247` Eq. (33), including the flag-only term $-\frac{1}{2}N_F(N_F-d)y_2^4 g^2$) are symbolically cross-checked to exact `0` against Litim–Sannino (`arXiv:1406.2337`), TVZ 3-loop QCD, and SM 2-loop top Yukawa (`+36, -108`). Krawczyk interval arithmetic (`mpmath.iv`, 80 dps) certifies isolated exact **3-2-0** UV-safe fixed points for $q = 19, 25, 29, 31, 121$ (and $\epsilon_{\max}(3\text{-}2\text{-}0) \in (0.030, 0.035)$). An explicitly labeled **hybrid 3-2-1** check using the leading-$1/q$ single-trace Litim–Sannino quartic proxy $\alpha_h$ is reported separately for $q = 11, 13, 16, 19, 23, 25, 29, 31, 121$.
3. **Theorem 3 (Bipartite UV-safety threshold):** For the general $d$-regular bipartite $SU(N_c)$ family ($n_S = N_F^2 + dN_F$), large-$N_c$ UV asymptotic safety holds iff $\rho = d/N_F > 3/22$ (equivalently $n_S/N_F^2 > 25/22$).
4. **Theorem 4 (Complete audit of #3259, local $n-5$ proof, sharp $n=7$ witness & `SO(5)` realizations):** Computes (never hardcodes) #3259's stabilizer rank (`3601/3601` in $\mathfrak{u}(60)\oplus\mathfrak{so}(2)$), exact finite stabilizer orders (`2^62` in $(U(60)\times SO(2))/\mathbb{Z}_2$, `2^60` in $(SU(60)\times SO(2))/\mathbb{Z}_2$), full 7320-dimensional Yukawa stability spectrum ($\lambda_\pm(i,j)=(1\pm 5\cos\Delta_{ij})y^2$, 57 exact moduli), 5×5 quartic stability matrix (`t_pos` fully IR-attractive), explicit factor $N$ in the spin-4 source for the unweighted fourth moment $(h_4, s_4)$ with a local Implicit-Function-Theorem proof of the $n-5$ moduli dimension via $n+10$ independent equations at regular $t_+$ roots (corrected Jacobian cross-checked against 50-dps `mpmath` finite differences to `5.68e-14`), line-set symmetries stated in $O(2)/\{\pm I_2\}$ with the $n=5$ ($D_5$) and $n=6$ ($\supseteq D_3$) obstruction plus an explicit 80-dps certified asymmetric $n=7$ witness, exact `SO(5)` Banks–Zaks window $8 \le n \le 16$ (specifying $n=16$ uniquely minimizes $b_0=1/3$ and $\alpha_*$ within `SO(5)`, whereas `7+8` at $n=15$ gives a smaller-$n$ example), and certified exact **3-2-1** persistence for $\mathrm{SO}(13)$ ($n=60$, `-1.073%`), $\mathrm{SO}(5)$ ($n=16$, `-3.639%`), $\mathrm{SO}(5)$ ($n=15$, `-11.259%`), and $\mathrm{SO}(101)$ ($n=544$, `-0.125%`).

**What is NOT claimed:**
- Does **not** solve the full multi-orbit $PGL(3,q)$-invariant 1-loop scalar quartic system $\beta_{\lambda_{abcd}}^{(1)}=0$ at finite $q$ (only the exact 2-1-0 and 3-2-0 gauge–Yukawa systems and an explicitly flagged hybrid 3-2-1 single-trace proxy are certified).
- Does **not** prove nonperturbative UV completeness, Borel summability, or all-orders persistence beyond the verified loop orders.
- Does **not** classify all 4D gauge–Yukawa fixed points with discrete flavor stabilizers.

## Reproduction

Requires Python 3.10+ with `sympy`, `mpmath`, `numpy`, and a C++17 compiler (`g++`).

```bash
./verify.sh --tamper-suite
```

To regenerate `data/results.json`, `summary.json`, and `check_output.txt`:

```bash
./verify.sh --write --tamper-suite
```

`verify.py` refuses `python3 -O` / `PYTHONOPTIMIZE=1`, validates every SHA-256 entry in `manifest.json`, compiles and runs the independent C++17 verifier `pg2q_gy_verify.cpp`, checks 80-dps Krawczyk interval balls in `mpmath.iv`, cross-checks the corrected Theorem 4 $(2n+6)\times(2n+6)$ analytic Jacobian against 50-dps `mpmath` finite differences, and runs 29 adversarial tamper tests (22 mathematical/code mutations, `python3 -O` and `PYTHONOPTIMIZE=1` refusal, and 5 `manifest.json` SHA-256 mutations). No downloaded arXiv `.tex` sources are committed to this repository.

## Sources

- Pelaggi, Sannino, Strumia, Vigiani, *Naturalness of Asymptotically Safe Higgs*, *Front. Phys.* 5, 49 (2017), `https://arxiv.org/abs/1701.01453`, DOI `10.3389/fphy.2017.00049`
- Luo, Wang, Xiao, *Two-loop Renormalization Group Equations in General Gauge Field Theories*, *Phys. Rev. D* 67, 065019 (2003), `https://arxiv.org/abs/hep-ph/0211440`, DOI `10.1103/PhysRevD.67.065019`
- Pickering, Gracey, Jones, *Three loop gauge beta-function for the most general single gauge-coupling theory*, *Phys. Lett. B* 510, 347–354 (2001) & *Phys. Lett. B* 512, 230–238 (2001), `https://arxiv.org/abs/hep-ph/0104247`, DOI `10.1016/S0370-2693(01)00718-3`
- Litim, Sannino, *Asymptotic safety guaranteed*, *JHEP* 12 (2014) 178, `https://arxiv.org/abs/1406.2337`, DOI `10.1007/JHEP12(2014)178`
- Bond, Litim, *Theorems for Asymptotic Safety of Gauge Theories*, *Eur. Phys. J. C* 77, 429 (2017), `https://arxiv.org/abs/1608.00519`, DOI `10.1140/epjc/s10052-017-4976-5`
- Davies, Herren, Thomsen, *General Gauge-Yukawa-Quartic $\beta$-Functions at 4-3-2-Loop Order*, *JHEP* 01 (2022) 051, `https://arxiv.org/abs/2110.05496`, DOI `10.1007/JHEP01(2022)051`
- Jack, Osborn, Steudtner, *Explorations in scalar fermion theories: $\beta$-functions, supersymmetry and fixed points*, *JHEP* 02 (2024) 038, `https://arxiv.org/abs/2301.10903`, DOI `10.1007/JHEP02(2024)038`
- Pannell, Stergiou, *Scalar-Fermion Fixed Points in the $\varepsilon$ Expansion*, `https://arxiv.org/abs/2305.14417` (v4 revised 31 Jul 2026)
- Accepted Physics Commons submission #3259: `https://github.com/OpenRSI-Foundation/physics-commons/issues/3259` (Qian & Yu, `bfe3f4378ae726166d6cf1ddd3e3377c632b07ab`)
- Open Physics Commons challenge #10847: `https://github.com/OpenRSI-Foundation/physics-commons/issues/10847`

## License

Text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code (`verify.py`, `verify.sh`, `pg2q_gy_verify.cpp`) is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). See [LICENSE](LICENSE).
