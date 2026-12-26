# Proof and Quantitative Analysis for PC-012424

**Problem:** [PC-012424 · Roper resonance pole from coupled $\pi N$ and $\pi\pi N$ lattice QCD](https://openrsi.foundation/openrsi-physics/#commons/p/PC-012424) (`PC-012424`).
**Claim classification:** **Partial result.** This package does **not** solve the open frontier problem of extracting the $N(1440)$ Roper $S$-matrix pole from near-physical lattice QCD finite-volume energy spectra using a relativistic coupled $\pi N + \pi\pi N$ quantization condition with spin, flavor, and the complex $\pi\Delta$ branch cut. Instead, it provides: (i) a full 48,000-row forensic audit and portable ISO C++17 repair of the synthetic two-channel archive (`archive/solve.cpp`, `archive/results_0..3.json.gz`), (ii) four rigorously proved and machine-verified theorems/bounds/primary-source catches (Theorems 1–4) connecting the toy model's algebraic and causality failures directly to the relativistic $N\pi\text{--}N\pi\pi$ Roper analytic structure, and (iii) a deterministic, tamper-resistant verification suite (`verify.sh`, `14/14` tamper rejections).

---

## Theorem 1 — Exact Degree-12 Algebraic Uniformization, Perfect-Square Cancellation, Unitarity, and Schwarz Symmetry

Consider the archived two-channel bare-phase-space $K$-matrix
$$K_{ij}(z) = c_{ij} + \frac{g_i g_j}{m - z}, \qquad c_{11}=c_1,\; c_{22}=c_2,\; c_{12}=c_{21}=x,$$
with $\rho(z) = \operatorname{diag}(k_1^{2\ell+1}, k_2)$, $k_1 = \sqrt{z}$, $k_2 = \sqrt{z-d}$, and real parameters $(m, d, g_1, g_2, c_1, c_2, x) \in \mathbb{R}^7$, $\ell \in \mathbb{Z}_{\ge 0}$. Define the four real linear polynomials in $z$ and coupling linear form $E(z)$:
$$\begin{aligned}
A(z) &= m - z, \\
B(z) &= -c_1(m-z) - g_1^2, \\
C(z) &= -c_2(m-z) - g_2^2, \\
D(z) &= (x^2 - c_1 c_2)(m-z) + 2 x g_1 g_2 - c_1 g_2^2 - c_2 g_1^2 = -(m-z)\det K(z), \\
E(z) &= x(m-z) + g_1 g_2 = (m-z)K_{12}(z).
\end{aligned}$$
Let $K_1 = s_1 k_1^{2\ell+1}$ and $K_2 = s_2 k_2$ with $s_1, s_2 \in \{+1, -1\}$, and set $a = i K_1$, $b = i K_2$.

**Claims.**
1. *(Cleared determinant.)* $\mathcal{D}_{s_1, s_2}(z) := (m-z)\det\!\bigl(I - i\rho_{s_1,s_2}(z)K(z)\bigr) = A + i B K_1 + i C K_2 + D K_1 K_2 = A + B a + C b - D a b$.
2. *(Perfect-square cross-term identity.)* $A(z)D(z) + B(z)C(z) = E(z)^2 = \bigl((m-z)K_{12}(z)\bigr)^2 \ge 0$ for all $z \in \mathbb{R}$.
3. *(Exact elimination polynomial.)* The product over all four sheet signs equals the real polynomial
   $$P(z) = \prod_{s_1,s_2 \in \{\pm 1\}} \mathcal{D}_{s_1,s_2}(z) = \Bigl[A^2 + B^2 z^{2\ell+1} + C^2(z-d) + D^2 z^{2\ell+1}(z-d)\Bigr]^2 - 4 E^4 z^{2\ell+1}(z-d).$$
   For $x^2 \neq c_1 c_2$, $\deg P = 4\ell + 8$ with leading coefficient $(x^2 - c_1 c_2)^4$: specifically, $\deg P = 12$ for $\ell = 1$ and $\deg P = 8$ for $\ell = 0$. When $g_2 = c_1 = c_2 = x = 0$ and $\ell = 1$, $P(z) = [(m-z)^2 + g_1^4 z^3]^2$ drops to a doubled cubic of degree $6$; when $x^2 = c_1 c_2$ with generic $g_1, g_2$, $\deg P$ drops strictly below $12$.
4. *(Unitarity and elastic unitarity.)* Above both thresholds ($z > d > 0$, real $k_1, k_2 > 0$), $S = I + 2i \rho^{1/2} K (I - i\rho K)^{-1} \rho^{1/2}$ is identically complex symmetric ($S_{12} = S_{21}$) and unitary ($S^\dagger S = I$: $|S_{11}|^2 + |S_{12}|^2 = 1$, $|S_{22}|^2 + |S_{12}|^2 = 1$, $S_{11}^* S_{12} + S_{12}^* S_{22} = 0$). Between thresholds ($0 < z < d$, $k_2 = +i\kappa_2$, $\kappa_2 = \sqrt{d-z} > 0$), elastic unitarity $|S_{11}(z)|^2 = 1$ holds identically with denominator
   $$\Delta_{\mathrm{el}}(z) = (1 - i k_1 K_{11})(1 + \kappa_2 K_{22}) + i k_1 \kappa_2 K_{12}^2.$$
5. *(Same-sheet Schwarz symmetry vs. archive branch-cut bug.)* Define the global right-hand-cut (RHC) square root $k_+(z)$ holomorphic on $\mathbb{C}\setminus[0, \infty)$ with $\operatorname{Im} k_+(z) > 0$. Then $k_+(z^*) = -k_+(z)^*$, so $(i k_+(z^*)^{2\ell+1}) = (i k_+(z)^{2\ell+1})^*$ and $(i k_+(z^* - d)) = (i k_+(z - d))^*$. Consequently, every true Riemann sheet $(s_1, s_2) = (\operatorname{sgn}\operatorname{Im} k_1, \operatorname{sgn}\operatorname{Im} k_2)$ is self-conjugate:
   $$\mathcal{D}_{s_1,s_2}(z^*) = \bigl(\mathcal{D}_{s_1,s_2}(z)\bigr)^*.$$
   By contrast, `archive/solve.cpp` uses `std::sqrt(z)` whose branch cut lies along $(-\infty, 0]$, so $\sqrt{z^*} = \sqrt{z}^*$ flips $\operatorname{sgn}\operatorname{Im} k_j$ across the real axis and mislabels complex-conjugate pairs on opposite $(s, t)$ tags.
6. *(Canceled-pole criterion at $z = m$.)* If $g_1 = g_2 = 0$, then $(m-z)$ factors out of $\mathcal{D}_{s_1,s_2}$ and produces a spurious canceled root at $z = m$. For $m > d > 0$ and real $K_1(m), K_2(m) > 0$, on sheets with $s_1 = s_2$ one has $\operatorname{Im}\mathcal{D}_{s,s}(m) = -s\,(g_1^2 K_1(m) + g_2^2 K_2(m))$, which vanishes iff $g_1 = g_2 = 0$.

**Proof.**
(1) Expanding $(m-z)[(1-ac_1)(1-bc_2) - abx^2] - ag_1^2(1-bc_2) - bg_2^2(1-ac_1) - 2abxg_1g_2$ and collecting powers of $a, b$ gives $A + Ba + Cb - Dab$ using $ab = -K_1 K_2$.
(2) Direct expansion yields
$$AD + BC = \bigl[(x^2 - c_1c_2)A^2 + (2xg_1g_2 - c_1g_2^2 - c_2g_1^2)A\bigr] + \bigl[c_1c_2 A^2 + (c_1g_2^2 + c_2g_1^2)A + g_1^2g_2^2\bigr] = (xA + g_1g_2)^2 = E^2.$$
(3) Rewrite $\mathcal{D}_{s_1,s_2} = (A + D K_1 K_2) + i(B K_1 + C K_2)$. Multiplying over $s_1 = s_2$ and $s_1 = -s_2$ gives $(A + D K_1 K_2)^2 + (B K_1 + C K_2)^2 = S + 2(AD + BC)K_1 K_2$ and $S - 2(AD + BC)K_1 K_2$, respectively, where $S = A^2 + B^2 K_1^2 + C^2 K_2^2 + D^2 K_1^2 K_2^2$. Their product is $S^2 - 4(AD+BC)^2 K_1^2 K_2^2 = S^2 - 4E^4 K_1^2 K_2^2$ by (2), with $K_1^2 = z^{2\ell+1}$ and $K_2^2 = z - d$. The highest degree term comes from $(D^2 z^{2\ell+1}(z-d))^2$, of degree $2(2 + 2\ell + 1 + 1) = 4\ell + 8$ and coefficient $(x^2 - c_1c_2)^4$, strictly dominating $E^4 z^{2\ell+1}(z-d)$ of degree $2\ell + 6$.
(4) Since $K = K^T \in \mathbb{R}^{2\times 2}$ and $\rho^{1/2}$ is real diagonal for $z > d$, $S = (I + i\rho^{1/2}K\rho^{1/2})(I - i\rho^{1/2}K\rho^{1/2})^{-1}$ satisfies $S^T = S$ and $S^\dagger S = I$. For $0 < z < d$, substituting $k_2 = +i\kappa_2$ gives $1 - ik_2 K_{22} = 1 + \kappa_2 K_{22}$ and $+k_1 k_2 K_{12}^2 = +i k_1 \kappa_2 K_{12}^2$, so the numerator of $S_{11}$ equals $\Delta_{\mathrm{el}}(z)^*$ and $|S_{11}(z)| = 1$.
(5) If $\operatorname{Im} k_+(z) > 0$, then $\operatorname{Im}(-k_+(z)^*) = \operatorname{Im} k_+(z) > 0$ and $(-k_+(z)^*)^2 = z^*$, so $k_+(z^*) = -k_+(z)^*$ by uniqueness. Hence $i k_+(z^*)^{2\ell+1} = i(-1)^{2\ell+1}(k_+(z)^*)^{2\ell+1} = -i(k_+(z)^{2\ell+1})^* = (i k_+(z)^{2\ell+1})^*$. Since $A, B, C, D$ are real polynomials, $\mathcal{D}_{s_1,s_2}(z^*) = \mathcal{D}_{s_1,s_2}(z)^*$.
(6) Evaluating (1) at $z = m$ sets $A(m) = 0$, leaving $\mathcal{D}_{s_1,s_2}(m) = -i(s_1 g_1^2 K_1(m) + s_2 g_2^2 K_2(m)) + (2xg_1g_2 - c_1g_2^2 - c_2g_1^2)s_1 s_2 K_1(m) K_2(m)$, whose imaginary part for $s_1 = s_2 = s$ is $-s(g_1^2 K_1(m) + g_2^2 K_2(m))$. $\square$

**Machine verification (`src/verify_theorems.py`, `src/check_combined.py`).** Every identity in (1)–(6) is verified identically in SymPy (`thm1_p12_deg = 12`, `thm1_p0_deg = 8`); same-sheet Schwarz symmetry holds to `0.0` at 80 dps (`mpmath`); all 48,000 archived rows have `poly_deg = 12` (`576,000` total roots, max relative residual `1.000e-18` across roots up to `|z| = 2.814e+06`), while `special_swave_deg = 8`, `special_degen_bg_deg = 10`, and decoupled single-channel P-wave gives `poly_deg = 6`.

---

## Theorem 2 — Unconditional Acausal Sheet-I Ghost-Pole Theorem for Bare $k^3$ P-Wave Phase Space

**Claims.**
1. *(Single-channel bare $\ell = 1$ ghost pole.)* For $g_2 = c_1 = c_2 = x = 0$, $\ell = 1$, $m > 0$, and $g_1 > 0$, the physical-sheet (Sheet I: $k_1 = +i\kappa$, $\kappa > 0$, $z = -\kappa^2 < 0$) denominator $m - z - i g_1^2 k_1^3 = 0$ reduces to
   $$h(\kappa) := g_1^2 \kappa^3 - \kappa^2 - m = 0.$$
   It possesses a **unique** positive root $\kappa_* > \max\!\bigl(1/g_1^2,\; (m/g_1^2)^{1/3}\bigr)$, yielding a deep physical-sheet pole $z_* = -\kappa_*^2 < 0$ whose exact $S$-matrix residue is strictly **positive**:
   $$\operatorname{Res}_{z = z_*} S_{11}(z) = \frac{2 \kappa_*^3 g_1^2}{\tfrac{3}{2} g_1^2 \kappa_* - 1} > 0,$$
   violating the physical bound-state residue sign condition $(-1)^\ell \operatorname{Res}_{z=z_B} S_\ell(z) > 0$ (which requires $\operatorname{Res}_{z=z_B} S_1(z) < 0$ for $\ell = 1$).
2. *(Contrast with causal P-wave bound state and Herglotz dispersion loop.)*
   - For a causal effective-range expansion $k^3 \cot\delta_1 = -1/a_1 + r_1 k^2/2$ with $a_1 > 0, r_1 < 0$, the shallow bound-state root $\kappa_B < |r_1|/3$ satisfies $\operatorname{Res}_{z = -\kappa_B^2} S_1(z) = \frac{2\kappa_B^3}{r_1/2 + \frac{3}{2}\kappa_B} < 0$ (negative sign, matching $\operatorname{Res}_{k=i\kappa_B} S_\ell(k) = -i(-1)^\ell \gamma_\ell^2$ with $\gamma_\ell^2 > 0$).
   - Replacing bare $i k_1^3$ with a once-subtracted Chew–Mandelstam P-wave loop $\Sigma(z) = \frac{z}{\pi}\int_0^\infty \frac{\rho_F(\omega)}{\omega(\omega - z)}\,d\omega$ ($\rho_F(\omega) = \omega^{3/2}(1 + \omega/\Lambda^2)^{-2} > 0$) enforces the Herglotz property $\operatorname{Im}\Sigma(z)/\operatorname{Im} z = \frac{1}{\pi}\int_0^\infty \frac{\rho_F(\omega)}{|\omega - z|^2}\,d\omega > 0$ for all $\operatorname{Im} z \neq 0$ (forbidding all complex Sheet-I poles) and $\Sigma'(z) = \frac{1}{\pi}\int_0^\infty \frac{\rho_F(\omega)}{(\omega-z)^2}\,d\omega > 0$ for all $z < 0$ (forcing negative residue for every real bound state).
3. *(Coupled-channel IVT ghost guarantee on PC-12424.)* On Sheet I ($k_1 = +i\kappa_1$, $k_2 = +i\kappa_2$, so $a = +\kappa_1^3$ and $b = -\kappa_2$),
   $$\mathcal{D}_{++}(0) = m(1 + c_2\sqrt{d}) + g_2^2\sqrt{d}, \qquad \mathcal{D}_{++}(z) = -(c_1 c_2 - x^2)\kappa_1^6 + O(\kappa_1^5) \quad (z \to -\infty).$$
   Over the entire PC-12424 box ($m \in [0.4, 0.7]$, $d = 0.35$, $c_2 \in [-0.5, 0.5]$, $g_2 \ge 0$), $\mathcal{D}_{++}(0) \ge 0.4(1 - 0.5\sqrt{0.35}) \approx 0.281678 > 0$. Therefore, **whenever $c_1 c_2 - x^2 > 0$**, by the Intermediate Value Theorem there exists at least one real negative-energy Sheet-I pole.

**Proof.**
(1) Note $h(0) = -m < 0$, $h(1/g_1^2) = -m < 0$, $h((m/g_1^2)^{1/3}) = -(m/g_1^2)^{2/3} < 0$, and $h(\kappa) \to +\infty$ as $\kappa \to +\infty$. Since $h'(\kappa) = \kappa(3g_1^2\kappa - 2)$ is strictly negative on $(0, 2/(3g_1^2))$ and strictly positive on $(2/(3g_1^2), \infty)$, $h$ has a unique positive root $\kappa_* > \max(1/g_1^2, (m/g_1^2)^{1/3})$. At $z_* = -\kappa_*^2$, $a(z_*) = i(i\kappa_*)^3 = +\kappa_*^3$ and $\mathcal{D}'(z_*) = \frac{d}{dz}[m - z - g_1^2(-z)^{3/2}]|_{z_*} = -1 + \frac{3}{2}g_1^2\kappa_* > \frac{1}{2} > 0$ (since $g_1^2\kappa_* > 1$). Since $S_{11} = 1 + 2a g_1^2 / \mathcal{D}$, the residue is $2\kappa_*^3 g_1^2 / (\frac{3}{2}g_1^2\kappa_* - 1) > 0$.
(2) Standard Jost-function residue $\operatorname{Res}_{k=i\kappa_B} S_\ell(k) = -i(-1)^\ell \gamma_\ell^2$ ($\gamma_\ell^2 > 0$) transforms under $dz = 2k\,dk = 2i\kappa_B\,dk$ to $\operatorname{Res}_{z=-\kappa_B^2} S_\ell(z) = +2\kappa_B(-1)^\ell \gamma_\ell^2$, which is strictly negative for $\ell = 1$. For the subtracted dispersion loop, $\operatorname{Im}\frac{z}{\omega(\omega-z)} = \frac{\operatorname{Im} z}{|\omega-z|^2}$ and $\frac{d}{dz}\frac{z}{\omega(\omega-z)} = \frac{1}{(\omega-z)^2}$.
(3) Plugging $a = +\kappa_1^3, b = -\kappa_2$ into Theorem 1(1) gives $\mathcal{D}_{++}(z) = (m+\kappa_1^2)[(1-c_1\kappa_1^3)(1+c_2\kappa_2) + x^2\kappa_1^3\kappa_2] - g_1^2\kappa_1^3(1+c_2\kappa_2) + g_2^2\kappa_2(1-c_1\kappa_1^3) + 2xg_1g_2\kappa_1^3\kappa_2$, yielding the stated $z = 0$ value and leading $-\kappa_1^6(c_1 c_2 - x^2)$ asymptotic. $\square$

**Machine verification.** All 5 rational single-channel witnesses pass at 80 dps (`max_det_err = 1.727e-77`, `min_ghost_res_s11 = +10.5425`), contrasted with the causal shallow P-wave bound state (`a_1 = 10, r_1 = -2`, `res_s11 = -0.368643`, Cauchy-verified) and the Herglotz loop (`min_herglotz_ratio = 0.176108 > 0`). On the archived 48,000 rows: `arch_min_det0 = 0.294719 > 0.281678`, `iv_guaranteed_rows = 16,880` with **`0` failures**! Even more strikingly, **`25,309 / 48,000` (52.73%)** rows contain real Sheet-I poles (`33,738` total) and **`31,691 / 48,000` (66.02%)** rows contain **complex acausal Sheet-I poles** (`63,382` total; 80-dps certified witness `z = -3.4559466 - 1.914662i`).

*(Historical note: an early draft wrote the wrong asymptotic sign $c_1 c_2 - x^2 < 0$ because of confusing $a = +i k_1^3 = +\kappa_1^3$ with $b = +i k_2 = -\kappa_2$; our automated verifier caught `22,691` failures immediately and led to the exact sign $c_1 c_2 - x^2 > 0$, verified with `0 / 16,880` failures.)*

---

## Theorem 3 — Relativistic $N\pi$ Subthreshold Singularity Ordering and Complex $\pi\Delta$ Branch-Cut Geometry

This theorem connects the synthetic real-threshold PC-12424 archive directly to the physical open problem described in `arXiv:2509.24778` and `arXiv:2611.17139`.

**Claims.**
1. *(Exact $N\pi$ subthreshold landmark ordering; LSZ no-go.)* For all physical or heavier-than-physical masses $M_N > M_\pi > 0$ in relativistic elastic $\pi N \to \pi N$ scattering ($s + t + u = 2M_N^2 + 2M_\pi^2$), the $u$-channel nucleon-pole exchange creates a short nucleon cut (SNC) spanning $\bigl[(M_N^2 - M_\pi^2)^2/M_N^2,\; M_N^2 + 2M_\pi^2\bigr]$ (from $u = M_N^2$ at $\cos\theta = \pm 1$), and the $t$-channel $2\pi$ continuum cut ($t = 4M_\pi^2 \iff q^2 = -M_\pi^2$) yields the circular-cut landmark $s = M_N^2 - M_\pi^2$. These satisfy the **strict universal ordering**
   $$(M_N + M_\pi)^2 > M_N^2 + 2M_\pi^2 > M_N^2 > M_N^2 - M_\pi^2 > \frac{(M_N^2 - M_\pi^2)^2}{M_N^2} > (M_N - M_\pi)^2.$$
   Consequently, the $u$-channel SNC upper endpoint $M_N^2 + 2M_\pi^2$ **always** lies closer to threshold than the $s$-channel nucleon pole $M_N^2$, proving the algebraic obstruction (`arXiv:2509.24778`, Sec. 3) to treating the nucleon as a $p$-wave bound state via the LSZ method (unlike $D^* \to D\pi$, where parity forbids $u$-channel $D$ exchange).
2. *(Complex $\pi\Delta$ branch point and ray-rotation tangent theorem.)* For an unstable isobar with complex pole mass $\sqrt{\sigma_{\mathrm{iso}}}$ ($\operatorname{Im}\sqrt{\sigma_{\mathrm{iso}}} < 0$) and stable spectator $m_s > 0$, the contour-deformed threshold curve $\sqrt{s}(q) = \sqrt{\sigma_{\mathrm{iso}} + q^2} + \sqrt{m_s^2 + q^2}$ (`arXiv:2611.17139`, Eq. (eq:3b-branch-cuts-exp)) begins at the square-root branch point $\sqrt{s_{\mathrm{iso},s}} = \sqrt{\sigma_{\mathrm{iso}}} + m_s$. Along a straight rotated spectator momentum contour $q = t e^{-i\vartheta}$ ($t \ge 0$, $0 < \vartheta < \pi/2$),
   $$\left.\frac{d\sqrt{s}}{d(t^2)}\right|_{t=0} = \frac{1}{2}\!\left(\frac{1}{\sqrt{\sigma_{\mathrm{iso}}}} + \frac{1}{m_s}\right) e^{-2i\vartheta}.$$
   Thus the initial tangent dips strictly below the horizontal line $\operatorname{Im}\sqrt{s} = \operatorname{Im}\sqrt{\sigma_{\mathrm{iso}}}$ if and only if
   $$\vartheta > \vartheta_{\mathrm{crit}} := \frac{1}{2}\arg\!\left(\frac{1}{\sqrt{\sigma_{\mathrm{iso}}}} + \frac{1}{m_s}\right).$$
3. *(Illustrative complex-cut pole-splitting demonstration.)* In a minimal 3-channel model ($\pi N$, complex-threshold $\pi\Delta$ with $\sqrt{\sigma_\Delta} = 1.209 - 0.050i\text{ GeV}$, and real $\pi\pi N$ threshold) with cuts rotated straight downward ($\sqrt{\cdot}_{\mathrm{rot}}(z) = e^{i\pi/4}\sqrt{-iz}$), $m_{\mathrm{bare}} = 1.390\text{ GeV}$, and $(g_1, g_2, g_3) = (0.95, 0.45, 0.32)$, crossing the complex $\pi\Delta$ cut splits a single bare state into a Roper-like pole $R$ on Sheet $(-, +, -)$ at `1.370873 - 0.0598096i GeV` and a shadow sibling $R'$ on Sheet $(-, -, -)$ at `1.348632 - 0.0785296i GeV`, separated by `29.071 MeV`. (This is an illustrative analytic demonstration only — **not** a lattice QCD extraction or full three-body Faddeev/FVU amplitude.)

**Proof.**
(1) Setting $M_N = M_\pi + \delta$ with $M_\pi, \delta > 0$, all five consecutive differences factor as ratios of polynomials with strictly positive coefficients (verified directly in SymPy):
- $(M_N+M_\pi)^2 - (M_N^2+2M_\pi^2) = M_\pi(M_\pi + 2\delta) > 0$,
- $(M_N^2+2M_\pi^2) - M_N^2 = 2M_\pi^2 > 0$,
- $M_N^2 - (M_N^2-M_\pi^2) = M_\pi^2 > 0$,
- $(M_N^2-M_\pi^2) - (M_N^2-M_\pi^2)^2/M_N^2 = M_\pi^2\delta(2M_\pi+\delta)/(M_\pi+\delta)^2 > 0$,
- $(M_N^2-M_\pi^2)^2/M_N^2 - (M_N-M_\pi)^2 = M_\pi\delta^2(3M_\pi+2\delta)/(M_\pi+\delta)^2 > 0$.
At forward scattering ($t = 0$), $u = 2M_N^2 + 2M_\pi^2 - s = M_N^2 \implies s = M_N^2 + 2M_\pi^2$; at backward scattering ($\cos\theta = -1$), $u = (M_N^2-M_\pi^2)^2/s = M_N^2 \implies s = (M_N^2-M_\pi^2)^2/M_N^2$. Setting $q^2 = (s-(M_N+M_\pi)^2)(s-(M_N-M_\pi)^2)/(4s) = -M_\pi^2$ gives $(s - (M_N^2-M_\pi^2))^2/(4s) = 0$.
(2) Expanding $\sqrt{a^2 + t^2 e^{-2i\vartheta}} = a + \frac{t^2 e^{-2i\vartheta}}{2a} + O(t^4)$ gives the exact derivative; since $\operatorname{Im}\sqrt{\sigma_{\mathrm{iso}}} < 0$, $\phi_0 = \arg(\sigma_{\mathrm{iso}}^{-1/2} + m_s^{-1}) \in (0, \pi/2)$, so $\operatorname{Im}(e^{i(\phi_0 - 2\vartheta)}) < 0 \iff \vartheta > \phi_0/2$ (for $\vartheta < \pi/2$).
(3) Verified to `< 1e-68` in 80-dps `mpmath` with explicit sign verification of all three relative momenta. $\square$

**Machine values (80 dps).** With $\sqrt{\sigma_\Delta} = 1209 - 50i\text{ MeV}$ and $M_\pi = 139.57039\text{ MeV}$: $\sqrt{s_{\pi\Delta}} = 1348.57 - 50.0i\text{ MeV}$, $\vartheta_{\mathrm{crit}} = 0.12243^\circ$; distances to the `arXiv:2611.17139` central poles are `31.106 MeV` ($R = 1346 - 81i\text{ MeV}$) and `36.296 MeV` ($R' = 1369 - 80i\text{ MeV}$).

---

## Theorem 4 — Primary-Source Quantitative Audit (`arXiv:1901.00483`, `2212.02171`, `2504.00586`, `2509.24778`, `2611.17139`)

All five sources listed in `problem.json` were opened directly (`1901.00483` via abstract; `2212.02171`, `2504.00586`, `2509.24778`, and `2611.17139` via full LaTeX source). Exact rational (`fractions.Fraction`) and 80-dps checks stored in `data/literature_audit.json` yield:

1. **`arXiv:2611.17139` Table 2 unweighted-average sign-swap catch.** From `fit 1..7` in `_results.tex` L102–114:
   - $\operatorname{Re}\sqrt{s_R}$: `9425/7 = 1346.43`, range `[1343, 1352]` $\to$ `1346^{+6}_{-3}` MeV (matches printed).
   - $-\operatorname{Im}\sqrt{s_R}$: `{77, 82, 74, 81, 89, 75, 88}`, mean `566/7 = 80.86` ($\to 81$), max deviation `89 - 566/7 = +8.14` ($\to +8$), min deviation `74 - 566/7 = -6.86` ($\to -7$). Both the abstract (`main.tex` L217) and Eq. (`eq:poleres`, `_results.tex` L129) print `-i(81 +/- 2^{+7}_{-8})` — **sign-swapped** relative to factoring the minus sign out of $\operatorname{Im}\sqrt{s_R} = -81^{+7}_{-8}$ MeV (correct magnitude spread is `-i(81 +/- 2^{+8}_{-7})` MeV).
   - $|r|$: `288/7 = 41.14`, range `[31, 58]` $\to$ `41^{+17}_{-10}` MeV (matches printed).
   - $\theta$: `-922/7 = -131.71`, range `[-141, -116]` $\to$ `-132^{+16}_{-9}` deg (matches printed).
   - Mean hidden pole $\sqrt{s_{R'}}$ across fits 1–7: `1369.0 - 79.9i MeV`.
2. **`arXiv:2611.17139` verbatim TOPT energy formula error (`_formalism.tex` L738).** Source writes $E_q = \sqrt{s} - \sqrt{m_N^2 + q_1^2 + p_3^2 + 2p_1p_3\cos\theta}$: two errors on one line — index typo $q_1^2$ for $p_1^2$ and spurious leading $\sqrt{s} -$ (since Eq. (`eq:TOPT-prop-with-momenta`) already places $\sqrt{s} - E_q$ in the denominator, requiring $E_q = \sqrt{m_N^2 + p_1^2 + p_3^2 + 2p_1p_3\cos\theta}$). Minor prose typos recorded in `data/literature_audit.json` (`_introduction.tex` L39, `_results.tex` L170, L212).
3. **`arXiv:2509.24778` Sec. 4 numerical consistency.** At $(M_N, M_\pi, M_\Delta) = (1100, 300, 1335)$ MeV, $\sqrt{M_N^2 + 2M_\pi^2} = 1178.983$ MeV (matches quoted `1179 MeV`). The $P_{33}$ pole relation $\kappa^3 = 6\pi M_\Delta(s_\Delta - M_\Delta^2)/g_{BW}^2$ with $g_{BW} = 14.5, \sqrt{s_\Delta}/M_\pi = 4.5$ agrees to relative difference `0.002726` (`0.27%`, within 3-sig-fig rounding).
4. **`arXiv:2212.02171` mass ratio.** $m_R/m_N = 1365/939 = 1.4537$ (matches quoted `1.45`).
5. **`arXiv:2504.00586` & `arXiv:1901.00483`.** Confirm that full coupled baryon $2+3$ finite-volume formalism and smooth-coupling analytic continuation across complex three-body cuts remain open.

---

## Forensic Summary of the 48,000-Row Archive vs. Repaired Solver

| Metric | Archived `solve.cpp` / `results_0..3.json.gz` | Repaired `src/solve_fixed.cpp` (ISO C++17, `long double`) |
|---|---:|---:|
| Rows / shards | `48,000` (`4 × 12,000`, `1,200` 40-step paths) | `48,000` (`deg = 12` on `48,000 / 48,000` rows) |
| Total roots reported | `195,393` (`33.92%` of exact) | **`576,000`** (`48,000 × 12`, 100% complete) |
| Legacy PRNG replay count | `195,393` | `195,398` (`+5` / `0.0026%` FD-Newton flag sensitivity) |
| True-sheet label mismatch rows | **`48,000 / 48,000`** (100%, `std::sqrt` cut) | **`0 / 48,000`** (global RHC `[0,∞)`, `[d,∞)`) |
| Schwarz-conjugate duplicate pairs | `96,321` (`98.59%` of archived roots) | Self-conjugate per sheet (`err = 0.0` at 80 dps) |
| Unpaired archived roots | `1,307` | `0` |
| Sheet-I real ghost/bound rows (roots) | `54` rows | **`25,309` rows (`33,738` roots)** |
| Sheet-I complex acausal rows (roots) | `124` rows | **`31,691` rows (`63,382` roots)** |
| IVT guarantee (`c1*c2 - x^2 > 0`) | not checked | `16,880` rows, **`0` failures** |
| Max `|z|` found (`archive` truncates `< 4`) | `2.788300` | `2.814e+06` |
| Max relative determinant residual | `3.415e-10` (abs, `setprecision(10)`) | **`1.000e-18`** (abs max `1.221e-03` at `|z| ~ 2.8e6`) |
| Unitarity checks (`z > d`, `0 < z < d`) | row 1 only: `3.347e-12` | row1/row2 `3.306e-12`, offdiag `7.177e-16`, sym `0`, elastic `1.332e-15` |
| Canceled roots at `z = m` | `0` (not checked) | `0` (flagged explicitly; unit-tested at `g1=g2=0`) |
| Sheet II / III / IV resonance + other roots | `++`: 198, `+-`: 33,596, `-+`: 63,969, `--`: 97,630 | II: `107,426`, III: `162,620`, IV: `84,856`, virt/other: `123,978` |

*Exact archive branch counts (`(s, t)` tags):* `(-1,-1): 48,429`, `(-1,1): 49,056`, `(1,-1): 48,509`, `(1,1): 49,399`. *Archive roots per row:* `3: 5`, `4: 45,392`, `5: 1,904`, `6: 609`, `7: 84`, `8: 6`. *At `a = 0` (`g2 = 0`, `1,200` rows):* `598` rows have `c2 < 0`.

### Additional Defects Identified in `archive/solve.cpp`
1. Non-portable `#include<bits/stdc++.h>` and unguarded `argv[1..3]` indexing (plus undocumented `argc > 4 ? 10 : 12000` switch).
2. Unused PRNG draw `g2 = 0.2 + 0.3*u()` immediately overwritten by `p.g2 = 0.8*a` (preserved in `--replay` for PRNG parity).
3. Finite-difference derivative `(f(z+1e-6) - f(z-1e-6))/2e-6` crosses branch cuts near `0` and `d` and causes compiler/libm sensitivity (`195,398` vs `195,393` across 4.03M seed launches).
4. Missing `|z| >= 4` roots, missing 40-step path tracking, missing residue extraction, missing canceled-pole check, missing off-diagonal/row-2/elastic unitarity checks, `setprecision(10)` truncation, and unchecked `ofstream`.
5. Physical-scope mismatch: compresses three-body $\pi\pi N$ phase space to a single real square-root cut `sqrt(z - 0.35)` with bare $k_1^3$ P-wave phase space, zero spin/isospin, zero finite-volume quantization condition, zero lattice QCD input, and no complex $\pi\Delta$ cut (which `arXiv:2611.17139` Sec. 1 explains cannot reproduce the finite-volume three-body spectrum).

---

## Honest Open Boundary

The open research problem **PC-012424** remains **unresolved** by this submission: no near-physical lattice QCD energy spectrum is fitted, no relativistic spin-1/2 + isospin-1/2 coupled $N\pi \leftrightarrow N\pi\pi$ finite-volume quantization condition is constructed or inverted, and no first-principles QCD Roper pole position or channel residue is predicted.
