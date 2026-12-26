# Decay of d-wave pair correlations at $U = 8$ for $T \ge 0.245$ in every sector $(N_\uparrow, N_\downarrow)$, at fixed $N$, and grand canonical (even $L$)

Conventions. $\Lambda = (\mathbb{Z}/L\mathbb{Z})^2$, $L$ even, hopping $t = 1$, $U = 8$. $K_b = \sum_\sigma (c^\dagger_{x\sigma} c_{y\sigma} + \mathrm{h.c.})$ for a bond $b = \{x, y\}$, $H = -\sum_b K_b + 8 \sum_x n_{x\uparrow} n_{x\downarrow}$, $T = 1/\beta$. $K_1$ and $K_2$ are $K_b$ for the bonds from the origin to $e_1$ and $e_2$. The d-wave pair operator is
$$\Delta_i = \frac{1}{4\sqrt{2}} \sum_e \eta_e (c_{i\uparrow} c_{i+e,\downarrow} - c_{i\downarrow} c_{i+e,\uparrow}), \qquad e \in \{\pm e_1, \pm e_2\},$$
with $\eta_e = +1$ for $\pm e_1$ and $-1$ for $\pm e_2$, so $\|\Delta_i\| \le \sqrt{2}$. $\tau_v$ denotes translation by $v$. An operator is *neutral* if it commutes with $N$. $O(1)$ means bounded uniformly in $L$, in the centres $x, y$, in $\mu, N$ or $(N_\uparrow, N_\downarrow)$, in $b \in [0, 1]$, and in $T \ge T^*$.

**Theorem.** Let $T^* = 0.245$. There exist constants $C > 0$ and $\eta > 1/4$ (explicitly $\eta \ge 0.250158$ in every sector $(N_\uparrow, N_\downarrow)$ and grand canonical with a field, $\eta \ge 0.250235$ grand canonical and at fixed $N$ for $0.245 \le T \le 0.319$, and $\eta \ge 0.250542$ for $T \ge 0.319$) such that for all $T \ge T^*$, all even $L$, and all $i, j \in \Lambda$:

- *(grand canonical)* $|\langle \Delta_i^\dagger \Delta_j \rangle| \le C (1 + |i - j|)^{-\eta}$ for all real $\mu$;
- *(grand canonical with a field)* the same bound holds for $H - \mu_\uparrow N_\uparrow - \mu_\downarrow N_\downarrow$ for all real $\mu_\uparrow, \mu_\downarrow$;
- *(fixed particle number)* the same bound holds in the Gibbs state of $H$ at fixed $N$ (all $S_z$), for every $0 \le N \le 2L^2$;
- *(every sector)* the same bound holds in the Gibbs state of $H$ on every fixed sector $(N_\uparrow, N_\downarrow)$, for all $0 \le N_\uparrow, N_\downarrow \le L^2$.

$C$ depends neither on $L$ nor on the chemical potentials or particle numbers. At fixed $N$ and in the sectors $(N_\uparrow, N_\downarrow)$ the proof establishes existence of $C$ by compactness without an explicit numerical value.

**Lineage and relation to prior accepted H6 solutions.**
- Issue `#5393` (Feng-Yuan Kuang, `fykuang02/PC-4354-H6`, commit `482a2b58b692`): $T \ge 151\pi/1600 \approx 0.29649$ in every sector $(N_\uparrow, N_\downarrow)$. The isotropic logarithmic rotation, radial/angular split, heat-flow exponential moment bound (Appendix A.2), and high-temperature operator inequality $\kappa = 16/\pi^2$ for $T \ge 0.319$ come from `#5393`.
- Issue `#5449` (Feng-Yuan Kuang): $T \ge 0.284703$ in every sector $(N_\uparrow, N_\downarrow)$ via 8-site spectral moments.
- OpenRSI Lean baseline (`OpenRSI-Foundation/hubbard-2d-lean`, `H06-pair-decay`): $T \ge 200/697 \approx 0.28694$ at $N_\uparrow = N_\downarrow$, doping $1/8$.
- Issue `#6249` (Jiewen Wang, `wjw12/openrsi-hubbard-public`, `H06-pair-decay-temperature`): $T \ge 0.25000$ in all ensembles including every fixed sector $(N_\uparrow, N_\downarrow)$, introducing the dressed local two-body rotation $B_0$ ($a = -160/4096$), the integer angular norm bound (`angular.py`), Fawzi–Fawzi–Scalet matrix EEB certificates (`conf_B`), the compactness argument for fixed $N$ and every $(N_\uparrow, N_\downarrow)$, and `check_dressed.py` / `check_field.py`.
- Issue `#6492` (Feng-Yuan Kuang): $T \ge 0.24983$ via $T = 0$ affine interpolation reusing `#6249` `cert/a,b`, valid for grand canonical, fixed $N$, and $|N_\uparrow - N_\downarrow| \le \varepsilon L^2$ with nonconstructive $\varepsilon > 0$; also identified the cutoff-boundary weight $\tilde{w}_i$ needed in Section 1.

**What is new here.** Using the exact same dressed local two-body operator $B_0$ and the unmodified exact integer/rational verification architecture of `#6249`, we construct a strictly stronger matrix EEB relaxation (`L5_moreX0`):
1. We add `L5` = commutator parts of degree-2 words on a nearest-neighbor bond with one hop outside the bond (pure spin-1/2 operators, `max_ops = 394 <= 400`, `max_mon_len = 5 <= 6`, `max_coord = 6 <= 9`).
2. We expand the energy-entropy shift grid to `xs = [-8,-6,-4,-2,0,2,4,6,8]` and tangent grid to `X0 = [-4,-2,0,2,4]`.
3. We optimize the dressing amplitude to $a = -176/4096 = -0.04296875$ (close to optimal $a^* \approx -0.04406$ at peak $\mu \approx 1.0$) and refine the peak cells $[0.5, 0.85], [0.85, 1.15], [1.15, 1.45], [1.45, 1.85]$ into a 10-cell cover of $(-\infty, 4]$.
4. We bundle a 16-test hostile tamper suite (`tamper_test.py`) covering both `check_dressed.py` and `check_field.py`, plus canonical `SUMMARY_JSON` verification (`verify.sh`).

**Methodological citations.** McBryan–Spencer and Koma–Tasaki (`arXiv:cond-mat/9709068`) for complex-angle/logarithmic rotations; Benassi–Fröhlich–Ueltschi (`arXiv:1612.02478`, Sec. 6) for the product-formula step; Fawzi–Fawzi–Scalet (`10.1038/s41467-024-51592-3`, Theorem 3.4 in `arXiv:2311.18706v3`) for the matrix energy-entropy inequality; Hazra–Verma–Randeria (`arXiv:1811.12428`, eqs. (2)–(3)) for the diamagnetic stiffness interpretation $T_c \le \pi \langle K_1 + K_2 \rangle / 16$.

---

## 1. The dressed local two-body rotation

Let $r = |x - y| \ge 8a_0$ for a large constant $a_0$ (smaller $r$ is absorbed into $C$ since $\|\Delta_i\| \le \sqrt{2}$), and put $R = r/4$ with closest-image distances on the torus. Since $r \le L/\sqrt{2}$, the discs of radius $R$ about $x$ and $y$ are disjoint. For $0 < q \le 1$ and $\delta_g = q^2/4$, define
$$\phi_i = q(\ell(i - y) - \ell(i - x)), \qquad \ell(z) = \begin{cases} \ln(R / \max(a_0, |z|)), & |z| < R, \\ 0, & |z| \ge R, \end{cases}$$
$$w_i = \sum_{p \in \{x,y\}} \frac{\mathbf{1}_{a_0 < |i-p| < R}}{|i - p|^2}, \qquad k_c(z) = \mathbf{1}_{a_0 < |z| < R} \frac{z_1^2 - z_2^2}{|z|^4}, \qquad k_s(z) = \mathbf{1}_{a_0 < |z| < R} \frac{2 z_1 z_2}{|z|^4}.$$
Let
$$B_1 = \sum_\sigma (c^\dagger_{0\sigma} c_{e_1\sigma} + \mathrm{h.c.})(n_{e_1,-\sigma} - n_{0,-\sigma}),$$
and let $B_2$ be its image under exchanging axes $e_1 \leftrightarrow e_2$. Both are real, Hermitian, neutral, and spin-symmetric. For real $a$, set
$$X = \sum_i \phi_i n_i, \qquad Y = \sum_i \sum_{\mu=1,2} d_{i\mu} \tau_i B_\mu, \qquad d_{i\mu} = \phi_{i+e_\mu} - \phi_i, \qquad G = e^X e^{aY}.$$
Because $\phi$ is constant within distance $a_0$ of $x$ and $y$, $Y$ commutes with $\Delta_x^\dagger$ and $\Delta_y$, giving $G \Delta_x^\dagger \Delta_y G^{-1} = (R/a_0)^{-4q} \Delta_x^\dagger \Delta_y$. In every fixed sector $(N_\uparrow, N_\downarrow)$, cyclicity of the trace and the product-formula/Hölder inequality $\|e^{M+J'}\|_1 \le \operatorname{Tr} e^M$ (for Hermitian $M$ and skew-Hermitian $J'$) give
$$|\operatorname{Tr} \Delta_x^\dagger \Delta_y e^{-\beta H}| \le 2 (R/a_0)^{-4q} \operatorname{Tr} e^{-\beta S}, \qquad S = \tfrac{1}{2}(GHG^{-1} + (GHG^{-1})^\dagger). \tag{1}$$

*Expansion of $S$.* Since $H, X, Y$ are real symmetric in the occupation basis, odd powers of $\mathrm{ad}_X, \mathrm{ad}_Y$ are real antisymmetric and cancel in $S$:
$$S = H + \tfrac{1}{2}[X,[X,H]] + a[X,[Y,H]] + \tfrac{a^2}{2}[Y,[Y,H]] + R_4,$$
where $R_4$ collects terms with $m + n \in \{4, 6, 8, \dots\}$. Following `#6249` Section 1 verbatim:
- Each application of $[Y, \cdot]$ to a term on $s$ sites produces at most $Cs$ terms with one factor $d_{j\mu}$, norm at most $C|d_{j\mu}|\|O\|$, and support at most $s + 2$ sites.
- Each term of $\mathrm{ad}_Y^n h_i$ decomposes into pieces on which $\mathrm{ad}_X$ acts with eigenvalue bounded by $(n+1)\max|d|$ over bonds in the term.
- $|d_j| \le Cq/\max(a_0, |z_j|)$ (with $z_j$ measured from the nearer centre) and $d_j = 0$ for $|z_j| > R + 1$.
Summing over $\varrho = |z_i|$ yields $\|R_4\| = O(1)$ uniformly in $L, x, y, q \in (0, 1]$ for fixed sufficiently large $a_0$.

*Second order and the cutoff-boundary weight $\tilde{w}_i$.* Using $[X,H] = \sum_b d_b J_b$, $\frac{1}{2}[X,[X,H]] = -\frac{1}{2}\sum_b d_b^2 K_b$, and Jacobi's identity $a[X,[Y,H]] = a[Y,[X,H]] + a[W,H]$ with $W = [X,Y]$: $W$ is a sum of local terms with coefficients $O(|d|^2) = O(q^2 \tilde{w}_i)$, where $\tilde{w}_i = \max_{|j-i|\le C_0} w_j$ covers bonds crossing the cutoff circles $\varrho = a_0$ or $\varrho = R$ (where an endpoint can have $w_i = 0$ while $d \ne 0$, as noted in `#6492`). Replacing $d_{i\mu} d_{j\nu}$ at bounded $|i-j|$ by $\partial_\mu\phi\,\partial_\nu\phi$ incurs error $O(\sum |z|^{-3}) + O(\sum_{\text{circles}} \varrho^{-2}) = O(1)$, giving
$$S = H - \delta_g (\mathrm{Rad} + A) + a[W, H] + O(1), \tag{2}$$
with $\hat{B}_\mu = \sum_v \tau_v B_\mu$, $\mathcal{D}_{\mu\nu} = \mathrm{sym}(-2a[\hat{B}_\mu, J_\nu] + a^2[\hat{B}_\mu, [H, B_\nu]])$,
$$\mathrm{Rad} = \sum_i w_i \tau_i Q, \qquad Q = K_1 + K_2 + \mathcal{D}_{11} + \mathcal{D}_{22},$$
$$A = \sum_{p \in \{x,y\}} \sum_i \bigl(k_c(i-p)\tau_i O_c + k_s(i-p)\tau_i O_s\bigr), \quad O_c = K_1 - K_2 + \mathcal{D}_{11} - \mathcal{D}_{22}, \quad O_s = \mathcal{D}_{12} + \mathcal{D}_{21}.$$

*Interpolation.* For $b \in [0, 1]$, put $H_b = H - \delta_g A - b(\delta_g \mathrm{Rad} - a[W, H])$. Then
$$\ln \operatorname{Tr} e^{-\beta H_1} - \ln \operatorname{Tr} e^{-\beta H_0} = \beta \int_0^1 \langle \delta_g \mathrm{Rad} - a[W, H] \rangle_b \, db.$$
Because $\langle [W, H_b] \rangle_b = 0$, we have $\langle [W, H] \rangle_b = \langle [W, \delta_g A + b(\delta_g \mathrm{Rad} - a[W, H])] \rangle_b = O(\sum_i q^4 \tilde{w}_i^2) = O(1)$, since $\sum_i \tilde{w}_i^2 = O(\sum_i w_i^2) = O(1)$ (Appendix A.1).

*Target condition.* Since $\sum_i w_i = 4\pi \ln(R/a_0) + O(1)$, proving
$$\langle \mathrm{Rad} \rangle_b \le \kappa \sum_i w_i + O(1) \quad (\forall b \in [0, 1]), \qquad \operatorname{Tr} e^{-\beta H_0} \le C \operatorname{Tr} e^{-\beta H} \tag{3}$$
gives $|\langle \Delta_x^\dagger \Delta_y \rangle| \le O(1)(R/a_0)^{-(4q - \pi\beta\kappa q^2)}$. For $T^* \le T \le 0.319$ we choose $q = \lambda/8$ with rational $1 < \lambda \le 1.1$ verified by the exact checkers; $\kappa \le 16T/(\pi\lambda)$ implies $4q - \pi\beta\kappa q^2 \ge \lambda/4 > 1/4$.

*High temperature ($T \ge 0.319$).* Set $a = 0$ and $q = 0.319\pi/8$. By the operator inequality of `#5393`, $\mathrm{Rad} \le (16/\pi^2)\sum_i w_i + O(1)$ for all $U$ and every ensemble (via $d\Gamma(\sqrt{D} h_+ \sqrt{D}) \le 2\sum_i w_i (h_+)_{ii}$ and $(h_+)_{ii} = 8/\pi^2 + O(1/L)$), while $2\beta\delta_g N = q^2/T < 0.05$ with $N = 2$. This yields exponent $4q - 16q^2/(0.319\pi) = 0.319\pi/4 \ge 0.250547 > 1/4$.

---

## 2. The angular part

For local neutral Hermitian $O$ supported in a box of side $s$, let $N(O)$ satisfy $\|\sum_{i: \operatorname{supp}\tau_i O \subset \Lambda'} \tau_i O\| \le N(O)|\Lambda'|$ for every rectangle $\Lambda'$.

**Proposition.** If $2\beta\delta_g(N(O_c) + N(O_s)) \le \lambda_0 < 1/\pi$, then $\operatorname{Tr} e^{-\beta H_0} \le C(\lambda_0)\operatorname{Tr} e^{-\beta H}$ on every sector $(N_\uparrow, N_\downarrow)$, hence also at fixed $N$ and grand canonically.

The proof follows `#6249` Section 2 (averaged shifted rectangular tilings, Golden–Thompson inequality, convexity split over two centres and two kernels) combined with Lemma A (Appendix A.2, from `#5393`). For $T^* \le T \le 0.319$ and $q = \lambda/8$, the condition is
$$N(O_c) + N(O_s) < \frac{128 T}{\pi \lambda^2},$$
checked with the rigorous upper bound $\Pi = 3.14159266 > \pi$ in both `check_dressed.py` and `check_field.py` using `angular.py` (integer matrix powers $\|M\|^{2^k} \le \max_i \sum_j |(M^{2^k})_{ij}|$).

---

## 3. Local inequalities and Fawzi–Fawzi–Scalet matrix EEB

For local $O$, set $\Omega(O) = \sum_i w_i \cdot \frac{1}{8} \sum_{g \in D_4} \langle \tau_i gO \rangle_b$. Writing $\simeq$ and $\gtrsim$ modulo $O(1)$ uniform errors:
- *(a) Symmetries:* $\Omega(\tau_j O) \simeq \Omega(O)$, $\Omega(gO) = \Omega(O)$, $\Omega(O^\dagger) = \Omega(O)$, $\Omega(O) = 0$ if $O$ changes $N$ or $S_z$. Under full spin symmetry (grand canonical and fixed $N$), $\Omega([S^+, O]) = 0$ and $\Omega$ is spin-flip invariant. Also $\langle \mathrm{Rad} \rangle_b = \Omega(Q) + O(1)$.
- *(b) Positivity:* For a subgroup $\mathcal{H} \subset D_4$, character $\chi: \mathcal{H} \to \{\pm 1\}$, real local operators $O_1, \dots, O_m$, and PSD $V = R^T R$, $\sum_{i,j} V_{ij} \sum_{g \in \mathcal{H}} \chi(g) \Omega(O_i^\dagger g O_j) \ge 0$.
- *(c) Stationarity:* $\Omega([H, O]) \simeq 0$ for neutral local $O$, since $H_b - (H - \mu N) = O(q^2 \tilde{w}_i)$ and $\sum_i w_i \tilde{w}_i = O(1)$.
- *(d) Energy-entropy inequality (Lemma 1):* For rational quadrature nodes $0 < s_j < 1$, $v_j > 0$, $v_0 > 0$, $\eta_0 = 10^{-9}$ satisfying
  $$\ln(1/\rho) + \eta_0 \ge v_0(1 - \rho) + \sum_j v_j \frac{1 - \rho}{1 - s_j + s_j \rho} \qquad (\forall \rho > 0)$$
  (verified in exact rational arithmetic by `quadrature()` inside both checkers), every Gibbs state of finite-volume $H'$ at temperature $T$ satisfies, for all operators $B, B_1, \dots, B_n$ and all real $x$:
  $$\langle B^\dagger [H', B] \rangle \ge T \Lambda_x(B; B_1, \dots, B_n),$$
  $$\Lambda_x = (x - \eta_0)\langle B^\dagger B \rangle + v_0(\langle B^\dagger B \rangle - e^x \langle BB^\dagger \rangle) + \sum_j \frac{v_j}{s_j}\bigl(2\operatorname{Re}\langle B_j^\dagger B \rangle - \langle B^\dagger B \rangle - (1 - s_j)\langle B_j^\dagger B_j \rangle - s_j e^x \langle B_j B_j^\dagger \rangle\bigr).$$
  Taking $H' = H_b - \mu N$ and $[N, B] = -\mathrm{ch} \cdot B$ ($\mathrm{ch} = \pm 1$) gives $\Omega(E_{T,\mu}(P; P_j; x)) \gtrsim 0$, where $E_{T,\mu}$ is affine in $(T, \mu)$ for fixed $(P, P_j, x)$.

---

## 4. Exact certificates for grand canonical and fixed $N$ (`cert/a`)

Fixing $a = -176/4096$, at each corner $(T_c, \mu_c)$ of each rectangle $[T^*, 0.319] \times [\mu_1, \mu_2]$, `check_dressed.py` verifies in exact integer and rational arithmetic:
$$-Q = \sum (\text{squares}) + \sum_k E_{T_c, \mu_c}(P^k; P^k_j; x_k) + \sum_A \lambda_A [H, A] + r_1 + \sum_m r_m m$$
modulo translations, $D_4$, spin rotations, spin flip, and transposition, yielding $\kappa_c = -r_1 + \sum_m |r_m|$. Safe-side rational upper rounding applies to every square coefficient inside $E_{T_c, \mu_c}$, and averaging across corners yields $\kappa(T, \mu) = \sum_c p_c \kappa_c$ on the whole cell. The unbounded cell $(-\infty, -1]$ uses only $\mathrm{ch} = +1$ operators, so decreasing $\mu$ only adds $(\mu_2 - \mu) P^\dagger P \ge 0$. Particle-hole symmetry $\theta(c_x) = (-1)^{x_1+x_2} c_x^\dagger$ preserves $Q, O_c, O_s, W$ and maps $\mu \mapsto 8 - \mu$, so covering $(-\infty, 4]$ suffices.

**Exact checker results (`cert/a`):** `check_dressed.py cert/a` (`50` blocks, `147,871` moments, `78,845` independent, $a = -176/4096$, `max_ops = 394 <= 400`, `max_mon_len = 5 <= 6`, `max_coord = 6 <= 9`). Needed: $\kappa_c < 16T_c/\Pi$ ($\Pi = 3.14159266$), i.e., $1.24777$ at $T = 0.245$ and $1.62465$ at $T = 0.319$. All bounds below are rounded *up* in the sixth decimal place (margins rounded *down* in the fifth):

| $\mu$ | $(0.245, \mu_1)$ | $(0.245, \mu_2)$ | $(0.319, \mu_1)$ | $(0.319, \mu_2)$ | residual | margin |
|---|---|---|---|---|---|---|
| $(-\infty, -1]$ | — | `1.167539` | — | `1.202652` | `4.0e-04` | `0.08023` |
| $[-1, 0]$ | `1.183550` | `1.243560` | `1.263054` | `1.269478` | `4.7e-04` | `0.00421` |
| $[0, 0.5]$ | `1.234402` | `1.242816` | `1.233426` | `1.241202` | `4.0e-04` | `0.00495` |
| $[0.5, 0.85]$ | `1.242767` | `1.245603` | `1.241050` | `1.243779` | `2.3e-04` | `0.00217` |
| $[0.85, 1.15]$ | `1.246598` | `1.245220` | `1.243057` | `1.241840` | `6.0e-04` | `0.00117` |
| $[1.15, 1.45]$ | `1.244593` | `1.237225` | `1.237861` | `1.231171` | `2.0e-04` | `0.00318` |
| $[1.45, 1.85]$ | `1.236470` | `1.218023` | `1.226006` | `1.209572` | `2.5e-04` | `0.01130` |
| $[1.85, 2.5]$ | `1.219006` | `1.177453` | `1.204749` | `1.168360` | `4.2e-04` | `0.02876` |
| $[2.5, 3.25]$ | `1.175151` | `1.130248` | `1.160260` | `1.121226` | `4.6e-04` | `0.07262` |
| $[3.25, 4]$ | `1.117968` | `1.098259` | `1.104272` | `1.086142` | `5.2e-04` | `0.12980` |

Angular condition: $N(O_c) + N(O_s) \le 6.944$ for $|a| = 176/4096$, allowed $9.963$. Verdict: **`ACCEPTED`** for $0.245 \le T \le 0.319$ with $\lambda \ge 1.000943$ and decay exponent $\lambda/4 \ge 0.250235$ (and for $T \ge 0.319$, at least $0.319\pi/4 \ge 0.250542$).

---

## 5. Fixed particle number $N$

By the GNS/ergodic/Gelfand–Riesz compactness argument of `#6249` Section 5 (applied verbatim with our $T^*$ and 10-cell rational upper envelope $\kappa(T) < 16T/(\pi\lambda)$), any sequence violating $\langle \mathrm{Rad} \rangle_{b,N} \le \tilde{\kappa}(T)\sum_i w_i + C'$ produces a translation-invariant limit state $\omega$ whose ergodic components $\omega_s$ satisfy (E) and (E') with a single chemical potential $\mu_s \in \mathbb{R}$ (Lemmas 2–3 via Hamburger moment measures and density of polynomials from $\|\delta^k(X)\| \le 80^k k!$). Averaging $\omega_s$ over $D_4$, spin rotations, and complex conjugation and applying $\theta$ when $\mu_s > 4$ contradicts the certificates of Section 4.

---

## 6. Every fixed sector $(N_\uparrow, N_\downarrow)$ and grand canonical with a field (`cert/c`, `cert/d`)

In a fixed sector $(N_\uparrow, N_\downarrow)$, each ergodic component $\omega_s$ satisfies Step 4 of `#6249` Section 6 independently for $\mathcal{V}_\uparrow$ and $\mathcal{V}_\downarrow$, yielding two possibly unequal chemical potentials $(\mu_{\uparrow,s}, \mu_{\downarrow,s}) \in \mathbb{R}^2$. (If $n_\sigma \in \{0, 1\}$ for either spin, $\omega_s(Q)$ reduces to the single-species kinetic density $\le 8/\pi^2 < 0.811 < 16T^*/(1.1\pi)$.)

`check_field.py` drops spin-flip and non-$z$ spin-rotation symmetries, verifies every operator in `ops.json` has pure spin $|S_z| \le 1$, replaces triplet squares by $4X^\dagger X + (\mathrm{ad}_{S^\mp} X)^\dagger(\mathrm{ad}_{S^\mp} X)$ (which has zero spin-2 component), projects onto spin $\le 1$ via $P(O)$ with $\|P(O)\| \le \frac{5}{3}\|O\|$ (giving $\kappa_c = -r_1 + \frac{5}{3}\sum_m |r_m|$), and verifies with exact rational polygon clipping that the strip cells, unbounded lower cell, and quadrants cover $\{\mu_\uparrow \ge \mu_\downarrow,\, \mu_\uparrow + \mu_\downarrow \le 8\}$ inside $|\mu_\sigma| \le 100$ (which covers all of $\mathbb{R}^2$ by spin flip, particle-hole symmetry, and unbounded rays).

**Exact checker results (`cert/c`, `cert/d`):** `check_field.py cert/c cert/d` (`cert/c`: `50` blocks, `295,335` moments, `212,568` independent; `cert/d`: `46` blocks, `30,827` moments, `23,602` independent; $a = -176/4096$). All $\kappa_c$ rounded *up* in the sixth decimal place (margins rounded *down* in the fifth):

| Cell | $(\mu_\uparrow, \mu_\downarrow)$ | Extends to | $\kappa_c$ at $T = 0.245$ | $\kappa_c$ at $T = 0.319$ | residual | margin | cert |
|---|---|---|---|---|---|---|---|
| `low` | `(1, -3)` | mirrored, $\mu_\uparrow, \mu_\downarrow \to -\infty$ | `1.239896` | `1.293762` | `1.2e-03` | `0.00787` | `cert/c` |
| `s1` | `(1, -3), (2, -2)` | mirrored | `1.220563, 1.235535` | `1.223715, 1.236396` | `1.9e-03` | `0.01224` | `cert/c` |
| `s2` | `(2, -2), (2.5, -1.5)` | mirrored | `1.236073, 1.243731` | `1.236834, 1.243477` | `1.9e-03` | `0.00404` | `cert/c` |
| `s3` | `(2.5, -1.5), (2.92, -1.08)` | mirrored | `1.242925, 1.246061` | `1.241694, 1.244758` | `3.3e-04` | `0.00171` | `cert/c` |
| `s4` | `(2.92, -1.08), (3.15, -0.85)` | mirrored | `1.246984, 1.245725` | `1.244244, 1.242991` | `7.0e-04` | `0.00079` | `cert/c` |
| `s5` | `(3.15, -0.85), (3.45, -0.55)` | mirrored | `1.246503, 1.238893` | `1.241129, 1.234247` | `3.6e-04` | `0.00127` | `cert/c` |
| `s6` | `(3.45, -0.55), (3.85, -0.15)` | mirrored | `1.241691, 1.223875` | `1.234755, 1.218543` | `2.1e-03` | `0.00608` | `cert/c` |
| `s7` | `(3.85, -0.15), (4.5, 0.5)` | mirrored | `1.231642, 1.189573` | `1.216439, 1.181978` | `3.6e-03` | `0.01613` | `cert/c` |
| `s8` | `(4.5, 0.5), (5.25, 1.25)` | mirrored | `1.189291, 1.146596` | `1.175889, 1.139408` | `2.7e-03` | `0.05848` | `cert/c` |
| `s9` | `(5.25, 1.25), (6, 2)` | mirrored | `1.132914, 1.116317` | `1.120736, 1.105451` | `3.5e-03` | `0.11486` | `cert/c` |
| `q1` | `(1, -2)` | $\mu_\uparrow \to +\infty, \mu_\downarrow \to -\infty$ | `1.148802` | `1.142458` | `1.6e-03` | `0.09897` | `cert/d` |
| `q2` | `(2, -1)` | $\mu_\uparrow \to +\infty, \mu_\downarrow \to -\infty$ | `1.219577` | `1.200365` | `2.2e-03` | `0.02819` | `cert/d` |
| `q3` | `(3, 0)` | $\mu_\uparrow \to +\infty, \mu_\downarrow \to -\infty$ | `1.176371` | `1.162286` | `3.4e-03` | `0.07140` | `cert/d` |
| `q4` | `(4, 1)` | $\mu_\uparrow \to +\infty, \mu_\downarrow \to -\infty$ | `1.105056` | `1.098397` | `3.9e-03` | `0.14271` | `cert/d` |
| `q5` | `(5, 2)` | $\mu_\uparrow \to +\infty, \mu_\downarrow \to -\infty$ | `1.053531` | `1.050553` | `5.1e-03` | `0.19424` | `cert/d` |

Angular condition: $N(O_c) + N(O_s) \le 6.944$ for $|a| = 176/4096$, allowed $9.969$. Verdict: **`ACCEPTED`** for all $\mu_\uparrow, \mu_\downarrow \in \mathbb{R}$ and $0.245 \le T \le 0.319$ with $\lambda \ge 1.000634$ and decay exponent $\lambda/4 \ge 0.250158$ (and for $T \ge 0.319$, at least $0.319\pi/4 \ge 0.250542$). Exact double-run verification matches byte-for-byte after normalizing wall-clock `t=...s` timings (`check_output.txt`).

---

## 7. Verification status & honest scope

| Component | Verification |
|---|---|
| Rotation, $\tilde{w}_i$ cutoff fix, interpolation, high-$T$ $\kappa = 16/\pi^2$ | Written proof (Section 1, after `#5393`, `#6249`, `#6492`) |
| Angular bound & heat-flow Lemma A | Written proof (Section 2, Appendix A.2); integer norm bound via `angular.py` |
| Matrix EEB certificates (`cert/a`) | Exact integer/rational arithmetic via `check_dressed.py` |
| Two-chemical-potential certificates (`cert/c`, `cert/d`) | Exact integer/rational arithmetic + rational polygon cover via `check_field.py` |
| Fixed $N$ and every fixed $(N_\uparrow, N_\downarrow)$ | Written proof by compactness (Sections 5–6; $C$ exists, no explicit value) |
| Hostile tamper resistance | `tamper_test.py` (`16/16` rejected across `check_dressed.py` and `check_field.py`) |
| Search code (`search/`) | Floating point only; **no claim depends on it** |

**Not proved here:** any decay exponent $> 1/4$ below $T^*$; an explicit value of the prefactor $C$ at fixed $N$ or $(N_\uparrow, N_\downarrow)$; Lean 4 formalization; or any statement about whether/where a superconducting transition occurs.

---

## Appendix A. Weights and the angular kernel

### A.1 Sums of weights
Comparing lattice sums with integrals over unit cells gives, for each centre, $\sum_{a_0 < |z| < R} |z|^{-2} = 2\pi \ln(R/a_0) + O(1)$, so $\sum_i w_i = 4\pi \ln(R/a_0) + O(1)$. Similarly $\sum_i w_i^2 = O(\sum |z|^{-4}) = O(1)$, $\sum_{i,\mu} |w_{i+e_\mu} - w_i| = O(\sum |z|^{-3}) + O(1) = O(1)$, and $\sum_i \tilde{w}_i^2 = O(\sum_i w_i^2) = O(1)$.

### A.2 Exponential moment (Lemma A, after `#5393`)
For $k \in \{k_c, k_s\}$, $0 \le \xi \le \lambda_0 < 1/\pi$, and real $|f_i| \le 1$,
$$L^{-2} \sum_{p \in \Lambda} \exp\bigl(\xi \bigl|\sum_i k(i - p) f_i\bigr|\bigr) \le C(\lambda_0).$$
*Proof summary (identical to `#6249` Appendix A.2, from `#5393`).* On the continuous torus with $D = \partial_1^2 - \partial_2^2$ (for $k_c$) or $2\partial_1\partial_2$ (for $k_s$) and heat semigroup $P_t = e^{t\Delta/2}$, define $\mathcal{T}f = \int_{a_0^2/4}^{R^2/4} D P_{2t} f \, dt$. For $\rho > 1$, the functional $\mathcal{B}(F, G) = \rho G \ln G + G u(F)$ with $u(v) = \rho \ln(\rho/(\rho - |v|)) - |v|$ satisfies $-\frac{d}{dt}\int \mathcal{B}(F,G)\,dm \ge \int |\nabla F||\nabla G|\,dm$ (since $\rho u'' = (1+|u'|)^2$), giving $|\int g\mathcal{T}f\,dm| \le \rho \int g \ln g\,dm + u(1)$ and hence $\int e^{|\mathcal{T}f|/\rho}\,dm \le 2 e^{u(1)/\rho}$. Substituting $s = |z|^2/(4t)$ shows the kernel of $\pi \mathcal{T}$ is $(P(z)/|z|^4)[q_1(|z|^2/R^2) - q_1(|z|^2/a_0^2)]$ with $q_1(s) = (1+s)e^{-s}$, differing from $k(z)$ by a uniformly $L^1$-bounded error. Discretizing to unit cells adds a bounded error $C_1$ (since $|\nabla k| = O(|z|^{-3})$ and $|k| = O(|z|^{-2})$), yielding $C(\lambda_0) = 2 e^{\lambda_0 C_1 + \pi\lambda_0 u(1)}$ with $\rho = 1/(\pi\lambda_0) > 1$. $\square$
