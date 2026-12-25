# PC-3816: Constant-$c_s^2$ Surrogate vs. Bag-Model Hydrodynamic Gravitational-Wave Benchmark (Partial Result)

## 1. Problem Scope, Relation to Prior Submissions, and Solver Lineage

**Posed problem (`PC-3816` / `PC-003816`):** *Applicability of bag-model hydrodynamic gravitational-wave fits to realistic phase-transition equations of state.* For specified finite-temperature particle-physics models, compare acoustic gravitational-wave (GW) spectra under the bag EoS ($c_s^2 = 1/3$, temperature-independent vacuum term) versus the underlying effective-potential thermodynamics, determine when expansion modes, allowed wall speeds, or plasma heating change, quantify errors in peak frequency, amplitude, and spectral shape, and benchmark against 3D fluid evolution with realistic nucleation histories.

**What this submission resolves (partial result):** We audit, verify, patch, and analyze **8 completed $N = 192$ 3D periodic relativistic hydrodynamics runs** comparing the bag sound speed $c_s^2 = 1/3$ against softer constant sound speeds $c_s^2 \in \{0.20, 0.25, 0.30\}$ at fixed latent-energy parameter $\alpha_{\mathrm{in}} \equiv \varepsilon_0 / e_{\mathrm{th},0} = 0.08$ and two wall speeds $v_w \in \{0.45, 0.75\}$ (`seed = 3816`, $N_b = 73$, $R_* = 45.9403$, $L/R_* = 4.179$, $d_{\mathrm{wall}} = 1.0$, $\Delta x = 1$, $\Delta t = 0.25$, $t_{\mathrm{end}} = t_c + 5 R_*$). We pair these with exact 1D self-similar hydrodynamic profiles, a 1D spherical finite-volume wall-width convergence sweep (`R/d = 11.49 → 367.52`), and differential 3D `N = 64` and `N = 48` code-audit and matched-$\alpha_{\bar{\theta}}$ controls. **It does NOT simulate a temperature-dependent particle-physics effective-potential EoS, does NOT allow $c_{s,s}^2 \ne c_{s,b}^2$, and does NOT predict absolute $\Omega_{\mathrm{GW}} h^2$ from realistic friction-determined wall speeds.**

**Explicit distinction & shared solver lineage:**
- `PC-6059` (issue `#6191`, accepted): thin-shell **scalar-field-coupled** supercooled transitions using a separate coupled scalar+fluid solver.
- `PC-5502` (issue `#7280`, open): **bag-EoS** ($c_s^2 = 1/3$) study of direct collision-generated vorticity ($f_{T,v} \propto U_f^2$) at $N = 512$, $\alpha \in [0.01, 0.30]$, $v_w \in [0.40, 0.85]$, $t_{\mathrm{end}} = t_c + 2 R_*$.
- `PC-5808` (concurrent problem in the same corpus): studies late-time **GW saturation and effective sourcing duration** at $H R_*$, wall-slowing/growth, and strong $\alpha$. **Disclosure:** `jobs/PC-3816/solve.cpp` and `jobs/PC-5808/solve.cpp` are **byte-identical** copies of a generalized constant-$c_s^2$ Higgsless finite-volume solver extending the `PC-5502` codebase (adding CLI arguments `cs2`, `slow`, `growth`, `HR`; here `slow = growth = HR = 0`). The scientific dataset, parameter grid, physics question, and all auxiliary analyses here are distinct from `PC-5502` and `PC-5808`.

---

## 2. Equation of State and Hidden Strength-Parameter Confound

In `data/solve.cpp.gz`, both symmetric and broken phases share the same constant sound speed squared `s2e` $= c_s^2$:
$$e = e_{\mathrm{th}} + \varepsilon, \qquad p = c_s^2 e_{\mathrm{th}} - \varepsilon, \qquad w = e + p = (1 + c_s^2) e_{\mathrm{th}},$$
with nucleation-time initial state $e_{\mathrm{th},0} = 1$, $w_s = 1 + c_s^2$, and prescribed wall field $\varepsilon(\mathbf{x}, t) = \alpha_{\mathrm{in}}\,\tfrac{1}{2}[1 + \tanh((D(\mathbf{x}) - v_w t)/d_{\mathrm{wall}})]$ (`d_wall = 1.0`, `alpha_in = 0.08`). Because `flux()` evaluates $\varepsilon$ identically on both sides of each face, $T^{\mu\nu} = T^{\mu\nu}_{\mathrm{fl}} - \varepsilon g^{\mu\nu}$ satisfies exact discrete conservation of energy and momentum.

Applying the **pseudotrace** strength parameter of Giese, Konstandin & van de Vis (2020, `arXiv:2004.06995`, `arXiv:2010.09744`), $\bar{\theta} = e - p/c_{s,b}^2$:
$$\bar{\theta}_s = \left(1 + \frac{1}{c_s^2}\right)\varepsilon_0, \qquad \bar{\theta}_b = 0 \implies \alpha_{\bar{\theta}} \equiv \frac{\Delta\bar{\theta}}{3 w_s} = \frac{(1 + 1/c_s^2)\varepsilon_0}{3(1 + c_s^2) e_{\mathrm{th},0}} = \frac{\alpha_{\mathrm{in}}}{3 c_s^2}.$$
Hence holding $\alpha_{\mathrm{in}} = 0.08$ fixed across $c_s^2 = \{1/3, 0.30, 0.25, 0.20\}$ **silently inflates $\alpha_{\bar{\theta}}$** by `0%`, `+11.1%`, `+33.3%`, and `+66.7%` respectively (`0.0800 → 0.0889 → 0.1067 → 0.1333`). At the same time, softening $c_s$ lowers the exact Rankine–Hugoniot Chapman–Jouguet velocity $v_J(c_s^2, \alpha_{\mathrm{in}})$ from `0.7609` to `0.6598`, inducing **two expansion-mode crossings** inside the 8-shard grid:
- At $v_w = 0.45$: crosses $c_s = 0.4472$ at $c_s^2 = 0.20$ (`v_w / c_s = 1.006`), transitioning from **subsonic deflagration** (`results_1..3`) to **supersonic deflagration (hybrid)** (`results_0`).
- At $v_w = 0.75$: crosses $v_J$ between $c_s^2 = 1/3$ (`v_J = 0.7609`, **near-Jouguet hybrid** `results_7`) and $c_s^2 = 0.30$ (`v_J = 0.7384`, **detonation** `results_4..6`).

---

## 3. Line-by-Line Code Audit and Patched Solver (`solve_fixed.cpp.gz`)

Auditing all 403 lines of `solve.cpp`:
- **Verified correct:** Primitive inversion `prims()` (exact quadratic root for $v(S/E')$ with $(1+c_s^2)^2 - 4 c_s^2 x^2 \ge (1-c_s^2)^2 > 0$); Rusanov characteristic speed $a = (v + c_s)/(1 + v c_s)$ with $c_s = \sqrt{c_s^2}$; symmetric TT polarization basis (`ep_`, `ex_`, `sym`); SSP-RK2 time integration; periodic wall-arrival field $D(\mathbf{x})$ (same `Nbubbles = 73`, `Rstar = 45.9403` for both $v_w$ because $\beta \propto v_w$ cancels inside $v_w t$).
- **Fixed defects in `data/solve_fixed.cpp.gz`:**
  1. **Even-$N$ Nyquist-plane Hermitian-symmetry defect in `projL()`/`LTspec()` and axial $|k| = \pi$ modes in `gw_accumulate()`/`gw_spectra()`:** On planes $n_x, n_y,$ or $n_z = N/2$, `kvec()` maps Nyquist to $+N/2$, breaking conjugate symmetry under `c2r` in `projL()` and creating sign ambiguity in `LTspec()`. `solve_fixed.cpp` adds `is_nyq()` (flag `nyq_fix=1`) to zero Nyquist planes in `projL()`, skip them in `LTspec()`, and require $k < \pi$ and non-Nyquist in GW accumulation/spectra.
  2. **Missing final `gw_history` entry:** Original `solve.cpp` wrote `31` snapshots but only `30` `gw_history` records (omitting the final push at line 400). `solve_fixed.cpp` appends the final GW spectrum (`31/31`).
  3. **Configurable `dt` and `gw_every`:** Exposed as optional CLI arguments to bound the right-endpoint `dts = 0.50` Riemann quadrature error.

**Differential bounds from local runs (`data/auxiliary_checks.json.gz`):**

| Test | Comparison | `FULL` rel. diff | `LL` rel. diff | `MIX_LT` rel. diff | `TT` rel. diff | `fT_v` rel. diff | Other |
|---|---|---:|---:|---:|---:|---:|---|
| $N=64$, $v_w=0.45$, $c_s^2=0.20$ | `solve.cpp` vs `solve_fixed.cpp` (`nyq_fix=1`) | `−2.06e-12` | `+1.18e-05` | `−3.50e-05` | `−2.59e-04` | `−5.61e-05` | `fT_q`: `−4.73e-05`, `fT_S`: `−2.55e-05`, `n_hist`: `30 → 31` |
| $N=48$, $v_w=0.45$, $c_s^2=0.20$ | `nyq_fix=0` vs `1` | `−8.25e-12` | — | — | `−7.87e-04` | — | Consistent with $N=64$ |
| $N=48$, $v_w=0.45$, $c_s^2=0.20$ | `gw_every=1` vs `2` | `+1.64e-04` | — | — | — | — | Max bin diff (`b=1..19`): `2.86e-03` |
| $N=48$, $v_w=0.45$, $c_s^2=0.20$ | `dt=0.125` vs `0.25` (`dts=0.25` vs `0.50`) | `+3.27e-03` | — | — | — | — | `K_max`: `+2.21e-03`; UV bin `b=20` (`k=2.62`): `+6.22e-02` |

All Nyquist defects are $\le 7.87 \times 10^{-4}$ even on `TT` (and $\le 2.06 \times 10^{-12}$ on `FULL` at $N=64$), so the archived $N=192$ `PC-3816` shards remain quantitatively valid within the physical resolution bounds below. Note also that the `dts = 0.50` quadrature is accurate to `0.02%` integrated (`0.29%` per bin up to `b=19`) while `dt` refinement introduces `+6.2%` at the highest mode `k = 2.62` at $N=48$.

---

## 4. Complete 8-Shard Audit Table ($N = 192$, $\alpha_{\mathrm{in}} = 0.08$, $R_* = 45.9403$, $t_{\mathrm{end}} = t_c + 5 R_*$)

Every shard has `final = true`, `0` NaN/Inf, strictly monotone $f_v \to 0$, $|\Delta E|/E_0 = 1.852 \times 10^{-12}$, $|\langle S_x\rangle| \le 6.20 \times 10^{-17}$, Parseval residual $\le 3.34 \times 10^{-6}$, `fT_v`/`fT_q` snapshot residuals $\le 3.53 \times 10^{-9}$ / $4.49 \times 10^{-9}$, and `0` GW Cauchy–Schwarz violations.

| Shard | $v_w$ | $c_s^2$ | $c_s$ | $v_w/c_s$ | $\alpha_{\bar{\theta}}$ | $v_J$ | Mode | $K_{\max}$ | $\kappa_{3\mathrm{D}}^{\max}$ | $\kappa_{1\mathrm{D}}^{\mathrm{exact}}$ | $\kappa_{1\mathrm{D}}^{\mathrm{FV}}(45.94)$ | $f_{T,v}^{\mathrm{end}}$ | $S_{\mathrm{GW}}^{\mathrm{FULL}}$ | $f_{b=1}$ | $\langle k R_*\rangle_g$ | UV slope ($b=5\text{–}14$) | $\tilde{\Omega}_{\mathrm{GW}}^{\mathrm{eff}}$ |
|---|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `results_0` | 0.45 | 0.20 | 0.4472 | 1.006 | 0.1333 | 0.6598 | hybrid | 0.02224 | 0.2780 | 0.3822 | 0.3233 | 0.01299 | 0.4946 | 0.384 | 5.26 | `−3.18` | 0.02640 |
| `results_1` | 0.45 | 0.25 | 0.5000 | 0.900 | 0.1067 | 0.7016 | deflagration | 0.02005 | 0.2507 | 0.2952 | 0.2598 | 0.00663 | 0.4298 | 0.348 | 5.24 | `−3.48` | 0.02687 |
| `results_2` | 0.45 | 0.30 | 0.5477 | 0.822 | 0.0889 | 0.7384 | deflagration | 0.01854 | 0.2317 | 0.2312 | 0.2091 | 0.00454 | 0.3430 | 0.328 | 5.05 | `−3.67` | 0.02656 |
| `results_3` | 0.45 | 1/3 | 0.5773 | 0.779 | 0.0800 | 0.7609 | deflagration | 0.01701 | 0.2126 | 0.1992 | 0.1825 | 0.00394 | 0.2833 | 0.317 | 4.90 | `−3.74` | 0.02621 |
| `results_4` | 0.75 | 0.20 | 0.4472 | 1.677 | 0.1333 | 0.6598 | detonation | 0.00837 | 0.1046 | 0.1639 | 0.1492 | 0.00090 | 0.0798 | 0.519 | 3.97 | `−2.88` | 0.03004 |
| `results_5` | 0.75 | 0.25 | 0.5000 | 1.500 | 0.1067 | 0.7016 | detonation | 0.00936 | 0.1170 | 0.1875 | 0.1631 | 0.00119 | 0.0876 | 0.402 | 5.20 | `−2.51` | 0.02655 |
| `results_6` | 0.75 | 0.30 | 0.5477 | 1.369 | 0.0889 | 0.7384 | detonation | 0.01062 | 0.1327 | 0.2258 | 0.1789 | 0.00126 | 0.0981 | 0.315 | 6.73 | `−2.06` | 0.02368 |
| `results_7` | 0.75 | 1/3 | 0.5773 | 1.299 | 0.0800 | 0.7609 | hybrid | 0.01165 | 0.1456 | 0.2914 | 0.1897 | 0.00137 | 0.1007 | 0.235 | 7.97 | `−1.76` | 0.02069 |

**GW source decomposition (`LL`, `TT`, `MIX_LT`):** Pure vortical `TT` power is tiny across this weak/intermediate $\alpha_{\mathrm{in}} = 0.08$ scan (`TT/FULL` $\in [2.13 \times 10^{-6}, 3.55 \times 10^{-5}]$), consistent with `PC-5502` (`#7280`). However, the total non-LL shift $1 - \mathrm{LL}/\mathrm{FULL}$ (dominated by coherent `LL–MIX_LT` interference) grows from `3.57%` (`cs^2 = 1/3`) to **`4.99%`** (`cs^2 = 0.20`) at $v_w = 0.45$ as $f_{T,v}^{\mathrm{end}}$ rises **`3.29×`** (`0.00394 → 0.01299`), while staying `2.04%–2.26%` at $v_w = 0.75$ (`fT_v_end` drops `−34.2%`).

**Dimensionless GW efficiency derivation:** From $\ddot{h}_{ij} + k^2 h_{ij} = 16\pi G \Pi_{ij}^{TT}$ with code shell sums $S_{\mathrm{GW}} = \sum_b \mathrm{FULL}_b$ normalized by $1/N_C^2$, time-averaged $\langle |\dot{h}|^2\rangle = \frac{(16\pi G)^2}{4}(|A_+|^2 + |A_-|^2)$ yields $\Omega_{\mathrm{GW}}/(H R_*)^2 = \frac{3}{4 \bar{e}^2 R_*^2} S_{\mathrm{GW}}$. Matching Hindmarsh et al. (2017, `arXiv:1704.05871`, Eq. (23)) $\Omega_{\mathrm{GW}} = 3 (\int K^2 dt / (\bar{e}^2 R_*)) (H R_*)^2 \tilde{\Omega}_{\mathrm{GW}}^{\mathrm{eff}}$ gives $\tilde{\Omega}_{\mathrm{GW}}^{\mathrm{eff}} = \frac{1}{4} S_{\mathrm{GW}} / (R_* \int K^2 dt)$, reported above. **Restricted to the $N = 192$ ($R_*/d_{\mathrm{wall}} \approx 46$) runs**, at $v_w = 0.45$ the ratio $S_{\mathrm{GW}} / (R_* \int K^2 dt)$ spans `0.1049–0.1075` ($\tilde{\Omega}_{\mathrm{GW}}^{\mathrm{eff}} \in [0.02621, 0.02687]$), flat to `±1.3%` across $c_s^2$, while at $v_w = 0.75$ it spans `0.0828–0.1201` ($\tilde{\Omega}_{\mathrm{GW}}^{\mathrm{eff}}$ rises from `0.02069` to `0.03004`; $\tilde{\Omega}_{\mathrm{GW}}^{\mathrm{eff}} c_s \in [0.0119, 0.0134]$). **Auxiliary $R_*/d_{\mathrm{wall}}$ dependence (`data/auxiliary_checks.json.gz`):** at $v_w = 0.45$ and fixed $\alpha_{\mathrm{in}} = 0.08$, $S_{\mathrm{GW}} / (R_* \int K^2 dt)$ at $N = 48$ ($R_*/d_{\mathrm{wall}} = 11.49$) is `0.158` (`0.1581`, $\tilde{\Omega}_{\mathrm{GW}}^{\mathrm{eff}} = 0.0395$) for the bag ($c_s^2 = 1/3$) versus `0.217` (`0.2171`, $\tilde{\Omega}_{\mathrm{GW}}^{\mathrm{eff}} = 0.0543$) for $c_s^2 = 0.20$ (`+37.3%`), and for $c_s^2 = 0.20$ it falls from `0.217` at $N = 48$ to `0.176` (`0.1760`, $\tilde{\Omega}_{\mathrm{GW}}^{\mathrm{eff}} = 0.0440$) at $N = 64$ ($R_*/d_{\mathrm{wall}} = 15.31$) and `0.106` (`0.1056`, $\tilde{\Omega}_{\mathrm{GW}}^{\mathrm{eff}} = 0.0264$) at $N = 192$ ($R_*/d_{\mathrm{wall}} = 45.94$); at $N = 48$ with matched $\alpha_{\bar{\theta}} = 0.08$ ($\alpha_{\mathrm{in}} = 0.048$), $c_s^2 = 0.20$ gives `0.203` (`0.2033`). Thus **neither the flatness across $c_s^2$ nor the absolute value of $S_{\mathrm{GW}} / (R_* \int K^2 dt)$ (or $\tilde{\Omega}_{\mathrm{GW}}^{\mathrm{eff}}$) is shown to be independent of $R_*/d_{\mathrm{wall}}$.** Compared against the $R_*$-based values $\tilde{\Omega}_{\mathrm{GW}}^{R_*}$ in **Table 4 of Hindmarsh et al. (2017, `arXiv:1704.05871`)** — `0.017–0.020` for intermediate strength ($\alpha_{T_n} = 0.084$: `0.017` at $v_w = 0.44$, `0.018` at $v_w = 0.72$, `0.020` at $v_w = 0.92$) and `0.0032–0.014` for weak transitions ($\alpha_{T_n} = 0.010$) — our $N = 192$ values (`0.0207–0.0300`, with bag values `0.0262` at $v_w = 0.45$ and `0.0207` at $v_w = 0.75$) are of the same order of magnitude but **higher** (by `1.15×–1.54×` for the bag runs at comparable $v_w$, and up to `1.50×` the upper end `0.020` at $v_w = 0.75, c_s^2 = 0.20$). (The often-quoted `8π Ω̃_GW ≃ 0.8 ± 0.1`, i.e., `Ω̃_GW ≃ 0.032`, comes from Hindmarsh et al. 2015 [`arXiv:1504.03291`] using the fluid integral scale rather than $R_*$, and footnote 4 of `arXiv:1704.05871` notes that it was too high by a factor $(2\pi)^3 / (32\pi) \approx 2.47$.)

---

## 5. Disentangling the Three Distortions

### 5.1 Hidden $\alpha_{\bar{\theta}}$ Confound (Exact 1D Self-Similar Hydrodynamics)

Our exact 1D self-similar ODE solver matches the Espinosa et al. (2010) bag fit at $c_s^2 = 1/3, \alpha = 0.08$ to `0.4%–1.9%` across $v_w \in [0.40, 0.85]$ (`data/auxiliary_checks.json.gz`). Comparing $c_s^2 = 0.20$ vs $c_s^2 = 1/3$:
- **$v_w = 0.45$:** Fixed $\alpha_{\mathrm{in}} = 0.08$ boosts exact $K_{1\mathrm{D}}$ by **`+91.9%`** (`0.01594 → 0.03058`). Holding $\alpha_{\bar{\theta}} = 0.08$ ($\alpha_{\mathrm{in}} = 0.048$ at $c_s^2 = 0.20$) yields $K_{1\mathrm{D}} = 0.01518$ (**`−4.8%`** vs bag!) and $K_{1\mathrm{D}} / (w_s \alpha_{\bar{\theta}}) = 0.1581$ vs $0.1494$ (**`+5.8%`**) — confirming the Giese et al. (2020) pseudotrace scaling for deflagrations/near-sonic walls.
- **$v_w = 0.75$:** Crossing $v_J$ drives exact $K_{1\mathrm{D}}$ down **`−43.7%`** even at fixed $\alpha_{\mathrm{in}} = 0.08$ (`0.02332 → 0.01312`), and down **`−79.0%`** at matched $\alpha_{\bar{\theta}} = 0.08$ (`0.02332 → 0.00491`, $K_{1\mathrm{D}}/(w_s\alpha_{\bar{\theta}}): 0.2186 \to 0.0511$, `−76.6%`) — demonstrating that $\alpha_{\bar{\theta}}$-only rescaling fails across the Jouguet crossing.

Compact $N = 48$ 3D matched-$\alpha_{\bar{\theta}}$ controls (`R_* = 11.49`, $R_*/d_{\mathrm{wall}} \approx 11.5$) agree with 1D FV at the same $R/d$ to `0.5%` (`K_max = 0.00591` vs 1D FV `0.00594` at $v_w=0.45, c_s^2=0.20, \alpha_{\mathrm{in}}=0.048$), confirming finite-$d_{\mathrm{wall}}$ attenuation prevents running matched-$\alpha_{\bar{\theta}}$ 3D quantitatively at $N = 48$ (`0.495×` in `K_max` vs continuum `0.952×`!). Crucially, however, this $N = 48$ matched-$\alpha_{\bar{\theta}}$ run yields a total GW shell-power (`FULL`) ratio of **`0.37`** (`0.3702`, `−63%`; `b ≥ 9` ratio `0.68`) at $v_w = 0.45$ (and **`0.15`** [`0.147`] at $v_w = 0.75$), opposite in sign to the fixed-$\alpha_{\mathrm{in}}$ $v_w = 0.45$ change (`2.22×` at $N = 48$, `~1.75×` at $N = 192$), confirming that **the sign of the $v_w = 0.45$ total-power change depends on which strength parameter ($\alpha_{\mathrm{in}}$ vs. $\alpha_{\bar{\theta}}$) is held fixed.**

### 5.2 Finite Wall-Width Suppression (`d_wall = 1.0`, `R_* / d_wall = 45.94`)

A 1D spherical finite-volume replica (`data/sph1d_fv.cpp.gz`) of `solve.cpp`'s MC-limited Rusanov SSP-RK2 scheme converges smoothly toward the exact 1D ODE as $R/d_{\mathrm{wall}} = 23 \to 45.94 \to 91.88 \to 183.76 \to 367.52$:
- At $v_w = 0.45, c_s^2 = 1/3$: `0.1630 → 0.1825 (−8.4% at PC-3816) → 0.1913 → 0.1953 → 0.1972` (exact `0.1992`).
- At $v_w = 0.45, c_s^2 = 0.20$: `0.2600 → 0.3233 (−15.4%) → 0.3540 → 0.3679 → 0.3750` (exact `0.3822`).
- At $v_w = 0.75, c_s^2 = 0.20$: `0.1346 → 0.1492 (−9.0%) → 0.1567 → 0.1604 → 0.1622` (exact `0.1639`).
- **Worst case — `results_7` ($v_w = 0.75, c_s^2 = 1/3$, hybrid with shock–wall gap $\Delta\xi = 0.0017 = 0.08$ cells):** `0.1500 → 0.1897 (−34.9% at PC-3816!) → 0.2206 → 0.2422 → 0.2568` (still `−11.9%` at `R/d = 367.52` vs exact `0.2914`; in 3D `kap_max = 0.1456` is `−50.0%` below exact!). Grid-spacing refinement `dr = 1 → 0.5` at fixed `d_wall = 1.0, R/d = 45.94` adds `+3.7%` (`results_0`) and `+11.0%` (`results_7`), proving physical wall width $d_{\mathrm{wall}} = 1.0$ dominates over $\Delta x = 1$.

Consequently, the 3D `PC-3816` runs *understate* the continuum Jouguet-crossing suppression at $v_w = 0.75$ (`kap_max` `−28.2%` vs exact `−43.7%`).

### 5.3 Box-Scale Standing Mode & Clean Sub-Box UV Spectral Divergence

Because $L/R_* = 4.179$, the lowest mode `b = 1` ($k_1 R_* = 1.503$) carries **`23.5%–51.9%`** of `sum(FULL)` (`results_7` → `results_4`) and exhibits a coherent standing acoustic oscillation with period $T_{b=1} = L/(2 c_s) = 3.62, 3.82, 4.18, 4.67\,R_*$ for $c_s^2 = 1/3, 0.30, 0.25, 0.20$. This oscillation is directly visible in both `K(t)` and `PL_q[b=1]` (e.g., `results_3` drops to `K_min = 0.01009` at `2.85 R_*` and rebounds to `0.01518` at `5.0 R_*`), causing `gw_history` tail oscillations of `−4.7%` to `+9.6%` over the final $1 R_*$ at $v_w = 0.45$ (while $v_w = 0.75$ continues growing `+10.0%` to `+20.5%`). **Raw `K_end / K_tc` must therefore NOT be read as monotonic turbulence decay.**

By contrast, sub-box modes (`b = 5..8`, $k R_* = 7.5\text{–}12.0$, and `b >= 9`, $k R_* \ge 13.5$) grow monotonically and reveal an opposite-sign spectral divergence under $c_s^2: 1/3 \to 0.20$. All 3D ratios below are **single-seed (`seed = 3816`) values**, rounded here and tabulated beside the archived $N = 48$ ($R_*/d_{\mathrm{wall}} \approx 11.5$) controls to display the wall-width dependence (exact unrounded values remain in `summary.json` and `data/auxiliary_checks.json.gz`):

| Ratio ($c_s^2 = 0.20$ vs. bag $1/3$) | $N = 192$ ($R_*/d_{\mathrm{wall}} \approx 46$), fixed $\alpha_{\mathrm{in}} = 0.08$ | $N = 48$ ($R_*/d_{\mathrm{wall}} \approx 11.5$), fixed $\alpha_{\mathrm{in}} = 0.08$ | $N = 48$ ($R_*/d_{\mathrm{wall}} \approx 11.5$), matched $\alpha_{\bar{\theta}} = 0.08$ |
|---|---:|---:|---:|
| Total `FULL`, $v_w = 0.45$ | **`~1.75×` (`~+75%`)** | **`2.22`** | **`0.37`** |
| Total `FULL`, $v_w = 0.75$ | **`~0.79×` (`~−21%`)** | **`0.97`** | `0.15` |
| `b = 5..8`, $v_w = 0.45$ / $v_w = 0.75$ | `~2.00×` / `~0.23×` | — | — |
| `b >= 9` ($k R_* \ge 13.5$), $v_w = 0.45$ | **`~3.0×`** | **`3.94`** | `0.68` |
| `b >= 9` ($k R_* \ge 13.5$), $v_w = 0.75$ | **`~0.11×`** | **`0.167`** | `0.020` |
| `b >= 9` divergence ($v_w = 0.45 / 0.75$) | **`~28×`** | **`23.6`** | — |

- At $N = 192$, fixed $\alpha_{\mathrm{in}} = 0.08$, the $k$-weighted GW spectral shape shifts geometric-mean $k R_*$ by `+7.3%` (`4.90 → 5.26`, UV slope `+0.56` flatter: `−3.74 → −3.18`) at $v_w = 0.45$, versus `−50.2%` (`7.97 → 3.97`, UV slope `−1.12` steeper: `−1.76 → −2.88`) at $v_w = 0.75$.
- At $N = 48$ and matched $\alpha_{\bar{\theta}} = 0.08$ ($\alpha_{\mathrm{in}} = 0.048$ for $c_s^2 = 0.20$), the $v_w = 0.45$ total-power ratio is **`0.37`**, reversing sign relative to fixed $\alpha_{\mathrm{in}}$ (`2.22` at $N = 48$, `~1.75` at $N = 192$): thus **the sign of that change depends on which strength parameter is held fixed**, while the shift between $R_*/d_{\mathrm{wall}} \approx 11.5$ and `46` shows appreciable wall-width dependence in both total and `b >= 9` ratios.

---

## 6. Literature Comparison (Verified References Only)

- **Espinosa, Konstandin, No & Servant (2010), *JCAP* 06 (2010) 028 [`arXiv:1004.4187`]:** Our exact 1D self-similar solver matches their bag-EoS efficiency fit to `0.4%–1.9%` at $c_s^2 = 1/3, \alpha = 0.08$.
- **Hindmarsh, Huber, Rummukainen & Weir (2015), *Phys. Rev. D* 92, 123009 [`arXiv:1504.03291`], and (2017), *Phys. Rev. D* 96, 103520 [`arXiv:1704.05871`] (erratum *PRD* 101, 089902):** Footnote 4 of the 2017 paper notes that the fluid-integral-scale efficiency $8\pi \tilde{\Omega}_{\mathrm{GW}} \simeq 0.8 \pm 0.1$ ($\tilde{\Omega}_{\mathrm{GW}} \simeq 0.032$) reported in the 2015 paper was too high by a factor $(2\pi)^3 / (32\pi) \approx 2.47$. Comparing instead against the $R_*$-based values $\tilde{\Omega}_{\mathrm{GW}}^{R_*}$ in **Table 4 of `arXiv:1704.05871`** — `0.017–0.020` for intermediate strength ($\alpha_{T_n} = 0.084$) and `0.0032–0.014` for weak transitions ($\alpha_{T_n} = 0.010$) — our $N = 192$ values $\tilde{\Omega}_{\mathrm{GW}}^{\mathrm{eff}} \in [0.0207, 0.0300]$ (bag: `0.0262` at $v_w = 0.45$, `0.0207` at $v_w = 0.75$) lie in the same order of magnitude but above Table 4's intermediate-strength range (by `1.15×–1.54×` for the bag runs at comparable $v_w$, and up to `1.50×` the upper end `0.020` at $v_w = 0.75, c_s^2 = 0.20$), and are still $R_*/d_{\mathrm{wall}}$-dependent in the auxiliary $N = 48$ and $N = 64$ runs.
- **Giese, Konstandin & van de Vis (2020), *JCAP* 07 (2020) 057 [`arXiv:2004.06995`], and Giese, Konstandin, Schmitz & van de Vis (2021), *JCAP* 01 (2021) 072 [`arXiv:2010.09744`]:** Directly confirm why holding $\alpha_{\mathrm{in}}$ fixed instead of $\alpha_{\bar{\theta}} = \alpha_{\mathrm{in}}/(3 c_s^2)$ conflates latent-heat scaling with sound-speed physics, and confirm that $\alpha_{\bar{\theta}}$ absorbs nearly all $c_s^2$ dependence for $v_w = 0.45$ (`+5.8%` in $K_{1\mathrm{D}}/(w_s\alpha_{\bar{\theta}})$) but breaks down across the Jouguet crossing at $v_w = 0.75$ (`−76.6%`).
- **Jinno, Konstandin, Rubira & Stomberg (2023), *JCAP* 02 (2023) 011 [`arXiv:2209.04369`]; Caprini et al. (2025), *JHEP* 07 (2025) 217 [`arXiv:2409.03651`]:** Source Higgsless simulation methodology and scaling of GW amplitude with $\int K(t)^2 dt$. At $v_w = 0.45$, flatness of $S_{\mathrm{GW}}/(R_* \int K^2 dt)$ to `±1.3%` across $c_s^2$ holds **only in the $N = 192$ ($R_*/d_{\mathrm{wall}} \approx 46$) runs** (`0.1049–0.1075`); in `data/auxiliary_checks.json.gz`, the same quantity at $N = 48$ ($R_*/d_{\mathrm{wall}} \approx 11.5$) is `0.158` (bag) vs. `0.217` ($c_s^2 = 0.20$), and for $c_s^2 = 0.20$ it drops from `0.217` ($N = 48$) to `0.176` ($N = 64$) to `0.106` ($N = 192$), so neither flatness nor absolute value is shown to be independent of $R_*/d_{\mathrm{wall}}$.
- **Athron, Balázs, Fowlie, Morris & Wu (2024), *Prog. Part. Nucl. Phys.* 135, 104094 [`arXiv:2305.02357`]; Wang, Tian & Balázs [`arXiv:2409.06599`]; Tian, Wang & Balázs (2025), *EPJC* 85, 1091 [`arXiv:2409.14505`]; Barni, Blasi, Madge & Vanvlasselaer (2026), *JCAP* 03 (2026) 066 [`arXiv:2510.21439`]; Mäki [`arXiv:2511.20436`]; Searle & Balázs [`arXiv:2608.30115`]:** Place this constant-$c_s^2$ 3D benchmark in context relative to full effective-potential EoS, asymmetric $c_{s,s} \ne c_{s,b}$, and sound-shell-model extensions (all noting large hydrodynamic/GW shifts when changing $c_s$ crosses expansion-mode boundaries).

---

## 7. Honest Open Boundaries

1. **Surrogate EoS only:** Constant $c_{s,s}^2 = c_{s,b}^2 = c_s^2$, not a temperature-dependent particle-physics effective potential with $c_{s,s}(T) \ne c_{s,b}(T)$.
2. **Matched-$\alpha_{\bar{\theta}}$ missing at $N = 192$:** Only fixed-$\alpha_{\mathrm{in}} = 0.08$ runs exist at $N = 192$; matched-$\alpha_{\bar{\theta}}$ is established exactly in 1D (plus wall-width-limited $N = 48$ checks).
3. **Single realization & small box ($L/R_* = 4.18$, `seed = 3816`):** No ensemble error bars; `b = 1` carries `23.5%–51.9%` of `FULL` and phase-modulates `K(t)`.
4. **Finite wall width ($R_*/d_{\mathrm{wall}} = 45.94$ at $N = 192$, `11.49` at $N = 48$):** Suppresses the near-Jouguet hybrid `results_7` by `−34.9%` in 1D FV (`−50.0%` in 3D `kap_max`), shifts the fixed-$\alpha_{\mathrm{in}}$ `FULL` and `b >= 9` ratios between $N = 48$ and $N = 192$ (`2.22 → ~1.75`, `0.97 → ~0.79`, `3.94 → ~3.0`, `0.167 → ~0.11`), and changes $S_{\mathrm{GW}}/(R_* \int K^2 dt)$ for $c_s^2 = 0.20, v_w = 0.45$ from `0.217` ($N = 48$) to `0.176` ($N = 64$) to `0.106` ($N = 192$), so neither the $\int K^2 dt$ efficiency normalization nor its flatness across $c_s^2$ is shown to be $R_*/d_{\mathrm{wall}}$-independent.
5. **Fixed wall speed, flat spacetime, unnormalized shell sums:** No dynamical wall friction/slowing, no Hubble dilution ($H R_* = 0$), and $v_w = 0.75$ runs are still growing `+10%–20%` during the final $1 R_*$.
