# Verification Log — PC-3816

- Audited all 8 completed $N = 192$ shards (`results_0.json.gz`–`results_7.json.gz`, `final=true`, zero NaN/Inf, $|\Delta E|/E_0 = 1.852 \times 10^{-12}$, $|\langle S_x\rangle| \le 6.20 \times 10^{-17}$, Parseval residual $\le 3.34 \times 10^{-6}$, `0` GW Cauchy–Schwarz violations).
- Audited `solve.cpp` line-by-line; produced `solve_fixed.cpp.gz` fixing the latent even-$N$ Nyquist defect in `projL()`/`LTspec()`/`gw_*()`, the missing final `gw_history` entry (`30 → 31`), and exposing `dt` and `gw_every`.
- Differentially bounded Nyquist, `gw_every = 1 vs 2`, and `dt = 0.125 vs 0.25` locally at $N = 64$ and $N = 48$ (`OMP_NUM_THREADS=8`), plus matched-$\alpha_{\bar{\theta}} = 0.08$ 3D controls at $N = 48$.
- Validated exact 1D self-similar ODE profiles against Espinosa et al. (2010) (`0.4%–1.9%` agreement) and swept a 1D spherical FV replica (`sph1d_fv.cpp.gz`) from $R/d_{\mathrm{wall}} = 11.49$ to $367.52$ (plus $\Delta r = 0.5$ refinement at $R/d = 45.94$).
- Disentangled the $\alpha_{\bar{\theta}} = \alpha_{\mathrm{in}}/(3 c_s^2)$ confound, the finite-$d_{\mathrm{wall}}$ near-Jouguet suppression (`−34.9%` 1D FV / `−50.0%` 3D `kap_max` at `results_7`), and the $b = 1$ standing acoustic wave ($L/(2c_s) = 3.62\text{–}4.67\,R_*$).
- Verified all cited references via primary arXiv/journal records.
- Ran `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` twice consecutively for byte-identical `check_output.txt` (`7/7` real-observable tamper tests rejected) and verified `LEAK_HITS=0` across all tracked and decompressed `.gz` files.
