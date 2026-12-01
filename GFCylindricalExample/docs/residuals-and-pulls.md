# Residuals and Pulls — Definitions and Measured Results

**Definitions** (residuals.h), evaluated at the per-track read-out plane (perpendicular to the fitted track at its POCA to the Z axis):

- Residual: fitted minus truth in the plane's u/v coordinates (5D state entries 3/4; both fitted and truth states extrapolated onto the plane with `extrapolateToPlane`).
- Pull: residual divided by the fitted uncertainty in the same plane coordinate (√cov(3,3) / √cov(4,4) of the full `MeasuredStateOnPlane`).
- Additionally the fit p-value (`FitStatus::getPVal()`) is collected per track.

**Expectations:** residuals centered at 0 and not skewed (symmetric Gaussian hit smearing, unbiased fit); pulls centered at 0 with width 1 (validates the fitted covariance); p-values flat in [0,1] with mean ≈ 0.5 **only with a magnetic field** — at B = 0, q/p is unconstrained, so χ² has 2N−4 real degrees of freedom while GenFit reports NDF = 2N−5, and the p-value mean sits below 0.5 (expected effect, measured 0.492 at 2000 events; see CONTRIBUTING.md). The p-value histogram is saved to `pvalues.png/.pdf`.

**Measured** (2000 events, 3449 tracks, B = 0, `genfit:02-03-00-2` image):

- 3449/3449 fits converge; 2/3449 fitted tracks do not cross the cylinder (handled gracefully).
- Residual U: mean −1.4e-5 ± 3.4e-4 cm, RMS 0.020 cm. Residual V: mean +5.1e-5 ± 3.5e-4 cm, RMS 0.021 cm.
- Pull U: mean +0.001 ± 0.017, RMS 0.992. Pull V: mean +0.003 ± 0.017, RMS 1.014.
- p-value mean: 0.492.

All expectations are met. Note: with only 200 events the pull-V mean was 0.12 ± 0.05 (≈ 2.3σ from 0) — a statistical fluctuation; at 2000 events (≈ 10× statistics, mean error ≈ 1/√N ≈ 0.017) it is 0.003 ± 0.017, consistent with 0. This is why `kNumEvents = 2000`. Output: `residuals.png/.pdf`, `pulls.png/.pdf` (gitignored).
