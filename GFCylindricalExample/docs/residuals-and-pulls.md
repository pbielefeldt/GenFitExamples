# Residuals and Pulls — Definitions and Measured Results

**Definitions** (residuals.h):
- Residual at the per-track read-out plane: fitted position minus the truth line's intersection with the plane, projected onto the plane's U and V axes (two 1D residuals per track).
- Pull: residual divided by the fitted position uncertainty projected onto the same plane axis (from the full `MeasuredStateOnPlane` covariance).
- Additionally the fit p-value (`FitStatus::getPVal()`) is collected per track.

**Expectations:** residuals centered at 0 and not skewed (symmetric Gaussian hit smearing, unbiased fit); pulls centered at 0 with width 1 (validates the fitted covariance); p-values flat in [0,1] with mean ≈ 0.5.

**Measured** (200 events, 325 tracks, B = 0, `genfit:02-03-00-2` image):

- 325/325 fits converge; 12/325 fitted tracks do not cross the cylinder (handled gracefully).
- Residual U: mean +0.0009 cm, RMS 0.021 cm. Residual V: mean −0.0016 cm, RMS 0.031 cm.
- Pull U: mean +0.040, RMS 1.006. Pull V: mean −0.055, RMS 1.003.
- p-value mean: 0.498.

All expectations are met. Output: `residuals.png/.pdf` and `pulls.png/.pdf` (gitignored).
