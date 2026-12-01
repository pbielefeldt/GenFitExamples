# Magnetic Field

**Decision:** the field is a run setting `kBFieldZ` (Tesla) in `GFCylindricalExample.cpp`, wired into `genfit::ConstField(0, 0, kBFieldZ)`. **Default: 0** — tracks stay straight lines.

**Caveats (documented in the code):**
- The Monte-Carlo truth is generated as straight lines, so with B ≠ 0 the truth is no longer exact; the analytic cylinder-exit cross-check is therefore only performed for B = 0.
- With B = 0 the hits carry no information on q/p; the fitted momentum is only constrained by the seed prior. With B ≠ 0, q/p becomes measurable from the curvature.

**Measured (200 events, 325 tracks, all fits converge in both cases):**

| quantity | B = 0 | B = 1.5 T |
|---|---|---|
| residual U mean / RMS | +0.0009 / 0.021 cm | +0.0012 / 0.032 cm |
| residual V mean / RMS | −0.0016 / 0.031 cm | −0.0016 / 0.031 cm |
| pull U RMS | 1.006 | 1.005 |
| pull V RMS | 1.003 | 1.003 |
| p-value mean (expect ≈ 0.5) | 0.498 | 0.512 |

**Interpretation:** pulls stay at width ≈ 1 with and without the field, i.e. the fitted covariances remain consistent. The residual U RMS grows at 1.5 T because the (straight-line) truth is no longer exact while the fitted track follows the field — the expected behavior, not a fit problem.
