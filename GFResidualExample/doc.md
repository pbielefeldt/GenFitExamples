# Documentation: Residuals, Pulls, and Error Analysis in GenFit

The goal of this code is to provide a simulation-based study of track fitting performance using GenFit, focusing on residual and pull distributions.
The implementation mimics a simplified detector scenario in which spacepoint measurements are obtained along a particle trajectory, deliberately omitting detector geometry, magnetic field, and material effects for clarity.
Units are GenFit2 defaults: lengths in cm, momenta in GeV/c.

## **Overview**

- **Measurement Generation:**
  The code generates randomly spaced reference points along a random straight-line trajectory (direction drawn from a narrow cone around (1,1,1)).
  Measurements are smeared around these points with isotropic Gaussian noise of width `SMEAR`.

- **Track Fitting:**
  The track seed is set to the true starting point and direction; the Kalman filter then fits the track to the smeared measurements.

- **Residuals and Pulls:**
  After fitting, one residual and one pull per track are calculated at the virtual read-out plane (two 1D values, U and V), filling histograms over many runs.

- **Statistical Interpretation:**
  If the fit determines the track parameters and their errors correctly, the pull distributions are Gaussians of width σ = 1 and mean 0.

---

## **Track Representation and State Vector**

The example uses GenFit's `RKTrackRep` (Runge-Kutta track representation).

The plane state vector of `RKTrackRep` is 5-dimensional:
```
x_k = (q/p, u', v', u, v)^T
```
where `u` and `v` are the coordinates in the chosen detector plane and `w = u × v` is the plane normal.
The plane coordinates are entries 3 and 4, with variances `cov(3,3)` and `cov(4,4)`.

Although the propagation is trivial here (straight lines, B = 0), using `RKTrackRep` keeps the covariance propagation and extrapolation machinery fully exercised, and generalizes directly to magnetic fields.

## **Read-Out Plane**

Each measurement is a spacepoint (no intrinsic plane), but residuals must be evaluated in a well-defined coordinate system.
Thus one virtual read-out plane is defined per **track**:

- **Origin:** the first *smeared measurement* (`track.getPoint(0)`'s raw measurement), not the first MC truth point.
- **Normal:** the unit vector from the first to the last smeared point.
- **Axes (U, V):** an explicit right-handed frame built with the three-argument constructor `DetPlane(o, u, v)`, with **U = n × ẑ** and **V = n × U**. Choosing U/V independently of the hits matters: the two-argument `DetPlane(o, n)` constructor orients U/V via `n.Orthogonal()`, which switches on the smallest component of the *smeared* normal, so the first hit's noise picks the V direction while also pulling the fit — that produced a small residual-V bias (≈ −0.007 cm, −6σ at 50 000 tracks) which disappears with the explicit frame (verified at 50 000 tracks).

## **Residual Calculation**

The **residual** is the difference between the fitted and true positions at the read-out plane, in plane coordinates:
```
Residual_U = (fitted u) - (truth u)     [state entry 3 vs DetPlane::straightLineToPlane]
Residual_V = (fitted v) - (truth v)     [state entry 4]
```
It is **fitted minus truth** (not fitted minus measured), computed **once per track** at the read-out plane (not once per measurement).
The truth intersection in plane coordinates comes from `DetPlane::straightLineToPlane(refStart, refDir)`.

## **Pull Calculation**

```
Pull_{U/V} = Residual_{U/V} / sqrt(cov(3,3) / cov(4,4))
```
The variances are the diagonal entries of the 5D fitted covariance in plane coordinates — identical to projecting the 6D position covariance onto the U/V axes (`u^T C u`), but the GenFit-native form.

**Expectations:** residuals centered at 0; their width is the *track error at the plane*, not `SMEAR` itself. The read-out plane sits at the first hit — the edge of the measured track, where the lever arm is largest — so the error there is ≈ **2·`SMEAR`/sqrt(N)`** (measured σ ≈ 0.245 for `SMEAR = 0.5`, N = 15; near the track center ≈ `SMEAR`/sqrt(N)). Pulls centered at 0 with width 1 — independent of `SMEAR`, because the fitted covariance scales with the smearing.

**p-value caveat at B = 0:** GenFit reports NDF = 2N − 5, but without a field q/p is unconstrained, so χ² really has 2N − 4 degrees of freedom; the p-value distribution is therefore not flat and its mean sits below 0.5 (expected, measured ≈ 0.46 at N = 15).

## **Technical Caveats and Physical Limitations**

- No detector geometry or material effects (vacuum world, `setNoEffects`): no multiple scattering or energy loss.
- No magnetic field: tracks are straight lines.
- Directions confined to a narrow cone around (1,1,1). U and V are statistically identical because the smearing is isotropic, not because of the cone.
- Fit failures are counted, not analyzed further.

## **References**

1. [GenFit: A Generic Track-Fitting Toolkit, Höppner et al., NIM A 620 (2010) 518–525](https://doi.org/10.1016/j.nima.2010.03.136)
2. [Everything you always wanted to know about pulls: CDF Technical Report 5776](https://hep-physics.rockefeller.edu/luc/technical_reports/cdf5776_pulls.pdf)
3. [GenFit source code](https://github.com/GenFit/GenFit)
