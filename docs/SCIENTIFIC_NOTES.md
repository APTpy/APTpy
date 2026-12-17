# Scientific scope and limitations — V1.0.80

## Candidates and calibration

The original catalogue concerns Fe–C–Mn–Al–Si-based alloys and related AHSS.
Consult the scientific references preserved in the candidate notebook.
Calculated positions and possible formulas do not establish detected identities.

Mass-axis calibration uses reviewed isolated references and writes a new EPOS.
It is not a correction of time of flight, detector bowl effects, or reconstruction physics.

## Background and overlap modelling

APAV supplies isotope patterns and local background fitting. APTpy implements the
connected mixture solvers using SciPy and other libraries.
Saved background integrates over the same windows as EPOS events and remains
fixed during fitting and bootstrap.

Fits assume selected candidates, fixed abundances, and suitable isotope-window
capture. Shape fitting requires enough isolated reference data.
Insufficient independent isotope windows cannot yield a unique split.

## Conditional uncertainty

The London-labelled method uses the fixed-background Poisson information matrix:
`I = A.T @ diag(1 / (A @ theta + background)) @ A`.
Interior identifiable solutions can support a Wald covariance; singular/boundary
solutions do not receive a claimed Wald standard error.

Its 600 Poisson Monte Carlo refits propagate counting variation through ion totals,
stoichiometry, atom totals, at.% and wt.%. Displayed `value ± error` uses half the
2.5–97.5 percentile interval width, not a standard deviation.
Methods retain separate results; inspect their metadata.

User-entered shares have no estimated confidence intervals. Candidate identity,
calibration, background choice, range edges, abundance-model uncertainty, and
model mismatch are not converted into total error bars.
Review mismatch/identifiability diagnostics before interpreting intervals.

The source attributes the overlap curvature to London (2019), Appendix B.
The attribution is preserved; verify the full publication reference and applicability
before describing the implementation as reproducing a published method in a paper.

## Spatial analysis

The 3D tool visualizes coordinates already in EPOS. It does not derive positions
from raw detector/time-of-flight data. Saved-share random allocation and local
spatial MLE are conditional assignments, not measured event identities.
Neighborhood, smoothing, voxel width, sampling, and inference choices affect displays.

Iso surfaces, 1D profiles, and crystallography remain planned home-screen entries.

## Verification

Module READMEs retain historical version notes and checks. Current repository
checks are recorded in [VALIDATION.md](VALIDATION.md); those do not replace
independent validation against characterized experimental datasets.
