# Isotope deconvolution

This module integrates detected events directly from the user-selected EPOS
file in half-open peak ranges. The saved general background curve and any
accepted local background curves are integrated in matching ranges, including
fractions of edge histogram bins. Those background estimates are fixed while
fitting ion totals and are saved separately by component in `range_fit`.

APAV `IsotopeSeries(..., threshold=0)` supplies the exact isotope masses and
natural abundances for each selected ion. The nonnegative Poisson likelihood
fit and parametric bootstrap use SciPy because they solve the connected,
range-specific candidate mixture used here. APAV supplies fingerprints, not
this custom overlap solver. The fitted shares describe range counts, not
identities of individual detected ions or the detailed mass shape of each
overlapping peak.

V1.0.66 offers a quick single-peak estimate, weighted nonnegative least
squares, the existing Poisson MLE, and a full peak-shape fit based on isolated
reference peaks in the selected EPOS file. Shape fitting requires sufficient
exclusive reference data and reports unavailable if these data cannot constrain
a shape. It uses a uniform distribution of the fixed saved background *within
each range* and holds the learned shape fixed for bootstrap intervals. The
fitted contributions do not prove individual ion identities.
The Shared peaks display follows the method most recently run. It labels that
method and shows its range shares to two decimal places. Selecting a method
without running it leaves the previous result visible and says so. A method
that cannot estimate a group leaves its shares unavailable rather than showing
the baseline MLE split.
Each method's outputs live in `isotope_deconvolution.method_runs` in the same
project JSON. The 95% intervals propagate counting variation through ion totals,
atom totals, at.% and wt.%; they do not capture candidate, calibration, range,
background or abundance-model uncertainty.

If an overlap has two candidates but only one independent isotope window,
neither MLE nor NNLS can determine a unique split. Other ion groups still
receive their count intervals. For a single unresolved, same-element group,
the composition table gives an envelope covering both extreme assignments
and 95% counting variation, without presenting a unique composition point.

The plot displays the cached spectrum (for visualization only), APAV's
theoretical isotope positions as colored vertical sticks, and the fitted
signal shares beneath the relevant peak ranges. EPOS is required for analysis;
projects without a saved EPOS path offer a file picker.

Background and natural isotope ratios are treated as fixed in the bootstrap.
Using the wrong EPOS, stale calibration or altered ranges invalidates the
comparison. Inspect the group fit diagnostics before interpreting a split.

### MLE — London overlap uncertainty (v1.0.74)

This separate method preserves the existing Poisson MLE output. For each connected
isotope group it fits nonnegative ion intensities using the saved range counts and
fixed background. Its expected overlap information matrix is
`I = A.T @ diag(1 / (A @ theta + background)) @ A` (the fixed-background
Poisson extension of London's likelihood curvature). The inverse information
matrix gives the interior-parameter Wald covariance; singular or boundary cases
have no claimed Wald SE. The group diagnostic records the covariance and fit
check. Six hundred independent Poisson Monte Carlo refits provide conditional
95% intervals for the shares and full ion counts, with every draw passed through
molecular stoichiometry to elemental atom counts, at.% and wt.%. The visible
`value ± error` uses half the 2.5–97.5 percentile interval width. Raw bounds
are retained in the JSON; `±` is a compact presentation of that interval, not
its standard deviation.

For user-assigned unresolved ranges, Recalculate samples each affected observed
range count while holding the user percentages fixed, combines it with each
method's saved fitted draws, and recomputes the complete composition interval.
The user percentages have no estimated confidence interval. Model mismatch,
background, range-edge, isotope abundance and candidate identity uncertainties
are not converted into an arbitrary error bar; the London table flags elements
in a mismatched group. Conditional intervals must not be interpreted as total
uncertainty when the group fit fails. The application stores each method and
its draws separately under `isotope_deconvolution.method_runs`.

### v1.0.75 JSON correction

Monte Carlo sample columns for unidentified groups intentionally contain NaN
internally. The project and HTTP response now serialize these entries as JSON
`null` before strict JSON encoding. No inferred shares or invented numeric
uncertainties are substituted. The atomic project merge therefore works for
regular MLE even when a group such as C+/C2++ is unidentifiable.
