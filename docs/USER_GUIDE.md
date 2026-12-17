# Workflow guide — V1.0.80

Work on a copy when experimenting. Modules can save changes automatically into
the shared master project.

## 1. Candidate List Maker

Load EPOS, review atomic/molecular candidates and fingerprints, compare spectrum
overlays, and inspect manual/unknown peaks. Save the master project and choose
export locations.

The mass-axis check uses explicitly reviewed reference peaks. Applying the correction
writes a new EPOS copy with the mass-to-charge field adjusted and other event
fields preserved. This is post-export alignment, not a time-of-flight/bowl correction.
Use matching EPOS, calibration, project, and ranges in subsequent modules.

## 2. Range File Maker

Define disjoint integration windows and checked assignments. Range edits save
into the master JSON. Legacy sidecars can restore matching ranges; new state lives
in the master. Keep your own backup.

Resolved exports use elemental stoichiometry. RRNG preserves shared/unassigned
ranges as named entries; RNG requires resolved compositions.
An unresolved named range is not a molecule containing all alternatives.

## 3. Add Background

Fit a general power-law, exponential, or constant curve. Optionally add local
shifted power-law, exponential, constant, linear, or manual total-level models.
Inspect fitting windows and extrapolation before accepting. A manual total level
becomes a signed adjustment relative to the general curve. Models save in the project.

## 4. Isotope Deconvolution

Load the master project and matching EPOS. Exact event counts use half-open ranges;
saved general/local backgrounds integrate over the same windows.
Cached spectra are for plotting. EPOS is required for analysis.

Available methods include a quick single-peak estimate, weighted NNLS, Poisson
MLE, reference-based peak-shape fitting, and MLE with London overlap uncertainty.
Run a method before interpreting its displayed shares. Results remain separate
under `isotope_deconvolution.method_runs`.

Inspect identifiability, mismatch, excluded-candidate conflicts, shares, and
composition tables. Insufficient information can leave a group unavailable.
User-entered shares remain assumptions. Read [SCIENTIFIC_NOTES.md](SCIENTIFIC_NOTES.md).

## 5. 3D Atomic Reconstruction

Load EPOS for XYZ, then RRNG or the matching master project.
Compare up to 16 views with separate elements, assignment models, and display settings.

Assignments can use ranges, random allocation from a saved deconvolution run,
or local spatial MLE with nearest-neighbor/spherical neighborhoods.
Display sampled dots or concentration grids with adjustable smoothing.
Save interactive HTML and view settings, including cameras.

Positions already exist in EPOS. Shared-peak probabilities and local fits are
inference choices, not direct event identities.

## Reporting and planned tools

Record version, EPOS/calibration, candidates, windows, background, fit method,
uncertainty assumptions, and spatial settings. Cite APTpy, APAV, and relevant methods.

Iso Surface Reconstruction, 1D Profile, and Crystallography Analysis remain planned.
