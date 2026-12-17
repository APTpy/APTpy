# APTpy V1.0.80

Expands the initial three-module snapshot to five working modules:

- Candidate List Maker with isotope/spectrum review and mass-axis calibration.
- Range File Maker with checked assignments and shared-range exports.
- Add Background with general/local model selection.
- Isotope Deconvolution with multiple methods, exact EPOS integration, fixed saved
  background, conditional intervals, and composition tables.
- 3D Atomic Reconstruction with EPOS views, concentration grids, saved-share/local
  assignments, and view/HTML exports.

Includes shared master-project merging/locking, Swift launcher sources, a native
build helper, and updated installation and scientific documentation.

`APTpy-v1.0.80-macOS-arm64.zip` contains the supplied Apple Silicon app.
External Python runtimes at the documented paths are required.
It is not a self-contained installer; see `docs/INSTALLATION.md`.

Iso surfaces, 1D profiles, and crystallography remain planned.
Spatial assignments are inferred, not measured identities; uncertainty is
conditional on model inputs. Read `docs/VALIDATION.md` for checks actually performed.

Developed by Roohallah Surki Aliabad. Please cite APTpy, APAV, and relevant methods.
