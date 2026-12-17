# APTpy

![APTpy logo](assets/aptpy-logo.png)

**A graphical Python toolbox for atom-probe tomography data analysis — V1.0.80.**

[Download APTpy](https://github.com/APTpy/APTpy/releases/tag/v1.0.80) ·
[Example files](examples/865/) · [User guide](docs/USER_GUIDE.md)

APTpy combines candidate exploration, ranging, background modelling, isotope-overlap
analysis, and visualization of reconstructed atomic positions in a common macOS
interface. Developed by **Roohallah Surki Aliabad**, it is an independent companion
project built on [APAV](https://gitlab.com/jesseds/apav).

The original scientific focus is Fe–C–Mn–Al–Si-based alloys and related advanced
high-strength steels. The wider aim is accessible, systematic APT analysis without
writing code for routine tasks.

## Working tools

| Tool | Available in V1.0.80 |
| --- | --- |
| Candidate List Maker | Literature-informed atomic/molecular ions, isotope fingerprints, spectrum overlays, manual/unknown peak review, saving, and user-reviewed mass-axis calibration. |
| Range File Maker | Integration windows, checked candidate assignments, shared/unassigned ranges, and RRNG/RNG export. |
| Add Background | General power-law, exponential, or constant background; local shifted power-law, exponential, constant, linear, or manually specified total background. |
| Isotope Deconvolution | Exact EPOS integration with saved background, multiple fitting approaches, conditional intervals, composition tables, and per-method saved results. |
| 3D Atomic Reconstruction | Existing EPOS coordinates, up to 16 comparison views, concentration grids, saved-share/local overlap assignments, and HTML/view-setting exports. |

**Iso Surface Reconstruction**, **1D Profile**, and **Crystallography Analysis**
appear on the home screen as planned tools. They are unavailable in this version.

## Workflow and project saving

```text
EPOS → candidate/isotope review → ranges → background
     → isotope deconvolution → composition and 3D comparison → exports
```

The modules share a master JSON, typically `<filename>_APTpy.json`.
Changes merge under an operating-system file lock and are saved by atomic replacement,
preserving other modules' data. A small `.save-lock` file may remain next to a
project; it is not an analysis backup. Keep your own backup before editing.

Read the [user guide](docs/USER_GUIDE.md) and [scientific notes](docs/SCIENTIFIC_NOTES.md).

## Installation

The supplied app is an **Apple Silicon macOS** executable. Metadata declares macOS 12
or later; compatibility across OS versions has not been established here.
**Python and its packages are external, not bundled.**

| Runtime | Interpreter expected by the app |
| --- | --- |
| Native host, candidate, ranging | `/opt/anaconda3/bin/python3` |
| Background, isotope analysis, reconstruction | `/opt/anaconda3/envs/xrd_env/bin/python` |

This is a developer-configured app, not yet a portable installer. Installing into
an unrelated virtual environment does not change those paths.

For source-based use, start with:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

See [INSTALLATION.md](docs/INSTALLATION.md) for individual module commands.
The Swift launcher sources are now included. Build a separate app copy with:

```bash
bash scripts/build_macos.sh
```

See [BUILDING.md](docs/BUILDING.md). Building does not install Python or remove the
interpreter requirements. Developer ID signing/notarization is not claimed.

## Source and downloads

Repository: [APTpy/APTpy](https://github.com/APTpy/APTpy).
Download the app ZIP and checksum from the
[V1.0.80 release](https://github.com/APTpy/APTpy/releases/tag/v1.0.80).
The automatic GitHub source ZIP is not the app download.

```text
source/                 Python, Swift, notebook, HTML, and UI resources
source/candidate/       Candidates, spectra, and mass-axis calibration
source/ranges/          Range editor and exports
source/background/      General/local background and APAV adapter
source/isotope/         Overlap solvers, uncertainty, and composition
source/reconstruction/  EPOS position visualization and spatial assignment
packaging/macos/        Application metadata
scripts/                Native build helper
docs/                   Installation, workflow, science, and verification
examples/865/           Latest supplied project JSON and RRNG example
distribution/           Local app archives, ignored by Git
```

## Examples

[Example 865](examples/865/README.md) contains two simply named files:
`865_APTpy.json` and `865.RRNG`. The project includes the saved spectrum,
background, and MLE analysis. **The matching `865.epos` will be added later.**
Raw EPOS is required to rerun isotope analysis or visualize XYZ positions.
The JSON has 64 ranges; the supplied RRNG has 62, so review their snapshot
differences before using them interchangeably. Copy the example before editing.

## Relationship to APAV

The motivation follows APAV's FAQ discussion of a GUI alongside its Python library.
APTpy is independent and is not an official APAV interface.

APAV supplies EPOS/isotope functionality and the local background API.
APTpy supplies its graphical workflow, persistence, custom overlap solvers, and
spatial-assignment logic, using SciPy and other Python libraries.
The custom overlap and local spatial methods are not APAV built-in solvers.

## Interpretation and verification

Candidate positions do not establish identities. Review assignments, integration
windows, background choices, experimental conditions, and fit diagnostics.
Intervals are conditional on model inputs; they do not represent total uncertainty.

Random or local spatial assignment does not prove individual event identity.
The 3D module visualizes coordinates already stored in EPOS rather than
reconstructing positions from raw time of flight.

[VALIDATION.md](docs/VALIDATION.md) records checks performed for this update.
Historical checks in module notes do not imply independent validation of all
V1.0.80 workflows.

## Acknowledgment and citation

Please cite the version used and acknowledge **Roohallah Surki Aliabad**.

> The authors acknowledge Roohallah Surki Aliabad for developing APTpy, a graphical
> Python toolbox for candidate exploration, ranging, background modelling,
> isotope-overlap analysis, and visualization of atom-probe tomography data, built on APAV.

Suggested citation:

> Aliabad, R. S. (2026). *APTpy* (Version 1.0.80) [Computer software].
> GitHub. <https://github.com/APTpy/APTpy>. Include the access date or the DOI of
> the specific integrated-toolbox release once available.

[CITATION.cff](CITATION.cff) provides machine-readable metadata.
The earlier Spectrum Analyser v1.0.1 DOI,
[10.5281/zenodo.23296361](https://doi.org/10.5281/zenodo.23296361),
does not identify the integrated V1.0.80 toolbox.

Please cite APAV separately:

> Smith, J. D., & Young, M. L. (2023). APAV: An Open-Source Python Package for Mass
> Spectrum Analysis in Atom Probe Tomography. *Journal of Open Source Software*,
> 8(83), 4862. <https://doi.org/10.21105/joss.04862>

Also cite the relevant ion-assignment literature and scientific methods.

## License and contributions

Copyright © 2026 Roohallah Surki Aliabad.
APTpy's own contributions use **GPL-3.0-or-later**; see [LICENSE](LICENSE).
Dependencies retain their licenses and notices: [THIRD_PARTY.md](THIRD_PARTY.md).
Citation requests do not add license restrictions.

Feedback and contributions are welcome: [CONTRIBUTING.md](CONTRIBUTING.md).
