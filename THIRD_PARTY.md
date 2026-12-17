# Attribution and third-party resources

APTpy is developed by Roohallah Surki Aliabad as an independent companion project
built on APAV. Its own contributions use GPL-3.0-or-later.

## APAV

- Repository: <https://gitlab.com/jesseds/apav>
- Documentation: <https://apav.readthedocs.io/>
- Publication: <https://doi.org/10.21105/joss.04862>

APAV supplies EPOS/isotope functionality and the background API used here.
Keep its attribution and license notices when redistributing its code.
The supplied adapter redirects import-time logging so read-only package installations
can work; it calls the installed APAV fitting implementation.
APTpy's overlap, uncertainty, and local spatial methods are custom code.

## Dependencies and UI

Sources use NumPy, pandas, SciPy, lmfit, periodictable, Plotly, IPython, ipywidgets,
Voilà, ipykernel, and the Python standard library. Dependencies retain their
licenses. Installed dependency code is not vendored here.

The candidate interface contains a customized Voilà/Jupyter template directory.
Preserve upstream notices. No complete resource provenance/license audit was
performed for this update.

## Scientific references

The notebook preserves NIST links and literature references supporting ion selection.
Overlap source includes a London (2019), Appendix B attribution. Preserve references
and cite the original sources relevant to your analysis.
See `docs/SCIENTIFIC_NOTES.md` for assumptions and bibliographic follow-up.

## Native sources

V1.0.80 includes App.swift and Home.swift. Native metadata and build instructions
are included. The distribution ZIP preserves the supplied app. Apple SDKs,
Python, and installed packages are not bundled by the build helper.
