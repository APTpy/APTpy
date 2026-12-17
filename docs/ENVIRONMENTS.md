# Local runtime inventory

Package metadata inspected on 2026-12-17. These are the existing developer runtimes,
not clean installs or complete environment lockfiles.

| Package | Base Python 3.13 (candidate/ranges) | xrd_env Python 3.10 (background/isotope/3D) |
| --- | --- | --- |
| apav | 1.4.0 | 1.4.0 |
| numpy | 2.1.3 | 1.26.4 |
| pandas | 2.2.3 | 2.3.3 |
| scipy | 1.16.3 | 1.15.2 |
| periodictable | 2.1.0 | 2.1.0 |
| plotly | 5.24.1 | 7.1.0 |
| lmfit | 1.3.4 | 1.3.4 |
| ipywidgets | 8.1.5 | 8.1.9 |
| ipython | 8.30.0 | 8.37.0 |
| voila | 0.5.13 | Not installed |
| ipykernel | 6.29.5 | 7.1.0 |

The split is intentional in the supplied runtime: Voilà runs in base Python.
The inventory does not imply that every listed package is needed by every module.
Direct dependencies are listed in the root requirements.txt.
