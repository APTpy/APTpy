# APTpy Background integration

General background models: power law (APTpy's existing Poisson fit), exponential decay, and constant level. The selected model, parameters, fit windows, and resulting per-bin background are saved in the project JSON.

Local background models: APAV shifted power law, exponential decay, constant level, linear baseline, and a manual total level entered in counts per bin. The manual total level is converted to a signed adjustment relative to the general curve, so it can sit above or below the general background. Each accepted fit stores its selected model, fit interval, target range, fitted curve, and estimated local counts. APAV fits the residual histogram after subtraction of the saved general background; APTpy applies the local extrapolation only to the selected target range.

The host launches Background with the existing `/opt/anaconda3/envs/xrd_env/bin/python` environment, which must contain APAV 1.4.0 and its dependencies. The installed APAV package attempts to create `apav.log` inside its own installation directory during import; `apav_local.py` routes only this logger to Python logging so read-only installations work. No APAV fitting source is copied or modified.

APAV: Jesse D. Smith and Marcus L. Young, *APAV: An Open-Source Python Package for Mass Spectrum Analysis in Atom Probe Tomography*, JOSS (2023), doi:10.21105/joss.04862. Source: https://gitlab.com/jesseds/apav . APAV is distributed under GPL-2.0-or-later; see its repository LICENSE.
