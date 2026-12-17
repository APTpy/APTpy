# Installation — V1.0.80

The supplied executable is Apple Silicon (`arm64`). Metadata declares macOS 12 or
later; clean-machine compatibility has not been established.

Python is external. The native host, candidate, and range modules expect
`/opt/anaconda3/bin/python3`. Background, isotope analysis, and reconstruction use
`/opt/anaconda3/envs/xrd_env/bin/python`. The background adapter uses APAV 1.4.0's API.
Installing in another virtual environment does not configure the supplied app.

Logs: `~/Library/Logs/APTpy/`, with candidate, ranges, background, isotope, and
reconstruction log files. Services bind to dynamically selected `127.0.0.1` ports.

## Source-based launch

From the repository root:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
export APTPY_RESOURCES="$PWD/source"
```

Candidate interface:

```bash
cd source/candidate
JUPYTER_PATH="$APTPY_RESOURCES/candidate/jupyter" python -m voila "1- APTpy-Spectrum Analyser-V1.0.2.ipynb"
```

For another module, use a separate terminal, activate the environment, return to
the repository root, and export `APTPY_RESOURCES` as above. Run the desired command:

```bash
python source/ranges/server.py
python source/background/server.py
python source/isotope/server.py
python source/reconstruction/server.py
```

These open separate local interfaces, not the integrated native window.
macOS dialogs and `fcntl` locking make this snapshot macOS-oriented.
The separate Windows build project is not part of this update.
The old notebook filename is a component label, not the integrated version.

See [BUILDING.md](BUILDING.md) to rebuild the native app.
Review both `source/App.swift` and `source/runtime.py` when adapting interpreter paths.

`requirements.txt` lists direct dependencies; `ENVIRONMENTS.md` records versions
found in the local runtimes. Neither is a complete environment lock.
