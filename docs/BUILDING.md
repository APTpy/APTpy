# Build the native macOS app

V1.0.80 includes `source/App.swift`, `source/Home.swift`, and the resources used by
the native window. Use an Apple Silicon Mac with Apple's command-line developer
tools and a suitable macOS SDK.

```bash
bash scripts/build_macos.sh
```

The script compiles both Swift sources, copies resources and metadata, and applies
an ad-hoc signature. It creates a unique directory under `build/` and prints its path.
It does not overwrite the supplied app.

An ad-hoc signature is not Developer ID signing or notarization. Compatibility
depends on the SDK/compiler; Info.plist alone does not establish OS support.
Python/package installation remains separate. Current interpreter paths appear
in both `source/App.swift` and `source/runtime.py`.

This is a source rebuild, not a claim of byte-for-byte reproduction.
