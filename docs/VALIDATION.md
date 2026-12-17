# V1.0.80 repository verification

Performed on the developer's Apple Silicon Mac on 2026-12-17.

## Completed checks

- Copied resources match the supplied V1.0.80 app by SHA-256 (71 resource files,
  including locally ignored files). No app source logic was changed for this update.
  A later documentation-only edit corrected the author citation in the notebook;
  its citation text now differs from that in the preserved supplied-app archive.
- All Python source and notebook code cells parse successfully; the notebook has
  no saved execution outputs.
- Application metadata reports 1.0.80; the supplied executable is arm64.
- The included Swift sources compile using scripts/build_macos.sh; the resulting
  separate app passes local ad-hoc signature verification.
- Range, background, isotope, and reconstruction servers start using their
  configured local runtimes and return HTTP 200 on their landing pages.
- Candidate Voilà starts and serves the customized template logo with HTTP 200.
  Notebook execution and interactive candidate operations were not exercised.
- The supplied-app ZIP passes archive integrity checks; a SHA-256 checksum
  accompanies it in distribution/.
- Four synthetic regression tests pass under the xrd_env Python runtime.

## Synthetic tests

Run from the repository root in an environment with NumPy and SciPy:

```bash
python -B -m unittest discover -s tests -v
```

The tests cover:

1. Module-preserving project merging, no-clobber creation, and rejection of
   nonfinite JSON without corrupting the existing project.
2. Mass calibration changing only mass-field bytes in a new EPOS copy and
   refusing to overwrite an existing destination.
3. Half-open exact EPOS counting and preservation/readback of XYZ.
4. Fractional background edge-bin integration and a known identifiable
   fixed-background Poisson mixture.

## Limits

These are source, build, server, and synthetic checks. They do not establish
clean-machine installation, complete interactive GUI behavior, accuracy for all
experimental spectra, all inference-method branches, commercial range-file
compatibility, or independent scientific validation.
No user's experimental EPOS or example project was modified by these tests.
