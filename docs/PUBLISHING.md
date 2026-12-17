# Publishing APTpy updates

Repository: <https://github.com/APTpy/APTpy>

V1.0.80 includes Swift, Python, notebook, HTML, and template sources in `source/`,
native metadata in `packaging/macos/`, and a helper in `scripts/build_macos.sh`.
Preserve examples and historical notes when updating.

Review the diff, run checks recorded in `VALIDATION.md`, commit, and push.
Generated apps and ZIPs remain ignored by Git.

## Application release

For V1.0.80, tag the intended commit `v1.0.80`, use
`RELEASE_NOTES_v1.0.80.md`, and attach:

- `distribution/APTpy-v1.0.80-macOS-arm64.zip`
- `distribution/SHA256SUMS-v1.0.80.txt`

The ZIP preserves the supplied app and its external Python requirements.
GitHub's automatic source archive is a different download.

Review installation on the intended machines and sign/notarize as appropriate
for the audience. Record actual verification; a build or syntax check does not
establish independent scientific validation.

## Citation and archival

Set CITATION.cff's release date when making the actual public release.
Do not reuse the earlier component DOI for the integrated toolbox.
If connected to Zenodo, a new published release can create an archived version.
Verify resulting metadata/DOI and update citation information.
Minor documentation edits need not trigger another software release.
