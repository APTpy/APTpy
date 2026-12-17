# Contributing to APTpy

## Author name and citations

The developer's full name is Roohallah Surki Aliabad. Use "Surki Aliabad" as
the family name and "Roohallah" as the given name in citation metadata.
The abbreviated citation form is **Surki Aliabad, R.**

Feedback, tests on new datasets, documentation improvements, and code contributions
are welcome.

## Report an issue

Include the app/module version, macOS version and hardware, steps to reproduce,
expected behavior, actual behavior, and relevant log excerpts. Logs from the main
app are stored under `~/Library/Logs/APTpy/`. Remove private data and local paths
before sharing logs. Small synthetic examples are preferred for public reports.

## Scientific changes

For new ion candidates, provide a publication reference, the exact source
location, reported charge states, and any ambiguity or experimental conditions.
Distinguish reported observations from tentative alternatives. For changes to
ranging or isotope fitting, describe the assumptions and provide a reproducible
example demonstrating the effect.

## Code contributions

The current snapshot is V1.0.80. Preserve project data owned by other modules
through the shared project store. Include synthetic verification for changes
to background integration, identifiability, uncertainty, or spatial assignment.
Keep documentation consistent with available methods and planned tools.
Native build instructions are in docs/BUILDING.md.

Work on a branch, explain the change, and include appropriate verification.
Preserve existing attribution and license notices. Contributions intended for
inclusion in this project are submitted under GPL-3.0-or-later.

Do not commit experimental EPOS/POS files, private project JSON, credentials,
Python environments, or generated app archives. Distribute application binaries
as release assets.
