# Depositing paper version 2 (prepared 2026-11-24)

The author's decision (2026-11-24): deposit version 2 now; the cloud run with the instability step comes later.

## What goes into the Zenodo record (a new version of record 10.5281/zenodo.24333833)

| File | What it is |
|---|---|
| `waleffe_re250_cap_v2.pdf` | the paper, built from the deposit copy of the source |
| `waleffe_re250_cap_v2.tex` | the deposit copy of the source: identical to `paper/waleffe_re250_cap_v2.tex` in the bundle except for the two macros below |
| `rigorous-ecs_v0.6.8_2026-11-23.zip` | the bundle named in the paper. Frozen once deposited: never rebuild, rename or re-zip it |

The hashes of the three files are in the project document `DEPOSIT_zenodo_v2_2026-11-24` (a bundle cannot contain its own hash).

## The two macros

The copy of the paper source inside the bundle leaves both empty. The deposit copy fills them:

    \newcommand{\depositdoi}{<DOI that Zenodo reserves for the new version>}
    \newcommand{\bundletwosha}{<sha256 of the bundle>}

Then `pdflatex waleffe_re250_cap_v2` three times. With `\depositdoi` empty the title page shows only "Version 1: doi:10.5281/zenodo.24333833", which is also a valid state to deposit.

## Steps on Zenodo (the author's)

1. Open the record of version 1 and choose "New version". Zenodo shows the DOI reserved for the new version at once.
2. Remove the version 1 files from the draft (they stay in version 1) and upload the three files above.
3. Version field: 2. Publication date: the day of publishing. Description: the abstract of version 2. Licence: as chosen for version 1.
4. Publish, then check that the new DOI resolves and that the page of version 1 points to version 2.

## Changes since the draft of 20 November

- The new reference is now complete and checked at the publisher's page: Rajkotia-Zaheer & Goluskin, J. Fluid Mech. 1026, A8 (published online 29 December 2025, issue of 10 January 2026). The citation label is therefore (2026).
- Abstract: "found no error" now reads "found no error that affects an inequality".
- Paper date 24 November 2026; bundle name v0.6.8.
- Nothing else changed. No code changed between v0.6.7 and v0.6.8.

## State of the claims at deposit

Theorem 1: computer-verified in two executions of the same code, AI-audited, not human-reviewed, no independent implementation. Theorem 2 (energy stability) and the consequences section: computer-verified once, not human-reviewed. Instability: not claimed; the criterion and its tests are in the bundle, the sign for the proved state has not been evaluated.
