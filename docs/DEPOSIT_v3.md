# Depositing paper version 3 (prepared 2026-11-26, revised 2026-11-27)

The author's decision (2026-11-26): version 2 was never deposited; version 3, written around the Re = 224 run, is deposited in its place. `docs/DEPOSIT_v2.md` is kept for the record and is superseded.

## What goes into the Zenodo record (a new version of record 10.5281/zenodo.24333833)

| File | What it is |
|---|---|
| `waleffe_re250_cap_v3.pdf` | the paper (23 pages), built from the deposit copy of the source |
| `waleffe_re250_cap_v3.tex` | the deposit copy of the source: identical to `paper/waleffe_re250_cap_v3.tex` in the bundle except for the macros below |
| `rigorous-ecs_v0.6.10_2026-11-27.zip` | the bundle named in the paper. Frozen once deposited: never rebuild, rename or re-zip it |

The hashes are in the project document `DEPOSIT_zenodo_v3_2026-11-26` (a bundle cannot contain its own hash).

## The macros

Zenodo reserved the DOI 10.5281/zenodo.24582046 for version 3 (author, 2026-11-27), so the copy of the paper source inside the bundle already has `\depositdoi`. It leaves `\bundlethreesha` empty; the deposit copy fills it:

    \newcommand{\depositdoi}{<DOI that Zenodo reserves for the new version>}
    \newcommand{\bundlethreesha}{<sha256 of the bundle>}

Then `pdflatex waleffe_re250_cap_v3` three times.

## Steps on Zenodo (the author's)

1. Open the record of version 1 and choose "New version". Zenodo shows the DOI reserved for the new version.
2. Remove the version 1 files from the draft (they stay in version 1) and upload the three files.
3. **Title: the paper has a new title**, "Computer-assisted proofs of nontrivial steady states of Waleffe flow at Re = 250 and Re = 224". Change the record title to match, or keep the old title in the paper (one line in `paper/make_v3.py`).
4. Version field: 3 (say in the description that version 2 was not deposited). Publication date: the day of publishing. Description: the abstract of version 3. Licence: as chosen for version 1.
5. Publish, then check that the new DOI resolves and that the page of version 1 points to the new version.

## State of the claims at deposit

- Theorem 1 (Re = 250): computer-verified in two executions of the same code, AI-audited, not human-reviewed, no independent implementation.
- Theorem 2 (energy stability): computer-verified once, separate code, not human-reviewed.
- Theorem 3 (Re = 224, Re_G ≤ 224): computer-verified in one execution, not human-reviewed.
- Theorem 4 (a real positive eigenvalue at Re = 224): computer-verified in one execution through Proposition 2, whose proof has had no audit and no human reader.
- The paper states the failed forecast of η and the rounding defect F10.

## Revision of 2026-11-27 (before deposit)

At the author's request, and after a read-through for form: the contents list has its own page; the abstract is shorter and says what the results would be good for if they hold; keywords and MSC codes are added; the introduction ends with an outline; the last section but one is now "Conclusions and outlook" with a summary and a paragraph on use; the version history moved to the end; tables no longer appear before their own section. No theorem, proof or number changed.

Bundle v0.6.9 (sha256 25d4028c…6a2a, handed over on 2026-11-26) contains the paper source before this revision. It was not deposited and is superseded by v0.6.10. No code differs between the two.
