# Paper 4 – Linear rank bounds for Shallit's four-letter morphic word (10 pp)

**Proves:** for every shift k, the shifted Hankel matrix K_n(k) of Shallit's 4-letter morphic word is nonsingular for n ≤ 131072, has rank ≥ 0.6143 n for all n and ≥ 0.9748 n for n ≥ 2^48; consequences for gaps between nonsingular orders and runs of singular shifts. Shallit's Problem 9 itself stays open (stated in the paper).

**First choice:** Experimental Mathematics (Taylor & Francis), submission via ScholarOne: https://www.tandfonline.com/journals/uexm20 → "Submit an article".
**Backup:** Theoretical Computer Science (Elsevier), Editorial Manager.
**Not suitable now:** Journal of Integer Sequences (not accepting new submissions until 2027), Integers (does not consider work where AI produced the mathematics or code).
(Policies read by the working session on 25 Dec 2026 from search excerpts; reread on the journal pages before submitting.)

## Files
| Use | File |
|---|---|
| Main manuscript (PDF) | `paper.pdf` |
| LaTeX source (if the portal asks) | `source/main.tex` (single file, amsart, no external figures) |
| Supplementary material | `supplement.zip` (13 files: programs, expected outputs, README) |
| Cover letter | `COVER_LETTER.md` → paste into the cover-letter box (after inserting the Zenodo DOI) |
| Zenodo | `zenodo/ZENODO_FIELDS.md`, `zenodo/zenodo_metadata.json` |

## Blocking items for TT
1. Write the AI statement (see `AI_STATEMENT.md`) and rebuild `paper.pdf`.
2. Confirm author line and affiliation: "Yutian Fu, UWCSEA Dover, Singapore". Paper has no e-mail line.
3. The supplement README states honestly that one row of the slower certificate method was not re-run to completion from the clean folder (the other method re-ran it twice). Accept or re-run before submission.

4. Journal AI policy: the Sobolewski–Ulas session read on Taylor & Francis's site that T&F does not accept "text or code generation without rigorous revision" by the author; Elsevier requires the author to review and edit AI output. Before a journal submission TT must check the proofs personally and revise the text (see README item 6). Zenodo/arXiv are fine with disclosure.
