# Paper 1 (A) – Hankel determinants of the base-b sum of digits: vanishing, coranks and all shifts (36 pp)

**Proves:** for every base b ≥ 3, exactly which orders n give det[s_b(i+j)] ≠ 0, the corank formula, the case of arbitrary digit weights, the valuation sequence and ternary digit counts; and, for every shift k, exactly which [s_b(i+j+k)] are singular (Sobolewski–Ulas Problem 6.8 for digit sums).
Merges the earlier base-b vanishing paper and the all-shifts paper. Not included: the 87-page "third note" (block-circulant identity, cited as a manuscript); TT decides separately whether to deposit it as is.

**First choice:** Linear Algebra and its Applications (Elsevier, Editorial Manager).
**Backup:** Journal of Number Theory (Elsevier, Editorial Manager). (The SU session suggested *Integers*, but Integers requires that all wording be the author's own and not AI-generated, so it does not fit the paper as written.)
**Preprint:** Zenodo (ready); arXiv math.NT, cross-list math.CO (new authors may need an endorser).

## Files
| Use | File |
|---|---|
| Manuscript | `paper.pdf` |
| LaTeX source | `source/main.tex` + `source/parts.tex` (main inputs parts; amsart; compiles with two pdflatex runs) |
| Supplementary material | `supplement.zip` (programs, logs, Walnut 8.0-alpha command files; README inside) |
| Cover letter | `COVER_LETTER.md` |
| AI statement | `AI_STATEMENT.md` (same text as the paper's "Use of AI tools") |
| Zenodo | `zenodo/ZENODO_FIELDS.md`, `zenodo/zenodo_metadata.json` |

## Blocking items for TT
1. Date line reads "25 December 2026 (draft)": remove "(draft)" when TT accepts the text, rebuild, replace `paper.pdf`.
2. Confirm the AI statement, author line, ORCID, licence CC BY 4.0.
3. For journal submission only: Elsevier requires that AI output be reviewed and edited by the author and not replace the author's own judgement. TT must check the proofs personally and revise the text before submitting to a journal. Zenodo/arXiv do not need this.
4. Supplement has a folder `referee_checks/` (scripts written by the AI read-throughs that the paper's AI statement describes). These are check programs, not review reports; keep (consistent with the paper) or rename after deciding.
