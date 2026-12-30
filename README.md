# Hankel determinants of digital and morphic sequences

Five Zenodo preprints by Yutian Fu, based on manuscripts dated 25 December 2026.

The collection studies when shifted Hankel matrices are singular, how their ranks grow, and how digit expansions determine zero sets. It connects number theory, automatic sequences and combinatorics on words.

[Download v0.1.0](https://github.com/TypeThe0ry/hankel-determinants/releases/tag/v0.1.0) · [Exact checks](checks.py) · [Citation metadata](CITATION.cff)

| Research question | Manuscript |
| --- | --- |
| Which shifts and orders give singular matrices for base-b digit sums? | [01 · Digit sums](01_base_b_digit_sums/paper.pdf) · [10.5281/zenodo.25688486](https://doi.org/10.5281/zenodo.25688486) |
| Which digit-counting sequences have explicit determinant zero sets? | [02 · Digit counts](02_digit_counts/paper.pdf) · [10.5281/zenodo.25689251](https://doi.org/10.5281/zenodo.25689251) |
| Are zero sets at roots of unity automatic in any base? | [03 · Weighted binary digits](03_zeros_roots_of_unity/paper.pdf) · [10.5281/zenodo.25688732](https://doi.org/10.5281/zenodo.25688732) |
| How large is the rank for Shallit’s four-letter morphic word? | [04 · Rank bounds](04_rank_bound_shallit9/paper.pdf) · [10.5281/zenodo.25689247](https://doi.org/10.5281/zenodo.25689247) |
| Can period-four perturbations of the paperfolding sequence avoid all zero determinants? | [05 · Seven values](05_seven_values/paper.pdf) · [10.5281/zenodo.25689249](https://doi.org/10.5281/zenodo.25689249) |

**Review status.** AI systems produced most of the mathematics, proofs, code and prose under the author’s direction. Fu reports selecting open problems, formulating conjectures, directing the project, checking proofs at a preliminary level and running verification programs across the project. These drafts have not been peer reviewed. Correctness and priority remain open to scrutiny. See each PDF for the detailed AI disclosure.

The PDFs and TeX files preserve the original drafts. The comparison notes below supplement their literature reviews. In particular, please read the update for paper 05 before citing it.

## 01 · [Hankel determinants of the base-b sum of digits: vanishing, coranks and all shifts](01_base_b_digit_sums/paper.pdf)

The candidate advance is an explicit singularity criterion for every shift in bases b ≥ 3. Earlier work attributed to Z. He reportedly gives recursions. Its full text was unavailable for comparison.

[TeX](01_base_b_digit_sums/source) · [Supplement](01_base_b_digit_sums/supplement.zip)

## 02 · [Hankel determinants of digit-counting sequences: a last-digit reduction and zero sets in every base](02_digit_counts/paper.pdf)

The concrete claims concern zero sets for selected digits and families of bases. A general recursion does not classify every digit. The extent of overlap with He’s recursion remains uncertain. The ternary examples also appear in draft 01.

[TeX](02_digit_counts/source) · [Supplement](02_digit_counts/supplement.zip)

## 03 · [Zeros of the binary-digit Hankel determinants of Sobolewski and Ulas](03_zeros_roots_of_unity/paper.pdf)

[Schubr, edition 3](https://research.luminaryoddities.org/LO-2026-0699) already gives non-automaticity in bases that are powers of two. The proposed extensions include all integer bases, quantitative density bounds and arithmetic restrictions on roots. The finite search has explicit exceptions.

[TeX](03_zeros_roots_of_unity/source) · [Supplement](03_zeros_roots_of_unity/supplement.zip)

## 04 · [Linear rank bounds for the shifted Hankel matrices of Shallit's four-letter morphic word](04_rank_bound_shallit9/paper.pdf)

[ProofRush](https://github.com/yoshi0703/ProofRush/releases/tag/shallit-hankel-v0.1.0) already provides a linear rank bound. This draft claims rank at least 0.6143 n uniformly and 0.97479 n for n ≥ 2⁴⁸. Full nonsingularity for arbitrary orders and shifts remains unproved here.

[TeX](04_rank_bound_shallit9/source) · [Supplement](04_rank_bound_shallit9/supplement.zip)

## 05 · [Zero-avoiding integer sequences with seven values](05_seven_values/paper.pdf)

**Related work update.** [Henry Chan Jung, 25 December 2026](https://www.transoperability.com/research/1300/) also gives a proof for the Shallit–Shallit sequence A using period-four perturbations. No priority is claimed for A or that technique. The separate example B uses {26, 50, 61, 62, 126, 137, 841}. Whether B is equivalent to a known construction remains to be checked.

[TeX](05_seven_values/source) · [Supplement](05_seven_values/supplement.zip)

## Checking small examples

Run `python3 checks.py` with assertions enabled. This additional AI-written script uses fraction-free elimination on integer matrices. It tests small examples of one claim per draft and prints the tested ranges. It cannot establish the infinite statements or validate the full computational certificates. The original computational materials are in each supplement.

For corrections, please open an issue with the paper number, theorem or page, and a reproducible example or reference.

## Relationships between drafts

Paper 01 includes the proofs from earlier unpublished drafts on digit sums. Paper 02 derives the ternary cases again and cites [the archived text of paper 01, Section 2.7](https://doi.org/10.5281/zenodo.25688486) to identify the overlap. Papers 03–05 do not cite other papers in this collection.

## Citation

[Download BibTeX entries for the five preprints](papers.bib). Each entry links to the exact PDF revision.

For each preprint, cite Yutian Fu, the paper title, Zenodo v1 (27 December 2026) and its DOI in the table above. For the original PDFs, use the [versioned collection](https://github.com/TypeThe0ry/hankel-determinants/tree/v0.1.0). Include the paper number and theorem number when reporting a check. The release date refers to the repository snapshot.

## Working files and Lean

The full working record behind these drafts is in [`research/`](research/). It was added on 30 December 2026, when the research stopped.

- [`research/workstation/`](research/workstation/) holds scripts, certificates, logs, notes and superseded drafts for the Sobolewski–Ulas problems, Shallit's Problem 9 and the seven-value sequences. File paths inside refer to the original workstation.
- [`research/papers/`](research/papers/) holds the shared drafts and notes for these problems.
- [`lean/`](lean/) holds the Lean 4 project `ShallitOP9`, with Mathlib, which checks finite-window certificates for Shallit's Problem 9. Build outputs are not included. Run `lake exe cache get && lake build` to rebuild.

The release [`research-archive-20261230`](https://github.com/TypeThe0ry/hankel-determinants/releases/tag/research-archive-20261230) holds files too large for Git: the large Hankel tables, the verification checkpoints and the working directories of the automated proof-search rounds.

Other people's papers, downloaded web pages, agent transcripts and third-party software were left out.
