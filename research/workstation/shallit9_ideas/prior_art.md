# prior_art.md - literature and prior results for Shallit's Open Problem 9 (our 4-letter word)

Compiled by the Claude master from primary sources fetched on 2026-12-10. Every item is a pointer: **fetch the primary source yourself before relying on it.** All "claims" are the cited authors' claims, not checked by us unless a line says so.

Target: the fixed point of 1->12, 2->23, 3->14, 4->32 (weights 1,2,3,4), prefix 1223231423141232...; are all shifted Hankel determinants H_n(k) nonzero for every n >= 1, k >= 0?

## Status of the problem

- Prize Problem Ledger PPL 036, https://prizeproblems.org/problems/036/ : open, GBP 50, cites slide bc4.pdf#page=35; last checked 2026-07-26; lists no partial results.
- Shallit's talks page https://cs.uwaterloo.ca/~shallit/talks.html : Open Problem 9 of the 2010 MIT talk (open10r.pdf, slide 35: morphism 1->12, 2->23, 3->14, 4->32, "all nonzero Hankel determinants? checked up to length 800") and of the 2014 BCTCS talk (bc4.pdf) has NO update. The updates listed there only mention Open Problems 1, 4, 5, 6, 8, 14, 15, 16.
- Open Problem 8 (three reals, shifted Hankel) was solved 2026-07-31 by Cavalcante, "A Verified Dakota Number-Wall Certificate", Zenodo record 21728308 (computer-assisted, Zenodo, no formal publication seen). The talks page also says: "On December 7 2026 the problem for integers was resolved" for Open Problem 8.
- NOT FOUND, so do not assert it: the claim that Shallit's homepage says the 3- or 4-letter integer versions are still open. It does not appear on talks.html or in the README.
- FALSE POSITIVE (r210): the note "Problem 9 was solved by independent LLM queries" (Thummler 2026-09-04; Shastri and Korzan 2026-09-07) is in the unrelated July 2000 talk "Ten Problems I Can't Solve", whose Problem 9 is "Diversity of Sequences". Not our problem.

## Related manuscripts and code

1. Cora Shallit and Jeffrey Shallit, "A sequence over N with all nonzero shifted Hankel determinants" (manuscript, 2026-12-06; README at https://cs.uwaterloo.ca/~shallit/Papers/README.md; Lean-verified, theorem `shallit43`).
   - Eight integers {431, 434, 437, 438, 444, 445, 448, 451}, built from the paperfolding sequence: a(j) = 441 + 7 c(j) + 3 c(j+1).
   - Proof by divisibility: no even-shift determinant is divisible by 9, no odd-shift determinant is divisible by 49.
   - Builds on Adiceam and Badziahin, arXiv:2509.12826 (Theorems 1.1, 2.2; paperfolding Hankel).
   - The README has no open-problems detail for our word. This answers the existence question (Oberwolfach 2010), not our 4-letter sequence.
   - Our test (rounds r217, r227): the direct mod-9 / mod-49 analogues fail for our sequence (exact counterexamples).
2. ProofRush, https://github.com/yoshi0703/ProofRush (studies/shallit-hankel: paper.pdf, VERIFY.md, RESEARCH.md). Claims:
   - above every R and every shift there is a nonsingular Hankel matrix of order <= 13R (Lean + independent Rust kernel);
   - the rational rank of the n x n matrix is > 13n/43;
   - all shifts are nonsingular through order 4096;
   - the all-orders question is still open; awaiting peer review.
   - Compare: our r80 integer left inverse on the first floor(20n/111)+1 columns; floor(20n/111) vs 13n/43.
3. anonymath.ai, "Common divisors of shifted Hankel determinants of Shallit's four-letter word", https://anonymath.ai/papers/83RS7HK92K6H/artifact . Claims:
   - for letter weights w_i, D_n is divisible by d*s^(n-1), and the bound is exact at every shift and scale;
   - affine identity H_n(ax+b; k) = a^(n-1) (a H_n(x;k) + b H_{n-1}(Delta^2 x; k));
   - Lemma 4.1 (first discrepancy): a linear rule of memory r failing first at index e gives the next nonsingular order e-r+1;
   - Lemma 3.1 (lattice criterion); Prop 4.3 (uniform recurrence bound); Lemma 6.1 (finite cover); Desnanot-Jacobi mod p;
   - verified only n <= 32768 mod 2^61-1 for weights 1,2,3,4; gcd over m <= n <= 16m is 1.

## Our own verified range (computational, not a proof)

All H_n(k) != 0 for n <= 2,097,152 and k <= 96n-145, on four primes (2^61-1, 2^62-57, 2^62-87, 2^62-117) by GPU. A larger run (N=3,145,728) is in progress. This is ahead of both ProofRush (4096) and anonymath (32768).
