# BRANCHES.md - strategy assignments for the parallel Shallit-9 chain

Every branch lead attacks the SAME target (a proof that H_n(k) != 0 for ALL n, k; the accumulated route is in MASTER_ROUTE.md / the latest ROUTE.md) but with a different strategy. Finite computation only to falsify. Read MASTER_DIRECTIONS.md too. Each round state at the start the one new idea it tries, and write STATE_OF_PROOF.md.

## Branch A - rigorous finite-type reduction + induction (full-solution steering 12-10 13:15)
Turn the stabilization results (r170 near-2^j, r186 rays q*2^j+c, r213 parent-window map, r252/r265 recognizer automaton, r268 unique phase) into a RIGOROUS reduction of ALL shifts to finitely many window types per order. Then look for an induction on n across those types: what must be true of the types at order n/2 to get order n? State what would count as success at the start of the round. Hard rule: drop pure finite-range lemmas unless they feed this route.

## Branch B - adversarial referee: THIS ROUND ONLY, write PRIOR_ART_COMPARISON.md (see "Prior-art assignments" at the end of this file); the supervisor pauses B automatically afterwards
Independently re-derive and try to BREAK the proved lemmas: PARTIAL_THEOREM, PARTIAL_THEOREM_v2, the r64-r88 results, r170, r129, r140 (find them in MASTER_ROUTE.md and the round REPORT/PROOFS files, also on the NAS under /mnt/nas/AdminHome/Shallit9). Use fresh computation and written proofs. Classify each lemma as verified / unverified / false, and write REFEREED_LEMMAS.md (one table: lemma, source round, status, evidence, control used). Keep a running file: update the previous round's REFEREED_LEMMAS.md rather than restarting.

## Branch C - original ideas, any field (full-solution steering 12-10 13:15)
Original ideas attacking the core head-on, from any field: operator-theoretic, functional-equation, Hankel matrix as a Gram / moment problem of a measure or spectral object on the substitution subshift, transfer operators, anything NOT in the dead list (MASTER_ROUTE.md). Each round must state why the idea differs from the dead routes and what would count as success. Hard rule: no re-diagnosis of the known missing step; no pure finite-range lemmas unless they feed the idea.

## Branch D - modulus / valuation invariant valid for all n (full-solution steering 12-10 13:15)
Find a modulus or valuation invariant that holds for all n. Look at weight changes (the affine identity H_n(ax+b) = a^(n-1)(a H_n + b H_{n-1}(Delta^2 x))), related sequences, exact p-adic / 2-adic formulas, "exact valuation = explicit function of the seam word" for the Schur residual or for H_n itself in a related normalized form, and then lifting. State at the start what would count as success. Hard rule: no pure finite-range lemmas unless they feed this route.

## Branch E - algebraic identity / closed form (full-solution steering 12-10 13:15)
A closed form or Mahler functional equation for H_n or for the ratios H_{n+1}H_{n-1}/H_n^2 along dyadic scales; continued-fraction or Pade structure over Q(x) of the four-state Mahler system; Dodgson / Desnanot-Jacobi towers; quasi-periodic recurrences in n. State at the start what would count as success. Hard rule: no pure finite-range lemmas unless they feed this route.

## Branch F - counterexample search with real capacity (full-solution steering 12-10 13:15)
Structured searches beyond 2,097,152 using the GPU-verified ranges, aimed where a zero is most plausible: large n at high-bit-stable shift classes, near-cancellation records from r220 / r225 / r267, orders of the form 2^j*q. Also construct synthetic words IN THE LANGUAGE with a prescribed singular window, to see what blocks them. Use idle CPU. State at the start what would count as success. Hard rule: no pure finite-range lemmas unless they feed this route.

## Prior-art assignments (added 12-10 by the Claude master; read prior_art.md first, then fetch the primary sources)

- Branch B (referee): fetch and read the ProofRush paper.pdf / VERIFY.md / RESEARCH.md and the anonymath paper. Compare each claim with our results and dead-route list. Record which lemmas are reusable (e.g. their 13R existence vs our r80 left inverse; their rank > 13n/43 vs our floor(20n/111)+1; their first-discrepancy Lemma 4.1 vs our kernel / first-zero setup) and which routes they confirm dead. Write PRIOR_ART_COMPARISON.md.
- Branch E (lifting program): (1) search systematically over ALL moduli m <= 10^4 (prime powers and composites) and ALL four-letter integer weightings equivalent under the affine identity H_n(ax+b) = a^(n-1)(a H_n + b H_{n-1}(Delta^2 x)) for a fixed-modulus nonvanishing pattern on our word with weights 1,2,3,4, and report any (m, residue class of n, shift) pattern with H_n(k) never 0 mod m. (Known: mod 9 / 49 fail, small primes have zero windows.) (2) Test whether Lemma 4.1 (first discrepancy) of the anonymath paper reduces the first-zero problem to a next-discrepancy order bound.
- Branch A (finite cover): use the ProofRush / anonymath finite-cover and uniform-recurrence ideas (Lemma 6.1, Prop 4.3) together with our recognizability / automaton results (r252, r265, r268) to make "the finite cover reduces all shifts to finitely many types per order" rigorous, and see what remains.
- All three: label results as Codex claims, with exact controls.


## JOINT LINE A+C+E (re-steer 12-10 20:45, TT-approved)

Branches A, C and E work on ONE joint line: the closed-object / boundary-corrected class X and the review of r321. See MASTER_DIRECTIONS.md, "Master 12-10 20:45 SGT: re-steer approved by TT". D and F continue with a lower share. Their own section assignments above apply only as sub-tasks of this line.

## Branch F RETIRED (12-10 20:50, TT: all resources on proof, no counterexample search)

No new F rounds. Capacity goes to the joint line A+C+E, the r321 review and branch D.

## Route choice (12-15, TT)
Codex decides its own route from its latest ROUTE.md / STATE_OF_PROOF.md and the accumulated conclusions; there are no per-branch route assignments. Each round states which missing statement it attacks and what it replaced, and avoids the dead-route list. Only branches A and C are active.
