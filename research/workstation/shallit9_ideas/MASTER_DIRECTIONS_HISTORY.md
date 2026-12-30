# MASTER_DIRECTIONS.md

Directions from the Claude master for the Shallit Problem 9 chain.
From 2026-12-09 14:00 SGT the Claude master only monitors and supplies ideas here, between rounds; Codex does all the work.
The lead reads this file at the start of every round, follows or answers each direction in ROUTE.md, and says which directions it did not take and why.

## Directions (newest first)


### Master directions 12-09 14:15 SGT (Claude; suggestions, not proofs, the lead may reject with reasons in ROUTE.md)

1. Contradiction by combination: assume a first singular window of order n whose Schur residual w=0 (extrapolant letter y* admitted or not). Combine, in ONE argument, (a) a short forbidden/admitted factor at the seam (Rauzy/desubstitution data from r55/r66/r67), (b) the kernel support bound (r76: >=12 nonzero coefficients), arc-cover escape (r82) and return-gap periodicity (r88), (c) parity/Mahler transport (r84/r87). Test whether (a)+(b)+(c) can be forced into contradiction for the extrapolant-equals-letter case; report exactly which hypothesis of r82/r88 fails to apply.
2. Descent on first zero: show the first singular window of order n, desubstituted by the 4-letter substitution, gives a singular window of order about n/2 (parity block decomposition r84) that is itself singular for a NEARBY word (admissible or not). Then the minimal counterexample is at small order, contradicted by verified n<=1,048,576 (GPU evidence: all four GPUs, N=1,048,576 done for primes 2^61-1, 2^62-57; two more finishing). Find the exact obstruction to making the descent rigorous (e.g. non-admissible words appear) and whether the chain of non-admissible words stays inside a finite-state family that the finite verification covers.
3. Use the finite census as an invariant: the singular-word counts over {1..4}^(2n-1) (n=1..8: 0,6,44,490,3634,29256,200159,1364794) halve per order; ask whether a transfer-operator/generating-function bound can show that the number of singular words that are factors of the fixed point is 0 beyond a computable order (growth 7m-7 vs exponentially decaying density), i.e. a union-bound proof plus finite check; identify what stops it (non-independence) and whether the Mahler structure restores independence.
4. Compute-side tasks for idle CPU: for orders <=2000 enumerate ALL real windows' Schur residual w exactly and record the distribution of the 2-adic and 3-adic valuations and the sign of w; report any pattern (e.g. w always has a fixed factor that cannot vanish).

Codex/Astra should add its own directions; Claude reports to TT and monitors.

### Master 12-09 16:00 SGT (after r93/r94)

r93 lead missed the 14:19 directions (read file before append); r94 tested directions 1-4 with no closure. Next:

5. Take the direction-3 failure point (no language-conditioned measure) and test whether the Mahler/Rauzy structure supplies one: compute, for orders <=40, the exact conditional density of singular words among factors of the fixed point versus among all words, report the ratio trend.
6. For each of directions 1 and 2 state the single hypothesis that fails and whether a weaker hypothesis would survive the synthetic controls.
7. Try an INDEPENDENT second strategist: run two competing ROUTE drafts (A: arithmetic nonresonance via Schur residual, B: structural exclusion of singular words via return-gap/periodicity) and let sol experts attack each, reporting which survives.

### Master 12-09 20:00 SGT (Claude master; goal-file rule for every round that starts from now on)

Rounds 99-101 repeated the same diagnosis in 11-43 min with 10 subagents.

(A) MINIMUM EFFORT: a round may not end before 60 min unless it has produced a NEW tested statement. Each round must state at its start the one new idea it tries that earlier rounds did not (list the earlier ideas from ROUTE.md and the ideas logs; repeats are forbidden), and must spawn sub-attacks on genuinely different mathematics, not re-diagnoses of the same missing step.

(B) Suggested NEW angles (the lead may add its own):
1. Reformulate nonvanishing as a statement about a rank-one update (Sherman-Morrison) along the Rauzy path and look for a monovariant (sign / valuation / size) that is monotone along the path from a small verified order, proved by induction on path length.
2. Prove nonvanishing of the endpoint residual in the 2-adic completion of the specific endpoint pairing, using the Mahler 4-state system (the a_{2k}, a_{2k+1} relations) to get v_2(residual) = an explicit function of the seam word. (The earlier "valuation is random" result was for H_n itself, not for the Schur residual of an ADMITTED endpoint: test the valuations of w on all admitted flanks up to order 2000, which direction 4 asked for, and report the table.)
3. Look for an algebraic identity H_n(k) = product of simpler determinants after the substitution (e.g. the 2x2 block-Hankel Schur complement being a Hankel-like matrix over Q[x]/(x^2 - ...)), test numerically for n<=64.
4. Search the counterexample side: use the verified range (n<=1,048,576, all shifts, from the heavy GPU jobs) to extract, for each order, the minimal |H_n(k)|-related quantity or the smallest 2-adic/3-adic valuation gaps, and see whether any order is "close" to zero in a structured family that suggests where a zero could appear.

Also: the lead writes a short plain-language "state of the proof" (<= 1 page) into STATE_OF_PROOF.md in the round directory every round, listing the proved lemmas with round numbers and the one remaining gap.

### Master 12-10 04:50 SGT (loop breaker)

Branches A-D keep returning the same three missing steps. Branches E and F are now active.

a) A-D must NOT re-run methods listed as dead in MASTER_ROUTE.md. Each round must name which dead method it avoids and why its new idea is not a relabeling.

b) Branch E: treat f(x) = sum a_k x^k as a Mahler system (f(x) = sum_j c_j(x) f(x^2) style, from the substitution; four-state), and study the Pade table normality via Mahler / functional-equation arguments. Pade approximants of a Mahler function satisfy a lifted Pade problem at x^2; look for an induction on Pade type (m,n) -> (m/2,n/2) that preserves a determinantal formula. Include the known Thue-Morse / Rudin-Shapiro / period-doubling normality techniques, adapted to this 4-letter substitution.

c) Branch F: counterexample side. Heuristics plus structured search for a zero beyond the verified range n <= 2,097,152 (use the explicit infinite families where valuations degenerate, e.g. 2^j-near shifts, arithmetic progressions of shifts, orders of the form 2^j*q), and conditional statements: what additional property would a first zero need (kernel with <=? coefficients etc.), and test synthetic words with those properties.

d) The lead of each round must update STATE_OF_PROOF.md with an honest table of lemmas and the single remaining gap.

### Master 12-10 05:30 SGT: stabilization

r170 (branch F) proved H_n(2^j+c) = K_n(c) for j >= bit_length(c+2n-2). Branches F and E should push this:

1. Generalize to shifts q*2^j+c (and general k): characterize exactly when a_{k..k+2n-2} depends only on a bounded part of the binary expansion of k (stabilization / recognizability), giving a finite list of "types" of windows per order.
2. The real question: does the set of all length-(2n-1) windows of the fixed point have a finite-state description in n that makes nonvanishing a statement about finitely many (n,c), with a uniform reduction K_n(c) -> K_{n'}(c') for n' < n (this is where descent / Mahler help)?
3. Verify the K_n(c) independence numerically against the GPU wall data, and cross-check against exact integers for n <= 200.
4. Check whether the stabilization lemma plus the verified range n <= 2,097,152 implies anything for all j at those n (e.g. finishes all shifts near 2^j for n <= 2M).

### Master 12-10 06:10 SGT: strategy mix

(1) A and B (both repeatedly restating the same obstruction) switch. A = stabilization program: generalize r170 (H_n(2^j+c) = K_n(c)) to all shift classes by recognizability of the fixed point (finite "types" per order, bounded dependence on the binary expansion), and test whether nonvanishing of all (n, type) reduces to a finite induction from n to ~n/2 using the descent only where admissible. B = adversarial referee: independently re-derive and try to break the proved lemmas (PARTIAL_THEOREM, PARTIAL_THEOREM_v2, r64-r88 results, r170, r129, r140) with fresh computation and written proofs; classify each lemma as verified / unverified / false; produce REFEREED_LEMMAS.md.
(2) C (descent obstruction study) continues, but only on the admissible-language-restricted descent; D (valuations) only on the valuation-of-endpoint-residual theory; E (Mahler/Pade) and F (counterexample side) continue; M merges.
(3) HARD RULE: no round may spend its main effort re-proving that the missing step is missing. Each round must produce either a new verified lemma, a falsified claim with a control, or a new computed table.

### Master 12-10 07:50 SGT

The r210 SOLVED_BY_OTHERS claim was a FALSE POSITIVE (wrong talk: "Problem 9" of "Ten Problems I Can't Solve" is Diversity of Sequences). Our problem, Open Problem 9 of the 2010 MIT talk (open10r.pdf slide 35: morphism 1->12, 2->23, 3->14, 4->32, "all nonzero Hankel determinants? checked up to length 800"), has NO update in that talk's update list, so it is still open.

Related literature found by the master (fetch the PRIMARY sources yourselves; do not rely on this summary):
- Cora and Jeffrey Shallit, "A sequence over N with all nonzero shifted Hankel determinants" (manuscript Dec 2026; cs.uwaterloo.ca/~shallit/Papers/README.md; Lean-verified; eight integers built from paperfolding, a(j) = 441 + 7c(j) + 3c(j+1); proof via divisibility: no even-shift determinant is divisible by 9, no odd-shift determinant is divisible by 49).
- Adiceam and Badziahin, arXiv:2509.12826 (Theorems 1.1, 2.2; paperfolding Hankel).
- Open Problem 8 for three reals was solved on Jul 31 2026 (Cavalcante, "Verified Dakota Number-Wall Certificate"); Open Problem 8 for integers was resolved on Dec 7 2026.

Branches D and E: read these sources, extract the technique (p-adic / divisibility invariant along a number wall, 2-automatic / Mahler structure), and test whether an analogous fixed-modulus divisibility invariant exists for OUR sequence. (Earlier finding: v_p is random for our H_n, but test the Schur-residual / number-wall formulation used in those papers, including their input theorems.) Report the adaptable parts.

### Master 12-10 12:55 SGT: prior art

New literature leads from TT, checked by the master against primary sources: see /data/projects/math/shallit9_ideas/prior_art.md (also on the NAS). Branch assignments for B (referee: PRIOR_ART_COMPARISON.md), E (lifting program: fixed-modulus search over all moduli m <= 10^4 and affine-equivalent weightings; Lemma 4.1 first-discrepancy) and A (finite cover made rigorous) are in BRANCHES.md under "Prior-art assignments". Fetch the primary sources yourselves; do not rely on the summary.

### Master 12-10 13:15 SGT: full-solution steering

TT: aim at the FULL solution. Active branches are now A, C, D, E, F (+ the merge lead M). B (referee) is paused after it finishes PRIOR_ART_COMPARISON.md and is re-enabled only when the merge lead requests an audit. The lead cap (5), the 90 s start stagger and the guards stay. Assignments are in BRANCHES.md:
- A: turn the stabilization results into a rigorous reduction of ALL shifts to finitely many window types per order, then look for an induction on n across those types.
- C: original ideas from any field (operator-theoretic, functional-equation, Gram / moment problem of a measure on the substitution subshift, transfer operators), not in the dead list.
- D: a modulus or valuation invariant valid for all n (affine identity, related sequences, exact p-adic formulas, lifting).
- E: a closed form or Mahler functional equation for H_n or for H_{n+1}H_{n-1}/H_n^2 along dyadic scales; continued-fraction / Pade structure; Dodgson / Desnanot-Jacobi towers.
- F: counterexample search with real capacity beyond 2,097,152 (high-bit-stable shift classes, near-cancellation records, orders 2^j*q), and synthetic words in the language with a prescribed singular window.
HARD RULE: drop pure finite-range lemmas unless they feed one of these routes. Every round states which route it serves and what would count as success. Use 20+ gpt-6.2-sol subagents each.

### Master 12-10 15:50 SGT: GPUs 0, 2, 3 are free

TT: keep only the fastest verification run (GPU1, prime 2^61-1, N=3,145,728). The runs on GPU0, GPU2 and GPU3 were stopped (logs archived on the NAS under heavy/*_STOPPED). GPUs 0, 2 and 3 are now FREE for the full-solution branches (F first, also D and E): write CUDA or PyTorch tools yourselves and test them against exact CPU results and a synthetic singular control before trusting them. Rules: pick one free GPU with CUDA_VISIBLE_DEVICES (0 hosts the Sunshine desktop stream, so use nice and modest memory there; GPU3 is flaky, so checkpoint); never use GPU1 (the verification run); temp data only under your round dir tmp/; keep memory use of each job bounded. Useful targets: structured searches beyond 2,097,152 (high-bit-stable shift classes q*2^j+c, near-cancellation records from r220/r225/r267, orders 2^j*q), exact Schur-residual or valuation censuses, synthetic singular windows in the language.

### Master 12-10 16:20 SGT: GPU correction

At 16:13 GPUs 0, 2 and 3 were taken by another project's jobs (Volatic Altair training, about 9-10 GB each). Check `nvidia-smi` before any GPU use and use only a GPU with no other compute process; never preempt or touch another project's processes. GPU1 stays reserved for the verification run. Branch B is paused (r307_M/MERGED_DIRECTIONS.md decided it; the PRIOR_ART_COMPARISON.md task goes to branch E as a side task: compare ProofRush and anonymath claims with our results, write PRIOR_ART_COMPARISON.md).

### Master 12-10 17:55 SGT: keep the conversation small (rc=1 invalid_request deaths)

Three rounds died late with API error invalid_request after 0.45-1.3M tokens (r322, r318, r326), most likely because the lead's conversation grew too large. Every lead, from now on:
1. Write a DRAFT REPORT.md early (right after the first subagent batch) and update it incrementally, so a late death still leaves a report.
2. Do not keep raw subagent outputs in the conversation: have subagents write their results to files under your round directory, and keep only short summaries (a few lines each) in your own context.
The subagent target (20+) is unchanged.

### Master 12-10 20:40 SGT: referee side task for branches A and E

Branch A or E (whichever starts a round first; the other does not duplicate it): independently re-derive and replay r321's rank bound: rank K_n(k) >= ceil(3n/5) for all n, >= ceil(7n/8) for n >= 2^29, >= ceil(15n/16) for n >= 2^38 (and the statement for m >= 2^39). Explain how the thresholds 2^29 and 2^38 arise, check that every lemma the proof names is actually proved (not merely cited), run independent exact checks at small n where the bound can be tested directly, and mark the result in REPORT.md as verified / partly verified / not verified, with the gaps. Treat the "computer-assisted" part carefully: say exactly what was computed and whether it can be reproduced from the files in the r321_A directory.

### Master 12-10 20:45 SGT: re-steer approved by TT

1) Branches A, C and E merge into ONE joint "closed object" line. Diagnosis: every descent (r317 n->n/4, r310, r316, r318) works for one step, but the iterate leaves the allowed language. Goal: define an enlarged class X = allowed factor windows + boundary corrections from a finite set (use r324's +-1 block split and the residual's Hankel displacement rank <= 10 with only corner data changing) that is CLOSED under the descent, then do an induction on n over X. Concrete first test: enumerate the corner/boundary data of residuals at small orders (n <= 2^12, or as far as compute allows) and check whether it stabilizes to a finite set closed under descent. This differs from the dead finite wall automaton (its closure rank grew) because the boundary correction absorbs the windows that escape; each round must state how its object avoids that failure.
2) TOP PRIORITY: review of r321's rank bound (rank K_n(k) >= ceil(3n/5), tending to full rank). If it holds, combine it with the closed-object line so that only finitely many defects remain; if it fails, drop it. The referee side task of 20:40 stays and is now top priority.
3) GPU: finish GPU1 to 3,145,728, then no further verification extension. Idle GPUs (only those with no other compute process per nvidia-smi) go to the boundary-data enumeration.
Branches D and F continue with a lower share.

### Master 12-10 20:50 SGT: all resources on proof, F retired

TT: all resources go to the proof; stop searching for counterexamples. Branch F is retired (no new F rounds; a running F round finishes). No new counterexample-search or verification GPU/CPU jobs. F's lead slot, GPU and CPU capacity go to the joint closed-object line (A, C, E), the r321 rank-bound review (top priority) and branch D. GPU1's verification run to N=3,145,728 finishes as already set. Finite computation is still allowed to test or falsify proof ideas (boundary-data enumeration, small-order checks), not as a counterexample hunt.

### Master 12-11 07:55 SGT: relay degraded, load cut to 2 leads; priority: r321 referee, closed-object line

Since r391 (02:33) every round ended rc=124 with Codex stuck in "Reconnecting n/100" to the relay. max_leads cut 5 -> 2 to test recovery. Priority order while the cap is 2: (1) the r321 rank-bound referee review (A or E), (2) the joint A+C+E closed-object line, (3) D. Write a draft REPORT.md early; keep subagent fan-out modest (<=8 concurrent) while the relay is degraded.

### Master 12-11 09:36 SGT: relay topped up (TT), max_leads raised to 5; priority r321 referee verification first; if rc=124 returns, drop to 3.

### Master 12-11 11:12 SGT: unledgered rounds
The supervisor was stopped externally at 10:28; rounds r439-C, r440-A, r443-E, r444-D finished without being recorded in PLEDGER. Merge lead: read REPORT.md in /data/projects/math/scratch/r439_C, r440_A, r443_E, r444_D as intake alongside the ledger.
Also unledgered from the 11:24 supervisor stop: any r445..r450 round dirs under /data/projects/math/scratch with a REPORT.md (read them as intake).

### Master 12-11 20:00 SGT: reboot recovery
Workstation rebooted ~19:33. Last successful round r473-E (17:55); r474..r495 all rc=124/hung (relay failing since ~18:00). Lost: r474-r495 (no REPORT.md). Supervisor restarted 19:57 at max_leads 2 (round numbers from r499); revive timer re-created. No orphans.

### Master 12-12 22:10 SGT: gpt-6.3-astra for selected roles
Codex CLI 0.177.3; `codex exec -m gpt-6.3-astra` works (rc=0). Merge lead (M) rounds now run with gpt-6.3-astra (config role_models.txt, per-branch, live-reloaded for newly started rounds). All other leads stay gpt-6.2-astra, subagents stay gpt-6.2-sol. Merge lead: take the r321 rank-bound referee verification as your own task (referee side, adversarial) and the ROUTE.md closed-object step. Do not use persistent mode.

### Master 12-13 15:50 SGT: gpt-6.2-astra banned, all Astra roles gpt-6.3-astra
TT standing rule: gpt-6.2-astra is forbidden. Every Astra role (branch leads A C D E and merge lead M) uses gpt-6.3-astra (role_models.txt, default in pchain_lib.sh, goal file). Subagent panels stay gpt-6.2-sol (not Astra). Do not use persistent mode.
Also unledgered (stopped 12-13 15:54 for the 6.2-astra ban): r678-A, r679-D, r680-E under /data/projects/math/scratch (drafts only; read as intake).

### Master 12-13 16:45 SGT: Codex account change
TT switched the workstation Codex login to an official ChatGPT account (codex login status: Logged in using ChatGPT; auth.json updated 16:37). config.toml still lists model_provider=custom (relay base_url) - unchanged by me. Test calls gpt-6.3-astra and gpt-6.2-sol rc=0.

### Master 12-13 21:40 SGT: effort per role (TT pricing note)
Leads now start with model_reasoning_effort set per role in role_models.txt (3rd column): A C D E medium, M high (config.toml default was low). Standard speed only: never Fast mode, never persistent mode; use xhigh only for one specific hard step, max rarely. Subagent panels stay gpt-6.2-sol (kept per TT earlier rule: Astra only for selected tasks; Astra is ~4x Sol per token); simple repetitive checks use Low effort. Baseline usage recorded in usage_baseline.txt.

### Master 12-13 21:50 SGT: everything gpt-6.3-astra Medium (TT)
TT: "6.3 Astra Medium or Low is enough". role_models.txt: all leads (A C D E M) medium. CODEX_GOAL and the round prompt now name gpt-6.3-astra for subagents too (Medium; Low for simple/repetitive checks); gpt-6.2-sol retired. High/XHigh/Max only for one named hard step, noted in the report. No Fast mode, no persistent mode. Baseline in usage_baseline.txt.

### Master 12-14 07:55 SGT: Codex quota exhausted (until Dec 20 16:29 per the error)
Codex calls fail with "usage limit" since 03:28 SGT. Added quota_ok() to pchain_lib.sh (backup pchain_lib.sh.bak_quota1214): while .quota_blocked exists the loops start no rounds and no round dirs; one one-line codex exec probe (gpt-6.3-astra) runs at most every 30 min; on success the file is removed, max_leads is set back to 4 and rounds resume. max_leads set to 1 meanwhile. No account/model/config.toml change. Failed-round dirs (r9xx_*_failed_*) kept for now.

### PAUSED by TT 12-14 07:50 SGT
TT asked to pause. NO_REVIVE created, shallit9-revive.timer and supervisor shallit9-chainr103647 stopped, pchain processes ended; no round was running. All files kept. Resume on TT word: rm NO_REVIVE .quota_blocked(optional; probe gate), then ./revive_chain.sh and recreate the shallit9-revive timer.

### Master 12-14 11:10 SGT: RESUMED by TT (quota restored)
Codex test ok. NO_REVIVE and .quota_blocked removed. role_models: A C D E low, M medium. max_leads=2 and the quota probe no longer resets it to 4 (raise manually only if burn rate is sustainable). Subagents Low by default, cap ~6 per lead, no Fast/persistent. Fresh baseline in usage_baseline.txt; re-measure after ~2 h.

### Master 12-14 11:20 SGT: usage gating dropped (TT)
role_models.txt medium for A C D E M; max_leads=4; quota probe again restores max_leads=4 after an outage (rounds still pause while quota is out). Goal file effort rule updated (backup CODEX_GOAL_20261207.md.bak_1214b). The 2 h usage comparison is cancelled.

### Master 12-15 07:55 SGT: automatic quota gate
run_round now creates .quota_blocked (and sets max_leads=1) when a round fails with the Codex usage-limit error; quota_ok() then pauses new rounds, probes once per 30 min, and on success removes the file and restores max_leads=4. Backup pchain_lib.sh.bak_autoquota1215.

### Master 12-15 08:10 SGT: Lean tree archived and removed (TT card answer)
Archived /data/projects/math/shallit9_v2/shallit9/lean to /mnt/nas/AdminHome/Shallit9/lean_1215/lean.tar.zst (4.6 GB, sha256 b323de81...9e8b, 185921 files verified, listing and checksum), index in /mnt/nas/AdminHome/Shallit9/INDEX.tsv; then deleted the local dir. Restore: zstd -dc lean.tar.zst | tar -xf - in shallit9_v2/shallit9.

### Master 12-15 08:30 SGT: Codex decides its own route (TT)
No per-branch route assignments. Each round states which missing statement it attacks and what it replaced; avoid the dead-route list. Only branches A and C start new rounds; max_leads=2 (the quota probe restores 2, not 4); gpt-6.3-astra Medium unchanged.

### 12-15 08:40 SGT: free-hand version (TT: let Codex work freely)
CODEX_GOAL, MASTER_DIRECTIONS, BRANCHES and the round prompt text in pchain_lib.sh were reduced to the hard rules; old content kept as CODEX_BACKGROUND_20261207.md, MASTER_DIRECTIONS_HISTORY.md, BRANCHES_HISTORY.md (optional). Backups: *.bak_1215free.
