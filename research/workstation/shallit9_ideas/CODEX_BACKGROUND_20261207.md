# CODEX GOAL — Shallit Problem 9 (long-term autonomous goal, from 2026-12-07)

> Provenance note: the user (TT) handed the ENTIRE task to Codex as a long-term goal until Wednesday afternoon
> (Singapore time, 2026-12-09), after which the user resumes as master. The coordinator supplied the content of this goal
> as a list; the cloud copy /mnt/project-files/shallit9_v3/handoff/CODEX_GOAL_20261207.md is NOT readable on this machine,
> so the text below is composed from that list, in the coordinator's words as closely as possible. Anything the coordinator
> list did not contain is marked "(added by the workstation)".

## 1. Goal

FULLY PROVE Shallit's Open Problem 9, or FIND A COUNTEREXAMPLE.

Sequence: a = fixed point of 1->12, 2->23, 3->14, 4->32 starting at 1 (a_0 = 1), integer weights (1,2,3,4):
a = 1,2,2,3,2,3,1,4,... ; H_n(k) = det( a_{k+i+j} )_{0<=i,j<n}. Claim to prove: H_n(k) != 0 for all n >= 1, k >= 0.
A counterexample would be an explicit (n,k) with H_n(k) = 0, verified exactly (integer arithmetic).

## 2. Rules

- ORIGINAL IDEAS: you are not limited to methods from the literature (there may be no literature on this problem).
  Attack the core difficulty head-on.
- DeepSeek (or any other model) may be used ONLY for simple verification work, NEVER for strategy or ideas.
- No emails, no preprints, no external posting of any kind. Nothing leaves the workstation.
- NEVER stop to ask. NEVER report "no ideas": if a direction is exhausted, invent another.
- Stop ONLY when: (a) a full proof is found, or (b) a counterexample is found, or (c) the problem is reported solved by
  others, or (d) a real-world action by a human is genuinely needed. In cases (a)-(d) write the file named in section 7
  and finish the round normally; do not continue past a claimed proof/counterexample without an adversarial check.
- Label every claim honestly: proved / exact finite / observed / not attempted. These are Codex claims until independently
  reviewed. A "proof" of the conjecture must be checked adversarially (rewrite programs independently, re-derive the key
  identities) before being called a proof.

## 3. State of knowledge (verified n <= 262144; see the round reports for details)

- Verified: H_n(k) != 0 for all n <= 262144 and all k (two-prime number wall, round 21/22 and the long job in
  /data/projects/math/scratch/s9long_131072 and /data/projects/math/scratch/s9long_262144; user-reported background); independent exact checks through
  order 300 / 12288 in other rounds.
- OPEN CORE: non-periodic windows whose primitive kernel polynomial has roots off the unit circle (degree d = n-1, window length 2n-1).
- OPEN STATEMENT S (round 53): for every real middle v of length 2n-3 with H(xvy) = A + Bx + Cy + Dxy and singleton left extension
  set {x_v}, the rational extrapolant y* = -(A + B x_v)/(C + D x_v) is NOT a letter of the right extension set (symmetric when the
  right side is the singleton). Under the proved results, S for all n > 300 (or n > 12288) is equivalent to the conjecture.
- ROUND-54 NEGATIVE CONTROL: the real window 4123212232314 admits only the left letter 4; its exact rational extrapolant is the
  letter 2, which is a FORBIDDEN extension; the word 2123212232314 is non-periodic and singular, with both endpoint cofactors
  nonzero and all kernel roots off the unit circle. Therefore ANY PROOF MUST USE THE ADMISSIBILITY OF THE EXTENSION (which
  letters really occur), not spectral/kernel conditions.
- Round 55: admissibility is decided exactly (shortest obstruction from 41 seeds and substitution lifts; finite-state evaluator
  on desubstitution traces); S reduced to a Rauzy-graph condition: a real flank's Hankel recurrence cannot annihilate a new
  real width-n edge entering or leaving its Rauzy path; finite search 784,556,892 flank-edge pairs found 56,882 extra-edge
  incidences and none touching the flank path. All-order arithmetic step open.

## 4. DEAD routes (do not repeat; they are variants-proof dead, see /data/projects/math/shallit9_ideas/codex_round*_*.md)

bounded valuation; fixed prime / prime-power panels (Legendre, local, square classes, joint adjugate squares); sign rules;
Minkowski / covolume; divisibility D | H; size straddling; inductive closure via desubstitution of Hankel determinants,
weights (R_W false for the monoid of 79 letter maps), Schur border; ratio monotonicity along corridors; automaticity
certificate of the zero set with few residuals; near-periodic families (coverage vanishes: only 45 of ~21B^2 window classes
per band); positivity / inertia / signature of one Hankel form; spectral kernel conditions and cyclotomic exclusions (done
for the ranges stated in PARTIAL_THEOREM_v2.md); primitive divisor; Euclid normality reformulations; isolated odd-valuation
prime (finite only); Gramian/observability; anti-concentration; interval renormalization; recurrence radius; house/height gaps;
circulant beyond the dyadic family; parity-split scalar recursions.

## 5. Key files to read first each round

- /data/projects/math/shallit9_ideas/CHAIN_STATUS.md (chain log, previous round summary), CODEX_LEDGER.tsv
- the previous round's REPORT.md and PROOF_ATTEMPT.md (path given in the round header)
- /data/projects/math/scratch/s9codex_1206bc/ (round 55: SYNTHESIS of the Rauzy-graph reduction), /data/projects/math/scratch/s9codex_1206bb/ (round 54),
  /data/projects/math/scratch/s9codex_1206ba/ (round 53: SYNTHESIS.md, statement S, exact singular-word counts n<=8),
  /data/projects/math/scratch/s9codex_1206aq/PARTIAL_THEOREM_v2.md (reviewed lemmas), /data/projects/math/scratch/s9codex_1206z/DEAD.md,
  /data/projects/math/shallit9_ideas/codex_round*_2026120*.md (all reports)
- NOTE: some earlier manifests (rounds 50, 52) have entries that no longer verify; treat their data as claims unless re-derived.

## 6. Process rules (every round)

- No thread cap (TT 12-09): use the 96-thread workstation, but nice -n 10. Work only in your own round directory.
  Never touch /data/projects/math/scratch/s9long_131072 or /data/projects/math/scratch/s9long_262144, or other rounds' directories (read freely).
- 90-minute budget per round; save partial results as you go.
- Do NOT start any helper job that outlives your session; record PIDs of programs you start in PIDS.tsv; kill/wait for all
  your helpers before finishing; leave no loops or wrapper shells running.
- At the end run the broad stray check (ps and /proc/*/cwd under /data/projects/math/scratch/s9codex_* and /data/projects/math/scratch/s9long_*); kill only
  YOUR processes under YOUR directory; report others.
- Write SHA256SUMS LAST (after all files are final and no job of yours is running; exclude codex.err and live logs), run
  `sha256sum -c SHA256SUMS`, and state the exact results in your last message.
- Each round: write PREDICTIONS.md BEFORE testing; every tool must have synthetic singular controls on which it must FAIL to
  certify nonvanishing; produce REPORT.md (terse: proved / exact finite / observed / not attempted), PROOF_ATTEMPT.md (exactly
  which step is proved, which verified finitely, which missing) and, if anything is proved, PROOFS.md.
- Your final message of the round is logged by the chain supervisor into CHAIN_STATUS.md (you cannot write outside your
  directory; (added by the workstation)).

## 7. Stop/notify files (written INSIDE your round directory; the supervisor reads them) (added by the workstation)

- FINAL_RESULT.md  : a claimed full proof or counterexample (state it, the verification performed, and what an adversarial
  reviewer should re-derive). The supervisor stops the chain after the round.
- NEED_HUMAN.md    : a real-world action by a human is genuinely needed (say exactly what and why).
- SOLVED_BY_OTHERS.md : you found that the problem has been reported solved by others (cite the source).

## Update 12-08 TT (added by the workstation on TT's instruction, 2026-12-08)

- Do NOT extend finite verification as a goal. Every round must attack a method that proves H_n(k) != 0 for ALL n, k (infinitely many). Finite computation is allowed only to falsify or test an idea.
- Use a genuinely different strategy each round; original ideas are welcome; avoid the dead routes listed above.
- Structure: the lead/strategist is Codex model gpt-6.3-astra. It proposes the ideas, delegates sub-tasks to subagents running model gpt-6.3-astra as an expert panel (3-5 in parallel), and writes the round summary and REPORT.md itself.
- Process rules are unchanged: PREDICTIONS.md before tests, synthetic singular controls must fail to certify, SHA256SUMS last, record PIDs in PIDS.tsv, kill your own helpers, work only in your own round directory.
- Disk: /data is nearly full (about 11 GB free after cleanup). Keep each round's data small (hundreds of MB at most) and do not write large tables.

### Panel rule (added 12-08, from round 70 on; TT's explicit wish)

- Every subagent you spawn MUST be spawned with the spawn tool's `model` parameter set explicitly to `gpt-6.3-astra` (never rely on a default). You, the lead, stay on gpt-6.3-astra.
- REPORT.md must contain a table titled `Panel calls` with one row per subagent call: call number, task given, model name as pinned in the spawn call, outcome. The workstation checks the spawned rollouts' recorded model afterwards, so list only what you actually spawned.

### Storage rule (migration 2026-12-08)

- Keep working files and bounded temporary data under your round directory in /data/projects/math/scratch. Preserve existing files.
- The supervisor can archive reference files to `/mnt/nas/AdminHome/Shallit9/<round>/` while retaining local round directories. The older rounds named above can be read from the NAS under the same layout (names without the `s9codex_` prefix). See `/mnt/nas/AdminHome/Shallit9/INDEX.tsv`.
- The old-to-new path map is `/data/projects/math/PATH_MAP.tsv`.

## Update 12-09 TT (added by the workstation on TT's instruction; applies from the next round)

TT: keep running until 14:00 SGT today, and at the same time push toward a PROOF.

- Every remaining round must be aimed at ASSEMBLING the accumulated partial results (rounds 64-88: kernel-support and coefficient-count bounds, the arc-cover escape, the integer left inverse of the first floor(20n/111)+1 columns, parity/Mahler transport, return-gap periodicity, and the negative controls) into ONE explicit proof route for ALL n.
- The lead (gpt-6.3-astra) must write `ROUTE.md` in the round directory every round, stating: (a) the chain of lemmas, each marked proved / claimed-pending-review / missing, with the round that proved it; (b) which lemma closes the gap to H_n(k) != 0; (c) the single missing step, stated precisely enough to attack.
- The sol panel (every spawn pinned to gpt-6.3-astra, with the Panel calls table kept) tests and attacks that missing step.
- Do NOT set new finite-verification goals or prove isolated lemmas unless they feed the route. Finite computation is only to falsify.
- The previous round's `ROUTE.md` (if present) is the starting point; update it rather than restarting.

## Update 12-09 TT parallel (added by the workstation on TT's instruction; applies from the next round that starts)

TT: maximize concurrency; run everything in parallel at full speed.

- The earlier "at most 8 compute threads" limit is lifted: the workstation has 96 threads, 436 GB RAM, 4 GPUs. Run your own compute jobs niced (`nice -n 10`) so the standing heavy jobs and other projects keep running, and keep total RAM use below about 85%.
- The lead (gpt-6.3-astra) must spawn the MAXIMUM useful number of concurrent gpt-6.3-astra subagents (target 8-12, every spawn pinned to gpt-6.3-astra, Panel calls table kept). Each attacks a DIFFERENT branch of the missing step in ROUTE.md (the Schur residual w = v - u A^{-1} B != 0 for admitted flanks / Statement S) with a different strategy, and runs its own compute in parallel (CPU; GPUs only if one is free: the heavy-gpu jobs currently occupy all four GPUs, do not preempt them).
- The lead merges the branches into ROUTE.md (updating the previous ROUTE.md, not restarting it) and states which branches failed and why.
- Storage rule, sol pin, Panel calls table and process rules unchanged.

## Update 12-09 TT master (added by the workstation on TT's instruction)

- The Codex loop does not stop on its own: there is no deadline. It stops only on a stop file (CHAIN_STOP), the disk guard, or a round's FINAL_RESULT.md / NEED_HUMAN.md / SOLVED_BY_OTHERS.md.
- After 14:00 SGT on 2026-12-09 the Claude master assigns directions between rounds via /data/projects/math/shallit9_ideas/MASTER_DIRECTIONS.md. The lead must read it at the start of each round and follow or answer each direction in ROUTE.md (and say which it did not take, and why). The Claude master only monitors and supplies ideas; Codex does all the work.
- The full-concurrency directive above applies from the first round that starts after this update: the lead spawns 8-12 concurrent gpt-6.3-astra subagents (pinned, with the Panel calls table), each on a different branch of the missing step.

## Master 12-09 20:00 SGT (Claude master; goal-file rule for every round that starts from now on)

Rounds 99-101 repeated the same diagnosis in 11-43 min with 10 subagents.

(A) MINIMUM EFFORT: a round may not end before 60 min unless it has produced a NEW tested statement. Each round must state at its start the one new idea it tries that earlier rounds did not (list the earlier ideas from ROUTE.md and the ideas logs; repeats are forbidden), and must spawn sub-attacks on genuinely different mathematics, not re-diagnoses of the same missing step.

(B) Suggested NEW angles (the lead may add its own):
1. Reformulate nonvanishing as a statement about a rank-one update (Sherman-Morrison) along the Rauzy path and look for a monovariant (sign / valuation / size) that is monotone along the path from a small verified order, proved by induction on path length.
2. Prove nonvanishing of the endpoint residual in the 2-adic completion of the specific endpoint pairing, using the Mahler 4-state system (the a_{2k}, a_{2k+1} relations) to get v_2(residual) = an explicit function of the seam word. (The earlier "valuation is random" result was for H_n itself, not for the Schur residual of an ADMITTED endpoint: test the valuations of w on all admitted flanks up to order 2000, which direction 4 asked for, and report the table.)
3. Look for an algebraic identity H_n(k) = product of simpler determinants after the substitution (e.g. the 2x2 block-Hankel Schur complement being a Hankel-like matrix over Q[x]/(x^2 - ...)), test numerically for n<=64.
4. Search the counterexample side: use the verified range (n<=1,048,576, all shifts, from the heavy GPU jobs) to extract, for each order, the minimal |H_n(k)|-related quantity or the smallest 2-adic/3-adic valuation gaps, and see whether any order is "close" to zero in a structured family that suggests where a zero could appear.

Also: the lead writes a short plain-language "state of the proof" (<= 1 page) into STATE_OF_PROOF.md in the round directory every round, listing the proved lemmas with round numbers and the one remaining gap.

## Update 12-09 TT unlimited (added by the workstation on TT's instruction; applies to every round that starts after this)

TT: run Codex at maximum concurrency, no upper limit.

- Each lead spawns 20 OR MORE concurrent gpt-6.3-astra subagents (pinned, Panel calls table kept). No cap besides API rate limits: on a rate-limit error back off and keep going. The old "at most 8 compute threads" limit is gone.
- Several lead branches (A-F) run IN PARALLEL in separate round directories (r<N>_<branch>); see BRANCHES.md for each branch's assignment. Write only in your own directory; read sibling directories freely. A merge lead (branch M) periodically reads all branch reports and updates MASTER_ROUTE.md.
- Everything else (storage rule, sol pin, process rules, STATE_OF_PROOF.md, MASTER_DIRECTIONS.md) stays.

## Rule on SOLVED_BY_OTHERS (added 12-10 by the workstation, master decision after the r210 false positive)

- SOLVED_BY_OTHERS.md may ONLY be written after the round has fetched the PRIMARY source and confirmed that the problem statement there matches ours EXACTLY (the same morphism 1->12, 2->23, 3->14, 4->32 and the same question: all Hankel determinants of the fixed point nonzero) AND a proof or preprint is cited.
- A note in an unrelated talk or list does not count. (r210 mistook a note on "Problem 9" of the 2000 talk "Ten Problems I Can't Solve", which is "Diversity of Sequences", for our problem. Our problem is Open Problem 9 of the 2010 MIT talk open10r.pdf slide 35, and that talk's update list has no update for it.)
- If a claim cannot be confirmed this strictly, write it as a note in REPORT.md and keep working. Do not stop the chain.

## Prior art (added 12-10 by the Claude master)

Read /data/projects/math/shallit9_ideas/prior_art.md (copy on the NAS: /mnt/nas/AdminHome/Shallit9/prior_art.md): the problem is OPEN as of 2026-12-10; related work is the Cora and Jeffrey Shallit paperfolding paper (8 integers), ProofRush (13R existence, rank > 13n/43) and the anonymath divisibility paper. Fetch the primary sources before using them. The r210 "solved by others" claim was a false positive.

## Model and effort rule (TT 12-13): everything gpt-6.3-astra, Medium by default
- Leads and every substantive subagent: model gpt-6.3-astra at Medium reasoning effort. Simple or repetitive checks (replays, file checks, recomputations): gpt-6.3-astra at Low effort. gpt-6.2-sol is no longer used. Never use Fast mode or persistent mode.
- Do not use High/XHigh/Max unless one specific step clearly needs it; say which step and why in that round's REPORT.md.

## Quota rule (TT 12-14, supersedes the effort lines above)
- Quota was exhausted on 12-14 after hours at Medium. Leads A/C/D/E run at LOW effort; the merge lead M and ROUTE/synthesis steps run at MEDIUM. Subagents: gpt-6.3-astra at Low by default, Medium only for a step that clearly needs it. No Fast mode, no persistent mode.
- Use at most about 6 concurrent subagents per lead; prefer fewer, more targeted subagents over broad fan-out.

## Effort rule (TT 12-14 11:16, supersedes the Quota rule above): usage is not a constraint
- All leads (A C D E M) run gpt-6.3-astra at Medium. Substantive subagents: Medium; Low only for simple/repetitive checks. High/XHigh only for one specific step that clearly needs it, noted in the report. No Fast mode, no persistent mode. The ~6-concurrent-subagent cap per lead stays.

## Sanity-check note 12-19 (information only, not a constraint on any route)

A referee thread reports that r1887_A's argument holds but is vacuous in the general case (D_s=N), and that its arguments barely depend on the actual letter values. Independent exact rational check (fixed point of 1->12, 2->23, 3->14, 4->32; Hankel det of a_{k+i+j}):
- Real values (1,2,3,4): H_11(189) = -32 (nonzero). Values (3,4,5,6): H_11(189) = 0.
- Other value sets have genuine zeros: (1,2,3,5) at n=5,k=10 (also k=11,54,55,86,87,122,123); (1,3,2,4) at n=7,k=18 (also 34,66,106,130); (1,-2,3,4) at n=8,k=8 (also 9,120,121). The referee also reports (3,1,4,2) has zeros (not found here for n<=8,k<150).
- Consequence: any all-n proof must use the specific values (1,2,3,4). A cheap sanity test for a candidate lemma: check whether it also "proves" nonvanishing for (3,4,5,6); if so it is wrong or vacuous.
