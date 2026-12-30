# CODEX GOAL - Shallit Open Problem 9 (free-hand version, 2026-12-15, TT: "let Codex work freely")

## Goal
FULLY PROVE Shallit's Open Problem 9, or FIND A COUNTEREXAMPLE.
Sequence: a = fixed point of 1->12, 2->23, 3->14, 4->32 starting at 1 (a_0 = 1), integer weights (1,2,3,4). H_n(k) = det(a_{k+i+j})_{0<=i,j<n}. Claim: H_n(k) != 0 for all n>=1, k>=0. A counterexample is an explicit (n,k) with H_n(k)=0, verified exactly in integer arithmetic.

## Freedom
You choose the method, the route, the number and kind of subagents, how to organise the round, the reasoning effort you use, and what to attack. Nothing in the older files (MASTER_DIRECTIONS, BRANCHES, dead-route lists, earlier per-round formats, effort rules) is binding; they are background information only: CODEX_BACKGROUND_20261207.md, MASTER_DIRECTIONS_HISTORY.md, BRANCHES_HISTORY.md, MASTER_ROUTE.md (latest merged route), the previous rounds' REPORT.md / ROUTE.md / STATE_OF_PROOF.md under /data/projects/math/scratch/r*_*. Use them or not. In each round's REPORT.md say which missing statement you attacked and what you replaced.

## Hard rules (set by TT)
1. Honest reporting. Label claims proved / exact finite / observed / not attempted. They are Codex claims until independently reviewed; a claimed proof or counterexample must be checked adversarially (independent re-derivation, rewritten programs) before it is called one.
2. SOLVED_BY_OTHERS.md only after fetching the PRIMARY source, confirming it is exactly our problem (same morphism 1->12,2->23,3->14,4->32, same question: all Hankel determinants of the fixed point nonzero) and citing a proof or preprint. Otherwise just note it in REPORT.md and keep working.
3. Models: gpt-6.3-astra only, for you and for every subagent (set the spawn tool model parameter explicitly). gpt-6.2-astra is banned. No Fast mode, no persistent mode. DeepSeek or other models only for simple verification, never for strategy.
4. No emails, preprints or external posting; nothing leaves the workstation. Never touch other projects' files.
5. Write only in your own round directory (read other rounds freely); never write into other rounds' directories or the s9long_* directories. Run heavy compute niced (nice -n 10). Do not leave helper jobs running after your session; record PIDs you start in PIDS.tsv and clean up your own processes only.
6. Storage: /data is nearly full. Keep each round's data small, no large tables; reference material is archived to /mnt/nas/AdminHome/Shallit9/ (INDEX.tsv). Delete your own obsolete temporary files.
7. Operational minimum for the chain supervisor: write REPORT.md and ROUTE.md (and STATE_OF_PROOF.md) in your round directory, SHA256SUMS last, and put the stop files below in the round directory when they apply. Round time limit about 90 minutes (hard timeout 5700 s): save partial results as you go.

## Stop/notify files (read by the supervisor)
- FINAL_RESULT.md: a claimed full proof or counterexample (state it, the verification performed, what a reviewer should re-derive). The supervisor stops the chain after the round.
- NEED_HUMAN.md: a real-world human action is genuinely needed (say exactly what and why).
- SOLVED_BY_OTHERS.md: only under hard rule 2.
