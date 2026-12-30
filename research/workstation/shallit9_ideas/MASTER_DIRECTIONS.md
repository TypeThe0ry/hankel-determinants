# MASTER_DIRECTIONS (12-15, TT: Codex works freely)

No master directions. Codex chooses its own route, method, effort and organisation. Only the hard rules in CODEX_GOAL_20261207.md apply. The earlier directions are kept in MASTER_DIRECTIONS_HISTORY.md as optional background.

## Sanity-check note 12-19 (information only, not a constraint on any route)

A referee thread reports that r1887_A's argument holds but is vacuous in the general case (D_s=N), and that its arguments barely depend on the actual letter values. Independent exact rational check (fixed point of 1->12, 2->23, 3->14, 4->32; Hankel det of a_{k+i+j}):
- Real values (1,2,3,4): H_11(189) = -32 (nonzero). Values (3,4,5,6): H_11(189) = 0.
- Other value sets have genuine zeros: (1,2,3,5) at n=5,k=10 (also k=11,54,55,86,87,122,123); (1,3,2,4) at n=7,k=18 (also 34,66,106,130); (1,-2,3,4) at n=8,k=8 (also 9,120,121). The referee also reports (3,1,4,2) has zeros (not found here for n<=8,k<150).
- Consequence: any all-n proof must use the specific values (1,2,3,4). A cheap sanity test for a candidate lemma: check whether it also "proves" nonvanishing for (3,4,5,6); if so it is wrong or vacuous.
