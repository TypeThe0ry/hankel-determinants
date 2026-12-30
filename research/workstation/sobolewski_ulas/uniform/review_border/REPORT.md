# Referee report: allk.tex, "Border identities and the zero sets of D, G, T" (+ Lemma Wall)

Verdict: no false statement found. Every formula is correct as stated, signs and powers of c included. There are four
logical/presentation gaps (G1–G4) and three minor points (M1–M3). Each has a short fix, and none changes a statement.

## (1) Wrong or unjustified statements, with fixes

**G1. Wall and Gall depend on each other (proof gap, fixable).** The last lines of Wall's proof say
"D(c) is either identically zero in c or nonzero at c=1". Wall does not prove this when every pair is equal but some
block has det 0. That case needs Gall's induction (an equal block with det 0 also has 1^T adj 1 = 0). Gall in turn
uses "otherwise D is the nonzero entry of Wall". That needs kappa != 0, so it needs sigma >= 0 at the smaller orders,
which is Wall's "0 <= sigma <= 1". Corollary borderc quotes Wall for "D=0 => S=0".
*Fix:* make one joint induction on n, for all t at once. Its hypothesis at order n is
(i) D=0 => S=0 and (ii) D != 0 => 0 <= sigma <= 1, with kappa in [1,4] for the kappa entries.
Prove both in Gall's paragraph, and make Wall and Corollary borderc cite that paragraph.

**G2. The kappa entries of Wall are undefined when a D factor is 0.** sigma^{(s)}_q = S/D is undefined then.
*Fix:* write each entry as a polynomial, i.e. det N + 1^T adj(N) 1, for example
(D_q)^3 + 3(D_q)^2 S_q, and a^2 b + 2ab S_a + a^2 S_b with a = D^{(s)}, b = D^{(s+1)}.
The same applies to the D^{(s)} in the column rho=1 for tau=2. I checked these polynomial forms numerically (below).

**G3. Theorem zeros, auxiliary fact.** The text says "x in I^G => x in I^D or x+1 in I^D". This is false at level
l=1, because I^G_1 = {1} and I^D_1 is empty. The text gives the reason "L+1 in I^D for l >= 2", but the reduction
lands on levels l-1 >= 1, so level 1 is reached.
The fact is used only in cases (1,0), (2,0), (1,2) and (2,1). In each of them the other coordinate is in I^D at the
same level, which forces l >= 2, so the proof survives.
*Fix:* state the fact for l >= 2, and add "(the level is >= 2, since the other coordinate lies in I^D)".
I confirmed by brute force that the fact holds for levels 2..5 and fails at level 1.

**G4. Theorem zeros, base case.** "Induction on n" calls on order q+1, and q+1 = n when n = 1. Examples are the Wall
entry for (tau,rho)=(2,1), D^{(s)}_1 (D^{(s+1)}_0)^2 kappa, and the Gall entries for (1,1) and (2,1).
*Fix:* state the n=1 case.
- D^{(t)}_1 = w(t+1) != 0, and 1 is in no I^D_l.
- G^{(t)}_1 = w(t+1) - w(t+2). This is 0 iff 3 does not divide t+1 or t+2, i.e. iff t ≡ 0 mod 3. That is exactly
  the level-1 condition, since levels l >= 2 need n >= L >= 3.

The rule for T at n=1 uses G at n=0: G_0 = 1, and the right-hand side is false because 0 is in no I^G_l. Say so,
because the Theorem states G only for n >= 1.

**M1. Corollary borderc.** The formula for r' needs X_2 != 0, i.e. D^{(m-1)}_{q+1} G^{(m)}_{q-1} != 0. Only Phi != 0
is assumed. *Fix:* add "when (m,q) is regular", or add that condition.

**M2. Wall proof.** The letter c is used as a polynomial variable in D(c) = det(N + cU), while c = 2 is fixed
throughout. *Fix:* rename the variable to y.

**M3. Exact signs (optional).** The signs left as "up to sign" are deterministic. The (-1)^q patterns below were seen
in all computed cases; I did not prove them.
- Wall: D^{(t)}_n = (-1)^q · entry for every (tau,rho) except (1,2), where the sign is (-1)^{q+1}.
- Gall: G^{(t)}_n = (-1)^q · entry for (tau,rho) in {(0,0),(1,0),(2,0),(2,1)}, and (-1)^{q+1} · entry for
  (0,2),(1,1),(1,2),(2,2).

### Steps checked by hand and found correct
- **Lemma border, T.** The bordered matrix gives T = -det[[H,1],[1^T,0]]. Downward row differences give 3 - c·w.
  Expanding along the last column gives the sign (-1)^{0+n}. Removing 3 × (the 1^T row) and transposing gives
  (-c)^{n-1} G^{(k)}_{n-1}. Total: -(-1)^n (-c)^{n-1} = c^{n-1}. ✓
- **Lemma border, gamma.** The minor is 3U - cW_n. Then (-1)^n (-c)^n (D - (3/c)S) = c^{n-1}(cD - 3S). ✓
- **Phi, q=0.** Both sides are 1. ✓
- **Phi, q >= 1.** The reduction to (*) is right, using the T-identity at orders q+1 and q.
- **Grassmann–Plücker.** The identifications are right.
  - D^{(m-1)}_{q+1} = ε[S c0 cq], D^{(m-1)}_q = ε[S c0 e_q] (cofactor sign +), G^{(m-1)}_q = ε[S c0 1],
    with ε = (-1)^{q-1}.
  - D^{(m)}_q = [S cq e_q] and G^{(m)}_q = [S cq 1], using W^{(m)}_{ij} = C_{i,j+1}. G^{(m)}_{q-1} = [S 1 e_q].
  - Substituting (a,b,x,y) = (c0, e_q, cq, 1) into [Sab][Sxy] - [Sax][Sby] + [Say][Sbx] = 0, with [S e_q 1] = -[S 1 e_q]
    and [S e_q cq] = -[S cq e_q], gives ε·((*) LHS - RHS) = 0. ✓ The three-term relation itself is the standard one. ✓
- **Corollary borderc.** Y = 1 - (3/c)σ, the formulas for X_1 and X_2, and gamma = 0 <=> (D = 0 or σ = c/3) are all
  correct (the last one given D=0 => S=0).
- **Wall.** The block patterns from r+r'+τ+1 ∈ {3,6} and the class sizes are right. The unequal pairs are
  (0,{0,2}) for ρ=1,2; (1,{0,1}) for ρ=1; (2,{1,2}) for ρ=2. All nine table entries, κ, S=D in the G² cases, and
  σ = 1 - 1/κ are right.
- **Gall, Laplace argument.** It is complete.
  - A block that does not contain ρ meets only its own rows, so it splits off when square. It forces 0 exactly when
    it is an unequal pair, which happens only for (τ,ρ)=(0,1).
  - For the block containing ρ: a single class gives G. A pair with n_r = n_ρ gives ±D·G. A pair with n_r = n_ρ + 1
    gives ±D·G, with A square and [B|1] = G by Hankel symmetry.
  - n_r ∈ {n_ρ, n_ρ+1} always, so there are no other cases.
  - I derived all nine (τ,ρ) entries by hand, and they match the table.
- **Gall, D=0 part.**
  - The adj expansion of the direct sum is right. det of an equal pair is (-1)^{q'}D², and its 1^T adj 1 is
    2(-1)^{q'}DS. For an unequal pair, 1^T adj 1 = ±G².
  - The induction orders q, q+1 are < n for n >= 2. The base n=1 is trivial (D_1 = w(t+1) >= 1).
  - D=0 => S=0 holds in every case: an equal block with det 0 also has adj-sum 0, and if G = 0 then s(P) = 0.
    This is subject to G1 (the induction must also carry the σ bounds).
- **Theorem zeros.**
  - The digit reductions are right. Note that 3q'+ρ >= L <=> q' >= L' is used for I^G but is not written out.
  - The l=1 analysis is right.
  - I checked all nine D cases and all eight nonzero G cases by hand as equivalences with the disjunction over the
    table factors. Correct, given G3 and G4.

## (2) Numeric verification (fresh code, python-flint; scripts in this directory)
- **exact_checks.py 60 150** (exact fmpz, 0 failures; output in exact_60_150.json), for t,k <= 61 and n <= 151 as
  each identity needs. It checks:
  - T = c^{n-1}G_{n-1} and gamma = c^{n-1}(cD - 3S), for k = 1..61 and n = 1..151 (9211 each);
  - Phi = c^q G D and (*), for m = 1..61 and q = 0..150;
  - Phi = 0 <=> G=0 or D=0;
  - Y = 1 - (3/c)σ, X_1, X_2 and r', exactly as rationals;
  - gamma = 0 <=> (D=0 or σ = 2/3); 42 zeros came from σ = 2/3 with D != 0;
  - Wall: the table up to sign in its polynomial forms, S = D in the G² cases, D=0 => S=0 (4216 zeros), σ ∈ [0,1];
  - Gall: the table up to sign, and D=0 <=> some Wall factor is 0;
  - Theorem zeros for D and G (t <= 60, 1 <= n <= 150) and for T (k = 1..60, n = 1..150).
- **exact_checks.py 30 80**: the same checks, 0 failures.
- **mod_zero.py** (t = 0..80, n = 1..240): Theorem zeros for D, G and T. A value nonzero mod 2^61-1 proves it nonzero.
  All 25463 values that were 0 mod p were recomputed exactly and are exactly 0. 0 mismatches. This range is rigorous.
- **mod_tables.py** (mod 2^61-1, t <= 80, n <= 240; not rigorous, corroborating only): border, gamma, Phi, the Wall
  table (±, polynomial form), S = D in the G² cases, D ≡ 0 => S ≡ 0, the Gall table (±). 0 mismatches.
- **comb_check.py 1200** (pure combinatorics, t < 1200, 1 <= n < 1200): RHS_D(n,t) <=> OR of the 𝒟/𝒢 predicates of
  the Wall factors, and RHS_G(n,t) <=> OR over the Gall factors (entry 0 => true). 0 mismatches.
  It also checks the digit reductions for levels 2..7 exhaustively (0 mismatches), and the auxiliary facts per level
  (level 1 fails, levels 2..5 hold; see G3).
- **gall_signs.py** (t <= 24, n <= 60): the sign patterns in M3.
