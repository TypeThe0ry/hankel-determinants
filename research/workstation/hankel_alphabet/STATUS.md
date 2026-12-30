# hankel_alphabet — status

Goal: sequence on the 16 paperfolding slots (slot = case*4+pos) with <=6 (then 5) distinct values,
all shifted Hankel dets nonzero, certified mod p1^2 (even shifts) and p2^2 (odd shifts).

## Code (src/, binaries in bin/)
- common.h: slots, leading-minor elimination over Z/m (m=p or p^2) with 1x1/2x2 pivots
  (2x2 pivot handles isolated zeros; two consecutive minors divisible by p => "stuck" = fail).
- sanity.c, exact_check.py: checks on the Shallit 7-value map.
- stage1.c: maps with <=k block values mod p, windows A(i<80,n<=8) B(i<80,n<=24) C(i<300,n<=40).
- stage2.py: pairs (p1 even shifts, p2 odd shifts), joint partition = common refinement.
- stage3.c / run_stage3.py: lifts mod p^2 constant on joint blocks, windows (i<60,n<=15), (i<150,n<=25), (i<400,n<=45), all n.
- dfs.c: zero-free number-wall DFS over F_p (a0=a1=1 normalisation).

## Sanity (passed)
- 7-value map: zero-free mod 9 on odd shifts and mod 121 on even shifts (i<400, n<=60); mod 3 odd shifts zero-free on even n; mod 11 even shifts zero-free on even n. Mod-p^2 minors agree with exact Bareiss dets (i<40, n<=20).
- stage3 recovers the known 7-block lifts (mod 9: 6 lifts pass; mod 121: 1210 of 11^6 pass big window, including 111*known).
- stage1 recovers the known 3-letter mod-3 map (class E, odd shifts).
- DFS: F_3 max length 4, F_5 max length 22 (matches brief).

## Results (2026-12-19)
### Stage 1 (<=3 residues, up to scaling; windows A,B,C), then re-screen D (i<3000, n<=63)
| p | parity | maps | pass C | pass D |
|---|---|---|---|---|
| 3 | 0/1 | 21.5M | 80/80 | 80/80 |
| 7 | 0/1 | 250M | 8/8 | 8/8 |
| 11 | 0/1 | 707M | 14/14 | 8/8 |
| 19 | 0/1 | 2.3G | 1174/1174 | 8/8 |
| 23 | 0/1 | 3.45G | 3184/3178 | 58/58 |
| 5 | 0/1 | 107M | 0/0 | - |
p=23: 8 universal + 50 non-{0,±1} structural bases per parity (values 1,-1,x; checked to i<40000, n<=63: no even-n zero, odd-n zeros ~ random density).
All survivors are class E (n even zero-free); class O never survives.
For p>=7 the genuine (pass-D) survivors are the same 8 maps per parity, all with values {0,1,-1}
("universal" maps, zero-free on even n modulo every prime tested). Pass-C survivors at p=19 (and large
primes like 89, 97 in a targeted test) are chance survivors that die at n<=63.
Known mod-11 negative base (1,-1,3,1,-1,-1) is NOT a stage-1 survivor: consecutive zeros at i=16, n=27,28.

### Stage 2/3 (pass-D survivors)
Min joint blocks = 3. Pairs with <=6 joint blocks: 896 (with p=23), all involve p=3 on one side, and the p=3 side has
no good mod-9 lift on the joint blocks (passS=0 in every case). Pairs not using p=3: min joint blocks = 8 (all 2496 such pairs).
Known negative reproduced: 11^5 lifts, passS 33660, passL 0.

### Extension: all good mod-9 maps with <=6 values (p3lift.c), then partner search (partner.c)
Enumerate every mod-9 map reducing to a pass-D mod-3 base, <=6 distinct values, all-n zero-free mod 9 to
i<3000, n<=63. For each partition, search the other parity at p in {5,7,11,13,17,19,23} for any map
constant on the partition (any values) that is class-zero-free mod p (to D) and has good lifts mod p^2.
(partner.c recovers the known 7-block mod-11 base and its 1210 good lifts.)
RESULT mod 9: NO good map with <=5 values on either parity; exactly 40896 good maps with 6 values per
parity (111.9M candidates tested per parity). So a p=3 side can never give a 5-value certificate.
Partner search: zero bases at p=5,7,11 (12684 partitions), p=13/17 running. No mod-9 partition refines
any p>=7 3-residue base.

### Stage 4
stage4.c verified the known 7-value map: integer wall nonzero mod 2^61-1, n<=2000, i<=30000.

### Side job
- F_7: COMPLETE. max length of zero-free-wall sequence = 52 (6.9e7 nodes with a0=a1=1). Example
  1166314334235126611463641661463641166215324334136611 (exact check: zero-free, no extension).
- F_11: stopped at 2 h cap (not exhaustive); deepest 74: 1121122136211311212958715247968142271955615462462615247159428619363547663a (base 36), verified zero-free.


### Task A: doubling e = Phi_kappa(f)  (src/gen_auto.py, src/dbl.c, src/dbl_modp.c, outputs in dbl/)
3164 letter sequences x codings {+-1,+-2,+-3} x kappa{1,2,3}: 76230 tested, 1133 pass F1 (n<=60,i<=600),
1126 pass F2 (n<=1000, i<=10000, mod 2^61-1). True #values of e: 4:425, 5:598, 6:103 (min 4).
Mod-p certificate (k<3000, m<=63, p=3,7,11,19,23): (i) z_k(m)=0 mod p occurs for every candidate at every
prime; delta has no zero-free class mod p or p^2. No candidate.

### Task B: Codex round (codex/prompt.md, codex/reply.md, codex/test_ideas.py)
5 ideas; all cheap tests falsify (idea 3 not testable as stated). Side find: f_j=(-1)^j(11+3 lam_j)
gives 4-valued e={+-kappa,8,14} with integer wall nonzero mod 2^61-1 for n<=1000, i<=10000 (kappa 1..5,7),
but z=0 mod p at all five primes.

### New drivers (src/gen_slots.py, src/gstage1.c, drivers/*.slots, out/drv/)
gstage1 (DFS with prefix pruning) reproduces PF frame counts (p=3: 80; p=7: 48/8/8; p=11: 1026/14/8).
p=3: RS_B4 80/80, PF_A4 80/80, PF_C2 80/80, PF_B4 1344, PF_8blk 1344; RS_A4, RS_C2, PD_*, TM_* : 0.

### 4-residue stage 1
p=7 even shifts: 2.4e10 maps, passC 528, pass D 528 (all class E). Stage 2/3: 2560 pairs <=6 joint blocks,
all with p=3 odd side, all die mod 9 (0 candidates).
F_11 DFS: see side job.

### RS frame stage 2/3 (src/gstage3.c, src/gpair.py)
RS_B4 bases: p=3 80+80, p=7 8+8. Joint-block min 3; 128 pairs <=6; all die on the mod-9 side (passS=0). 0 candidates.

### Positivity route (posit/; read-only look at sobolewski_ulas/paper_c32)
S-U mechanism: base-3 last-digit reduction -> block circulant over cube roots of unity -> N_q=|delta+(w-1)tau|^2
(definite) plus archimedean invariant |delta_q|<=|tau_q| propagated by the recursion (delta,tau of difference seq).
Sign test (exact dets, i<64 / 128, n<=16): c+2, c+3, b+-2, b+-3, 4+c_j+-c_{j+1}, 2c_j+c_{j+1}: NO class mod 4 with
constant sign (2c_j+c_{j+1}: only (0,2)); mod 8 only scattered classes (e.g. b+t: order 7,15 constant). Doubling
4-value survivors: even shifts constant in every class (= the proved identities), odd shifts mixed. Nothing transplants.

### Tripling transplant (posit/triple.py, posit/triple.txt)
Rules: carrier residue a0, e_{3j+a0}=eps(j)(alpha0+beta f_j), other residues eps_a(j)*const (+-1,+-2), eps in
{1,(-1)^j, period-3 patterns}; 60000 rules. T1 (eps in {1,alt}, 3840 rules): NO rule has constant sign in all 9
(shift mod 3, order mod 3) classes for random f. T2 fixed points f=e: 40 distinct bounded ones (alpha0=0), all with
values {+-1,+-2}, all integer-wall nonzero mod 2^61-1 for n<=1000, i<=10000; sign classes: 0/9 constant mod 3,
<=28/81 mod 9; zeros mod p and p^2 (p=3,5,7,11,13) in every (shift mod 3, n parity) class -> no certificate.
(alpha0 != 0 fixed points are unbounded.)
paper_c32: shift-0 only, unbounded digit counts; no zero-avoiding sequence there.
4-residue p=7 odd shifts: 528 genuine; stage 2/3 with all survivors: 4224 pairs <=6, 0 candidates;
pairs avoiding p=3 need >= 8 joint blocks.

## Backlog
- finish stage1 for p=23,5,13,17 and 4-residue (p=7,11); re-screen D; rerun stage2.
- p3lift results -> partner search; if hits, stage 4.
- maybe: mod 27 / mod 4,8 sides; 5-value target.

## cert/ (2026-12-19): automatic number-wall certificate for S3/S11 — not closed (F_9 kernel >=973k, F_121 >=1.40M); see cert/REPORT.md

## 2026-12-19 10:2x poll: 7-value mechanism now proved by hand (cloud side); cert/ job closed, no cert processes, scratch deleted. Running: p=11 4-res stage1 parity 0 (1h52m, no result), partner p=17 (59925 partitions, 0 bases, 0 hits), driver sweep still at p=7 PF_8blk (p>=11 not started). /data 76G free, dir 39M.
# cert4094: exact number walls of a2=c+2, a4=c+4, orders 1..4094, shifts 0..49199 (2026-12-19)
- 12 blocks of 4100 shifts, gmpy2 exact, about 330-380 s per block. Script wallblock.py, logs blk*.log, lists blk*.q.txt.
- ZERO: none. Every wall entry of a2 and a4 is nonzero for n<=4094, i<=49199.
- |A|>|B| (root -A/B outside [-1,1]) only at:
  - order 6: 6150 entries
  - order 8: 1538
  - order 14: 769
  - order 44: 384
  - order 98: 96
  - nothing at orders 99..4094.
- 4|A|>|B| at n>=99, as (order, root; count): (99, .309; 96) (99, .444; 96) (108, .318; 96) (305, .265; 48) (307, .463; 48) (315, .271; 48) (317, .482; 48) (675, -.285; 12) (823, -.264; 12) (840, -.362; 12) (842, -.386; 12) (1680/1682/1684/1686, about -.39; 6 each) (1695, -.7836; 12) (3360, -.4975; 3) (3362, -.4983; 3) (3372, -.4883; 3) (3374, -.4891; 3).
- Top 20 |A/B| at orders 2047..4094 (order, root): 3362 -.49831; 3360 -.49754; 3374 -.48906; 3372 -.48831; 3373 +.14471; 3361 +.14392; 3417 +.14292; 3362 -.14096; 3361 -.14091; 3373 -.14020; 3372 -.14016; 3361 -.12510; 3360 -.12506; 3374 -.12451; 3373 -.12447; 3365 -.08634; 3369 -.08601; 3366 -.07537; 3364 -.07537; 3370 -.07512. Each occurs 3 times in the shift range.

## 2026-12-19 ~22:20 status of the three older searches
- Partner search: FINISHED. p=5,7,11,13,17: 13632 partitions each, bases=0, goodlifts=0, 0 hits. The log is gzipped to logs/partner.txt.gz (4.2 MB -> about 0.2 MB). I deleted out/partner_tmp.txt and the runner pid file.
- p=11 4-residue stage 1: RUNNING. The even-parity half is about 72% done after 5.6 h; 585 class-E survivors so far, in out/s1_p11_pi0_b4.txt. The odd-parity half follows. Expected remaining time is about 10 h, then re-screen D, stage 2 and stage 3.
- Driver sweep p>=11: RUNNING (run_drivers.sh, logs/drivers_results.txt). At p=11, RS_A4 and RS_C2 gave 0 survivors on both parities; RS_B4 even parity has been running for 3.3 h (it took 15 min at p=7). The remaining frames at p=11,13,19,23 will probably take several days.
- /data free space is 72 GB (99% used); the project dir is about 45 MB.
