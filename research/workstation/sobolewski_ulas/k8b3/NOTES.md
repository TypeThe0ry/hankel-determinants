# b=3, k=8 — PROVED in outline 23 Dec (k8.py passes: W3 formulas n<120, red8 n<100, closed forms q<150, theorem n<400)
H8 after ops = [[H2+2U, U-cW2, U],[U-cW2, cW2, 0],[U, 0, -cW3]]: the k=5 shape of Lemma red53 with (H1,W1,W2)->(H2,W2,W3), Kmu mu=1 with (H3,W2,H2).
W3_n=[w(i+j+4)]: pairs {0,2},{1}: D3_{3q}=±D1_q^3(1+3s1_q), D3_{3q+1}=±G1_q^2 D1_q, D3_{3q+2}=±G1_q^2 D1_{q+1} (sigma3=1); D3≠0 iff D meets [n-1,n+3].
 n=3p: ∝ D3 D2 (h3 + (1+(s3-s2)/2) T3);  n=3q+2: same with D2,h3,T3 at q+1;  n=3q+1: c D3_q Pt_q(2+s3_q/2), Pt = P^1 with (H3,W2): (x-1), -S2/2, -2 G2 γ3.
Closed forms (same last-entry lemma as k=7): q=3u+1: th_{u+1}+x-1+(s1_u-sig_{u+1})/2; q=3u+2: th_{u+1}+x-1+(s1_{u+1}-sig_{u+1})/2;
 q=3u,u∈D: th3_q + x - 3/2 + F'/E, F'=(r+1)/2 - w/δ - L w^2/(2Δδ^2); cases (B),(C),(D) identical to k=7 (Phi~ = Phi^(3)).
k=9 is where b=3 gets extra singular orders (n≡5 mod 9 for k=9): different regime.

# b=3, k=9 — PROVED in outline 23 Dec (k9.py: char == conjecture n<3000, G3 n<150, theorem n<400)
H9 ~ Lemma tri with j=3 (H3, W3): n=3p,3p+1: ∝ D3_p^2 (h3 + 1.5 s3 T3) ; n=3p+2: ∝ T3_{p+1} G3_p^2.
G3_{3q}=±G1_q D1_q^2, G3_{3q+1}=0, G3_{3q+2}=±G1_q D1_{q+1}^2.
det H9_n≠0 iff: n=3p,3p+1: D meets [p-1,p+3];  n=3p+2: p≢1 (mod 3) and floor(p/3) in D∪(D-1).
Combinatorics (equivalence with conjecture): r<2 case via Lemma intervals at (m,k)=(p+1,2) then lift to G_{l'+1};
 n=9q+5 in G_2 ([5,5]); p≡0,2, q,q+1∉D: q mod 3^l in [3^{l-1}, 2*3^{l-1}-2] => n,n+9 in G_{l+2}.
## Universal invariants (pos.py): b=3,4,5, k<=30/25, n<90/70/60: theta^(k)_n>0 whenever T^(k)_n≠0; sigma^(t) in [0,1], D^(t)=0 => S^(t)=0.
 Key observation: P/Phi in each reduction = theta^(k) of the order being treated (as in Lemma hat2). General induction on k should target "T≠0 => theta>0".
