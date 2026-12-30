[RB仙人❤]

Current: Shallit's four-letter Hankel problem / literature reviewed and computational tests completed / dyadic diagonal nonvanishing proved.

The main results are:

- **The quadratic continued-fraction route fails for our parity series.** Its algebraic degree over \(\mathbb F_2(x)\) is exactly eight. I obtained a finite rank certificate establishing this.
- **The standard period-doubling block factorization fails in general, but a related cyclotomic factorization succeeds when \(n=k=2^j\).** This gives a proof of nonvanishing for that entire infinite subfamily and an exact valuation formula.
- All **393,216** determinants with \(1\le n\le192\) and \(0\le k\le2047\) are nonzero modulo \(1,000,000,007\).
- The tests used single-threaded programs. The mod-4 sweep took approximately 40 seconds, and the continued-fraction and algebraic tests took a few seconds.

## 1. Literature verification

Both requested arXiv identifiers are genuine.

| Paper | Identifier | Verified result |
|---|---|---|
| Bugeaud–Han, Thue–Morse combinatorial proof | 1406.1587 | Nonvanishing through permutation-count parity |
| Han, *Hankel Determinant Calculus for the Thue-Morse and related sequences* | 1406.1586 | Modular reduction and Jacobi continued fractions |
| Fokkink–Kraaikamp–Shallit | 1511.06569 | Jacobsthal product formulas and determinant recursions |
| Guo–Wu–Wen, regular paperfolding | 1310.2138 | Period-10 Hankel determinants modulo 2 |
| Han, *Hankel continued fraction and its applications* | 1406.1593 | Periodic Hankel continued fractions for quadratic series over finite fields |
| Hu–Wei-Han | 1806.05864 | Automaticity of reduced Hankel determinants for a particular family |
| Sobolewski–Ulas | 2607.09376 | Weighted digit-sum determinant recursions and first-difference product formulas |

Sobolewski–Ulas was submitted on **July 10, 2026**, under the title *Hankel determinants of weighted binary sums of digits*. I located its full 37-page text. Hu–Wei-Han's revised version dates from August 18, 2018. ([arxiv.org](https://arxiv.org/abs/2607.09376))

There is a scope distinction worth preserving. The paperfolding and Rudin–Shapiro results include periodic sequences of determinant residues containing zeros. The weighted digit-sum paper also proves vanishing in certain parameter families. Their algebraic machinery is relevant to our problem, but universal nonvanishing requires additional ingredients. ([arxiv.org](https://arxiv.org/pdf/1406.1593))

## 2. Proof skeletons and transfer tests

Write \(A(x)=\sum_{i\ge0}a_ix^i\), and let \(P(x)=A(x)\bmod2\).

### 2.1 Bugeaud–Han: Thue–Morse combinatorial proof

For the signed Thue–Morse sequence \(t_i\), define

\[
d_i=\frac{t_i-t_{i+1}}2.
\]

Its mod-2 support has an explicit description:

\[
d_i\equiv1\pmod2
\quad\Longleftrightarrow\quad
v_2(i+1)\equiv0\pmod2.
\]

Subtracting consecutive columns gives

\[
\frac{H_n(t)}{2^{n-1}}
\equiv
\det
\begin{pmatrix}
d_0&d_1&\cdots&1\\
d_1&d_2&\cdots&1\\
\vdots&\vdots&&\vdots\\
d_{n-1}&d_n&\cdots&1
\end{pmatrix}
\pmod2.
\]

The Leibniz expansion reduces to counting permutations satisfying restrictions on \(i+\sigma(i)\). Bugeaud–Han establish odd parity using involutions and bijections on the sets determined by \(v_2(i+1)\).

The resulting invariant is

\[
\boxed{v_2(H_n(t))=n-1.}
\]

This is the mechanism behind their Theorem J and the concluding proof of Theorem APWW. ([arxiv.org](https://arxiv.org/pdf/1406.1587))

**Missing ingredient here:** a uniform column-difference normalization and a support set with the required valuation-based permutation bijections.

**Tests:**

\[
H_2(0)=-2,\qquad H_3(0)=3.
\]

The latter immediately rules out normalization by \(2^{n-1}\).

Even the unnormalized difference sequences exhibit singular Hankel matrices:

| Sequence | \(n\) | \(k\) | Window | Determinant |
|---|---:|---:|---|---:|
| \(a_{i+1}-a_i\) | 2 | 2 | \(1,-1,1\) | 0 |
| \(a_{i+2}-a_i\) | 2 | 1 | \(1,0,0\) | 0 |

**Verdict: DEAD for direct transfer.** A different permutation invariant that accounts for multiple coefficient parities remains possible.

### 2.2 Han: Jacobi continued fractions and modular lifting

For a Jacobi continued fraction

\[
F(x)=
\cfrac{v_0}{
1+u_1x-
\cfrac{v_1x^2}{
1+u_2x-\cdots}},
\]

the determinant identity is

\[
\boxed{
H_n(F)=v_0^n v_1^{n-1}\cdots v_{n-1}.
}
\]

Han uses the Thue–Morse generating function \(T(x)\) and a transformed series \(G(x)\) satisfying

\[
\frac1{T(x)}=1+x+2x^2G(x).
\]

A congruence modulo 4 permits \(G\bmod2\) to be replaced by a series with explicitly known unit J-fraction coefficients. This yields the normalized odd determinant theorem. ([arxiv.org](https://arxiv.org/pdf/1406.1586))

**Missing ingredient here:** a transformed rational or quadratic series whose J-fraction coefficients are all units after the relevant prime factors have been extracted.

For our sequence,

\[
A(x)^{-1}=1-2x+2x^2-3x^3+\cdots.
\]

The coefficient \(-3\) already defeats the corresponding first-layer division by 2.

The exact degree-eight obstruction in Section 3 also rules out a quadratic Möbius transform of the parity series.

**Verdict: DEAD for the simple quadratic-tail construction. ALIVE for more general 2-adic transformations.**

### 2.3 Fokkink–Kraaikamp–Shallit: period-doubling

Their proof uses dyadic block matrices associated with the substitution \(1\mapsto10,\ 0\mapsto11\).

With appropriately defined blocks \(B_j,C_j\),

\[
B_{j+1}=
\begin{pmatrix}B_j&C_j\\C_j&B_j\end{pmatrix}.
\]

The Hadamard transformation reduces this to \(B_j+C_j\) and \(B_j-C_j\). The resulting eigenvalues are Jacobsthal numbers, where

\[
J_r=\frac{2^r-(-1)^r}{3}.
\]

In particular, for \(j\ge2\),

\[
\boxed{
\Delta_d(2^j)=
-J_{j+1}\prod_{r=3}^{j}J_r^{2^{j-r}}.
}
\]

For general orders, their complementary blocks differ by a scalar multiple of the reversal matrix. Elimination therefore extracts explicit nonzero factors and reduces the dimension. ([arxiv.org](https://arxiv.org/pdf/1511.06569))

**Missing ingredient here:** scalar reversal-matrix differences between the dyadic blocks.

For our \(4\times4\) Hankel matrix,

\[
B-C=
\begin{pmatrix}
-1&-1\\
-1&0
\end{pmatrix},
\]

which has a nonzero entry outside the required anti-diagonal.

**Verdict: DEAD in its original form. ALIVE as a spectral factorization approach.**

The successful replacement for this invariant is given in Section 5.

### 2.4 Guo–Wu–Wen: paperfolding

The regular paperfolding sequence satisfies

\[
f_{4i}=1,\qquad f_{4i+2}=0,\qquad f_{2i+1}=f_i.
\]

The even-index portion of the Hankel matrix is consequently a checkerboard matrix of rank at most two.

After permuting rows and columns into even/odd order, the authors introduce nine determinant sequences

\[
a_n,b_n,c_n,d_n,e_n,g_n,h_n,x_n,y_n,
\]

including bordered Hankel minors. Their recurrences close under the transformations \(n\mapsto2n\) and \(n\mapsto2n+1\). Two representative identities are

\[
a_{2n}\equiv a_n+b_n,\qquad
a_{2n+1}\equiv g_n+h_n\pmod2.
\]

This gives the period-10 word

\[
(H_n\bmod2)_{n\ge0}
=(1,1,1,0,0,1,0,0,1,1)^*.
\]

The invariant is **closure under a fixed finite collection of bordered minors**, enabled by the bounded-rank checkerboard blocks. ([arxiv.org](https://arxiv.org/pdf/1310.2138))

**Missing ingredient here:** our parity sections are themselves nontrivial automatic sequences. They do not collapse into the alternating constant blocks used by paperfolding.

For example,

\[
p_0=1,\qquad p_4=0,
\]

already contradicting the required identity \(f_{4i}=1\).

The order-10 periodicity also fails for unshifted determinants:

\[
H_4(0)\equiv0,\qquad H_{14}(0)\equiv1\pmod2.
\]

**Verdict: DEAD for the existing nine-minor closure. ALIVE if a larger family of mixed-letter minors can be proved closed.**

### 2.5 Rudin–Shapiro: quadratic Hankel continued fractions

For the binary Rudin–Shapiro series \(R(x)\), Han uses the equation over \(\mathbb F_2\)

\[
\boxed{
x^3+(1+x)^4R+(1+x)^5R^2=0.
}
\]

Since the initial three coefficients vanish, the first three shifted series are \(R/x,\ R/x^2,\ R/x^3\). Each remains quadratic.

Han's Hankel continued-fraction algorithm gives periodic mod-2 determinant sequences for those shifts, with period 18. The invariant is the finite collection of quadratic equations visited under continued-fraction reduction.

The published result establishes nonzero determinant residues in specified classes. I did not locate a proof in these sources settling every order of the signed Rudin–Shapiro determinant problem. ([arxiv.org](https://arxiv.org/pdf/1406.1593))

**Missing ingredient here:** a quadratic equation and a finite orbit of transformed equations.

The algebraic-degree test below decisively excludes this for \(P(x)\). The degree-eight equation naturally belongs to a different class.

**Verdict: DEAD for quadratic reduction. Higher-degree continued-fraction methods remain open.**

### 2.6 Sobolewski–Ulas: weighted binary digit sums

For

\[
s_{\mathbf w}(m)=\sum_{r\ge0}w_r\epsilon_r(m),
\]

the first-difference sequence satisfies the exact carry identity

\[
s_{\mathbf w}(m+1)-s_{\mathbf w}(m)
=
w_\ell-\sum_{r<\ell}w_r,
\qquad \ell=v_2(m+1).
\]

The difference therefore depends solely on the carry length.

Their Proposition 3.1 establishes the block identity

\[
G_{\mathbf w}(2^kn)
=
J_n\otimes G_{\mathbf w}(2^k)
+
G_{\mathbf w'}(n)\otimes L_{2^k},
\]

with

\[
w'_r=w_{r+k}-2^rw_k.
\]

Here \(J_n\) is the all-ones matrix and \(L_{2^k}\) is a reversal matrix. Their power-of-two determinant formula is

\[
\boxed{
\mathcal G_{\mathbf w}(2^k)
=
\gamma(k)w_k
\prod_{r=1}^{k}
(w_k-2^rw_{k-r})^{2^{k-r}}.
}
\]

For the original digit sums, Proposition 4.1 and Theorem 4.2 derive a two-component recursion involving the Hankel determinant and a bordered first-difference determinant. ([arxiv.org](https://arxiv.org/html/2607.09376v1))

**Missing ingredient here:** digit-additivity, or equivalently a first difference governed entirely by carry length.

Our sequence violates this at the smallest carry length:

\[
\begin{aligned}
a_1-a_0&=1,\\
a_7-a_6&=3,
\end{aligned}
\qquad
v_2(1)=v_2(7)=0.
\]

The first-difference Hankel counterexample in Section 2.1 also confirms that a universal nonzero product formula of this type cannot transfer directly.

**Verdict: DEAD for scalar binary weights. ALIVE for generalized state-dependent block decompositions.**

### 2.7 Hu–Wei-Han: automaticity

Their Theorem 1.1 applies to sequences of the form

\[
f_{dn+i}=v_i f_n,\qquad v_i\in\{-1,1\}.
\]

They introduce six auxiliary sequences \(S=\{X,Y,Z,U,V,W\}\), with

\[
Z_n\equiv H_n(f)/2^{n-1}\pmod2.
\]

The critical closure property is

\[
\Lambda_i S\subseteq
\mathcal A(S\cup\sigma S),
\]

where \(\Lambda_i\) is a digit-section operator, \(\sigma\) is the shift, and \(\mathcal A\) denotes the algebra generated over \(\mathbb F_2\).

After including second shifts and products, this gives a finite-dimensional linear representation

\[
V(dn+i)=M_iV(n).
\]

Since the coefficient ring is finite, the kernel is finite, which proves automaticity. ([arxiv.org](https://arxiv.org/pdf/1806.05864))

**Missing ingredient here:** the digit-multiplicative sign relation and determinant normalization.

I enumerated all seven nonconstant binary recodings of the four letters, up to complementation. Their binary kernels have cardinalities

\[
13,\ 12,\ 13,\ 12,\ 12,\ 12,\ 12.
\]

Thus none belongs to the kernel-size-two family.

**Verdict: DEAD for direct application. Generalized finite-kernel closure remains a research question.**

---

## 3. New exact result: the parity series has degree eight

Let

\[
I_r(x)=\sum_{i\ge0}[a_i=r]x^i.
\]

All the following equations are over \(\mathbb F_2\).

The substitution gives

\[
\begin{aligned}
I_1&=I_1^2+I_3^2,\\
I_2&=I_2^2+x(I_1^2+I_4^2),\\
I_3&=I_4^2+xI_2^2,\\
I_4&=xI_3^2.
\end{aligned}
\]

Since \(P=I_1+I_3\),

\[
\boxed{
I_1=P^2,\qquad
I_3=P+P^2,\qquad
I_4=x(P^2+P^4).
}
\]

Together with

\[
I_1+I_2+I_3+I_4=\frac1{1+x},
\]

this yields the scalar equation

\[
\boxed{
P=
\frac{x}{1+x^2}
+(1+x)P^2
+x^2(1+x)(P^4+P^8).
}
\]

### 3.1 Degree certificate

Clearing denominators gives an annihilating polynomial of \(x\)-degree five and \(P\)-degree eight.

To test whether its factor containing \(P\) has smaller degree, I computed the rank of the 48 vectors

\[
x^iP^r\bmod x^{128},
\qquad 0\le i\le5,\quad 0\le r\le7.
\]

Observed result:

```text
P minimal polynomial has y-degree 8:
rank 48/48 mod x^128, x-degree <=5
```

By Gauss's lemma, any primitive minimal-polynomial factor of the annihilator would have \(x\)-degree at most five. A factor of \(P\)-degree below eight would contradict the full-rank certificate.

Consequently,

\[
\boxed{
[\mathbb F_2(x,P):\mathbb F_2(x)]=8.
}
\]

In particular, no invertible rational Möbius transform of \(P\) can have degree two.

### 3.2 Exact continued-fraction relation that survives

The identity \(I_1=P^2\) gives a direct continued-fraction relation. Set

\[
P(t^{-1})=[c_0(t);c_1(t),c_2(t),\ldots].
\]

Frobenius commutes with the continued-fraction operations, so

\[
\boxed{
I_1(t^{-1})
=
[c_0(t)^2;c_1(t)^2,c_2(t)^2,\ldots].
}
\]

I verified 1,621 corresponding partial quotients computationally. Their degrees double exactly.

This explains the large quotient degrees of \(I_1\) using those of \(P\).

For each of Thue–Morse, period-doubling, paperfolding and Rudin–Shapiro, I also tested relations

\[
u(x)+v(x)P+w(x)B+z(x)PB=0
\]

with polynomial coefficients of degrees at most 32. All four truncated coefficient matrices had full rank \(132/132\).

### 3.3 Continued-fraction gaps and mod-2 corank

The Laurent series used for Hankel ranks was

\[
L(t)=t^{-1}P(t^{-1}).
\]

I computed certified partial quotients from \(2^{18}\) coefficients. Some of the larger gaps were then independently checked by binary matrix elimination.

| Prior convergent denominator degree \(d\) | Next quotient degree \(g\) | Hankel order tested | Exact mod-2 corank |
|---:|---:|---:|---:|
| 14 | 11 | 19 | 5 |
| 66 | 15 | 73 | 7 |
| 1028 | 31 | 1043 | 15 |
| 2102 | 39 | 2121 | 19 |

These satisfy

\[
\operatorname{corank}_{\mathbb F_2}H_{d+\lfloor g/2\rfloor}
=\lfloor g/2\rfloor.
\]

It follows, for example, that

\[
2^{19}\mid H_{2121}(0).
\]

This is consistent with your three-phase quotient-growth family. I did not independently derive its full symbolic \(T,q\)-parameterization.

**The surviving problem is to control the integer lifting of these large mod-2 nullspaces.**

---

## 4. Full mod-2 and mod-4 grid

I computed every determinant in the rectangle

\[
1\le n\le192,\qquad 0\le k\le2047.
\]

### 4.1 Distribution

| \(H_n(k)\bmod4\) | Count |
|---:|---:|
| 0 | 128,052 |
| 1 | 100,343 |
| 2 | 65,226 |
| 3 | 99,595 |
| **Total** | **393,216** |

The calculation was independently checked against exact Bareiss elimination at 1,020 points.

Examples:

\[
H_2(0)=-2,\qquad
H_{12}(0)=68804\equiv0\pmod4,
\]

and

\[
H_{12}(2)=17369\equiv1\pmod4.
\]

### 4.2 Testing binary-digit formulas

I tested three candidate structural simplifications.

| Candidate | Result | Counterexample or evidence |
|---|---|---|
| Short periodic determinant sequence at \(k=0\) | DEAD in tested range | No period \(\le64\) on the tested suffix, mod 2 or mod 4 |
| Separable formula \(H_n(k)\equiv F(n)G(k)\) | DEAD | \(H_1(0)H_2(2)-H_1(2)H_2(0)\equiv1\pmod2\) |
| Small two-dimensional binary kernel | DEAD for fewer than 1024 states | 1024 distinct sampled sections at depth five |

For the binary kernel test, the sections were

\[
D_{e,r,s}(n,k)=
H_{2^en+r}(2^ek+s)\bmod M.
\]

Using \(5\times8\) evaluation grids for \(M=2,4\), the numbers of distinct observed sections at depths \(e=0,\ldots,5\) were

\[
\boxed{1,\ 4,\ 16,\ 64,\ 256,\ 1024.}
\]

This is a rigorous lower bound on the kernel cardinality. A general finite-state formula remains possible.

### 4.3 Odd-prime check

Using the Desnanot–Jacobi identity,

\[
H_{n+1}(k)H_{n-1}(k+2)
=
H_n(k)H_n(k+2)-H_n(k+1)^2,
\]

I evaluated the same rectangle modulo \(1,000,000,007\).

```text
n_max = 192
k_max = 2047
prime = 1000000007
nonzero determinants = 393216
zero determinants = 0
```

The implementation includes direct modular elimination for cases where condensation encounters a zero denominator.

Thus every integer determinant in this rectangle is certified nonzero.

---

## 5. Successful route: dyadic diagonal nonvanishing

This is the most substantial positive result of the investigation.

### Theorem

For the given substitution,

\[
\boxed{H_{2^j}(2^j)\ne0\quad\text{for every }j\ge0.}
\]

Moreover,

\[
\boxed{
\operatorname{sgn}H_{2^j}(2^j)=
\begin{cases}
-1,&j=1,\\
+1,&j\ne1.
\end{cases}
}
\]

### 5.1 Reduction to a circulant determinant

Let \(N=2^j\) and

\[
w=\varphi^j(2).
\]

Because

\[
a_1=a_2=2,
\]

the two consecutive blocks of length \(N\) starting at \(N\) are both \(w\):

\[
a_N\cdots a_{3N-1}=ww.
\]

Therefore,

\[
H_N(N)=\det(w_{(i+j)\bmod N})_{0\le i,j<N}.
\]

Set

\[
W_j(x)=\sum_{r=0}^{N-1}w_rx^r.
\]

Reversing the column indices converts the matrix into a circulant, giving

\[
\boxed{
H_N(N)=
(-1)^{N(N-1)/2+N-1}
\prod_{\zeta^N=1}W_j(\zeta).
}
\]

The problem reduces to proving that \(W_j\) shares no root with \(x^N-1\).

### 5.2 Cyclotomic nonvanishing

For \(1\le r\le j\), put \(D=2^{r-1}\) and define

\[
b_i=
\sum_{\substack{0\le t<N\\t\equiv i\pmod{2D}}}w_t
-
\sum_{\substack{0\le t<N\\t\equiv i+D\pmod{2D}}}w_t,
\quad 0\le i<D.
\]

If \(\zeta\) is a primitive \(2^r\)-th root, then

\[
W_j(\zeta)=\sum_{i=0}^{D-1}b_i\zeta^i.
\]

Its minimal polynomial is \(x^D+1\), of degree \(D\). Hence \(W_j(\zeta)=0\) if and only if **every \(b_i\) is zero**.

We can exclude this using the substitution's letter-count vectors.

The count vector of \(\varphi^s(2)\) is

\[
c_s=
\begin{cases}
(0,1,0,0),&s=0,\\
(0,1,1,0),&s=1,\\
(1,1,1,1),&s=2,\\
2^{s-3}(2,3,2,1),&s\ge3.
\end{cases}
\]

The final identity follows by applying the substitution incidence matrix to \((2,3,2,1)\), which doubles it.

For each \(c_{j-r}\), one can find two length-\(r\) binary suffixes differing only in their first bit whose weighted letter sums are unequal. The differences are as follows, before the factor \(2^{s-3}\) when applicable.

| Count vector | \(r=1\) | \(r=2\) | \(r=3\) | \(r\ge4\) |
|---|---:|---:|---:|---:|
| \(c_0\) | -1 | 1 | 1 | 1 |
| \(c_1\) | -4 | -1 | 1 | 1 |
| \(c_2\) | -4 | -3 | -1 | -1 |
| \(c_3\) | -10 | -4 | -2 | 2 |

For the first three rows, use the suffixes

\[
0^r,\qquad 10^{r-1}.
\]

For the last row with \(r\ge2\), use

\[
010^{r-2},\qquad110^{r-2}.
\]

These identities follow directly from the two transition maps

\[
E=(1,2,1,3),\qquad O=(2,3,4,2),
\]

since \(E^2=E^3\). Thus the checks at large \(r\) stabilize exactly.

At least one \(b_i\) is nonzero for every cyclotomic factor. Also,

\[
W_j(1)>0.
\]

This proves nonvanishing.

### 5.3 Sign

All nonreal roots occur in conjugate pairs, whose products are positive. For \(j\ge2\), the prefactor in the circulant formula is negative, and

\[
W_j(-1)<0.
\]

The latter follows from the \(r=1\) column of the count-vector calculation above.

This establishes the sign formula for every \(j\).

### 5.4 Exact valuation formula

The same factorization yields an explicit formula for the valuation.

Define

\[
B_r(x)=\sum_{i=0}^{D-1}b_ix^i,
\qquad D=2^{r-1},
\]

and write

\[
B_r(1+y)=\sum_{h=0}^{D-1}\beta_{r,h}y^h.
\]

Since \(\zeta-1\) is a uniformizer in the corresponding 2-adic cyclotomic extension,

\[
v_2\left(\operatorname{Norm}(B_r(\zeta))\right)
=
\min_{\beta_{r,h}\ne0}
\left(Dv_2(\beta_{r,h})+h\right).
\]

The candidate valuations in this minimum are distinct modulo \(D\), so cancellation at the minimum is impossible.

Hence

\[
\boxed{
v_2(H_{2^j}(2^j))
=
v_2(W_j(1))
+
\sum_{r=1}^{j}
\min_{\beta_{r,h}\ne0}
\left(2^{r-1}v_2(\beta_{r,h})+h\right).
}
\]

This is an exact finite formula for every \(j\), involving only letter counts, binomial transforms and scalar valuations.

I verified it against exact determinant evaluations and independently computed cyclotomic norms.

| \(j\) | \(n=k\) | Sign | \(v_2(H_n(k))\) |
|---:|---:|:---:|---:|
| 0 | 1 | + | 1 |
| 1 | 2 | − | 0 |
| 2 | 4 | + | 4 |
| 3 | 8 | + | 5 |
| 4 | 16 | + | 6 |
| 5 | 32 | + | 19 |
| 6 | 64 | + | 34 |
| 7 | 128 | + | 63 |
| 8 | 256 | + | 128 |
| 9 | 512 | + | 251 |
| 10 | 1024 | + | 496 |

**Verdict: PROVED for the diagonal family.**

---

## 6. Other dyadic shifts \(n=2^j,\ k=2^m\)

For \(m\ge j+1\), the entire required Hankel window lies inside \(\varphi^m(2)\).

Because \(\varphi(2)\) begins with \(2\), these blocks are nested prefixes. Consequently,

\[
\boxed{
H_{2^j}(2^m)=H_{2^j}(2^{j+1})
\quad(m\ge j+1).
}
\]

This is an exact stabilization theorem.

The remaining stabilized sequence gave the following observations.

| \(j\) | \(m=j\), sign/valuation | \(m\ge j+1\), sign/valuation |
|---:|---|---|
| 0 | \(+,1\) | \(+,1\) |
| 1 | \(-,0\) | \(-,0\) |
| 2 | \(+,4\) | \(+,0\) |
| 3 | \(+,5\) | \(+,0\) |
| 4 | \(+,6\) | \(+,0\) |
| 5 | \(+,19\) | \(+,3\) |
| 6 | \(+,34\) | \(-,2\) |
| 7 | \(+,63\) | \(-,5\) |
| 8 | \(+,128\) | \(+,4\) |
| 9 | \(+,251\) | \(+,11\) |

I checked 110 dyadic parameter pairs by exact integer elimination. All were nonzero.

The sign and valuation of the stabilized family remain unexplained. Its finite data already exclude an always-positive sign and the simplest constant or linear valuation rules.

**Verdict: stabilization PROVED, universal nonvanishing of the stabilized sequence ALIVE.**

---

## 7. Research priorities after these tests

| Proof mechanism | Status |
|---|---|
| Uniform Thue–Morse valuation normalization | DEAD |
| Quadratic parity-series reduction | DEAD, degree-eight obstruction proved |
| Frobenius relation between letter-indicator continued fractions | PROVED |
| Period-doubling scalar reversal-block reduction | DEAD |
| Small paperfolding-style determinant kernel | DEAD for the tested small state spaces |
| Generalized Hu–Han closure of mixed minors | ALIVE |
| Weighted digit-additive decomposition | DEAD |
| State-dependent spectral decomposition | ALIVE |
| Cyclotomic nonvanishing for \(k=n=2^j\) | **PROVED** |
| Stabilization for \(m\ge j+1\) | **PROVED** |
| Nonvanishing of every \(H_n(k)\) | Unresolved by this investigation |

The most promising next mathematical step is extending the cyclotomic argument to matrices formed from mixed blocks

\[
\varphi^j(r)\varphi^j(s),\qquad r,s\in\{1,2,3,4\}.
\]

The diagonal argument succeeds because the two states coincide. Understanding how the spectral decomposition changes across unequal states is a concrete route toward the remaining dyadic families.

## 8. Reproducible artifacts

All test programs and results are inside `/data/scratch/s9codex_1206g`.

| Program | Purpose |
|---|---|
| [hankel_mod.cpp](/data/scratch/s9codex_1206g/hankel_mod.cpp) | Mod-4 determinant elimination |
| [hankel_tests.py](/data/scratch/s9codex_1206g/hankel_tests.py) | Continued fractions, binary kernels, exact dyadic determinants |
| [hankel_checks.py](/data/scratch/s9codex_1206g/hankel_checks.py) | Algebraic degree certificate, binary coranks, odd-prime sweep |
| [hankel_diagonal.py](/data/scratch/s9codex_1206g/hankel_diagonal.py) | Cyclotomic norms and exact valuation formula |

Results:

- [Continued-fraction and algebraic certificates](/data/scratch/s9codex_1206g/hankel_checks.log)
- [Modular grid analysis](/data/scratch/s9codex_1206g/hankel_grid.log)
- [Complete modular grid](/data/scratch/s9codex_1206g/hankel_mod.csv)
- [Exact dyadic determinants](/data/scratch/s9codex_1206g/dyadic_exact.csv)
- [Extended exact dyadic determinants](/data/scratch/s9codex_1206g/dyadic_extension.csv)
- [Cyclotomic valuation verification](/data/scratch/s9codex_1206g/hankel_diagonal.log)

The full all-\((n,k)\) result remains unproved here. The diagonal case now has an algebraic proof that can be developed independently of the computational search.
