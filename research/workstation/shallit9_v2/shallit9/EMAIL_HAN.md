# 给 Guo-Niu Han 的邮件草稿

Guo-Niu Han 是法国斯特拉斯堡大学（IRMA）的数学家，"Hankel 连分式"和"自动序列 Hankel 行列式"这条研究线的主要作者。邮箱在他的个人主页上。

发之前请确认：(1) 已经把成果挂成预印本，邮件里附上链接；(2) 文中"讨论串报告"的结论已经复核过（见 `STATUS.md`），否则把对应句子删掉或改成 "we believe"。

---

**Subject:** Shallit's Open Problem 9 (Hankel determinants of a 4-letter morphic sequence): partial results and a question

Dear Professor Han,

I am a student working on an open problem posed by Jeffrey Shallit (BCTCS 2014, Open Problem 9): does the fixed point of the morphism 1→12, 2→23, 3→14, 4→32, read as an integer sequence 1223231423141232…, have all of its shifted Hankel determinants nonzero?

Your work on Hankel continued fractions and on the automaticity of Hankel determinants is the closest literature I know of, so I would be very grateful for your view on which direction looks most promising.

What we have so far (preprint: [link]):
- All shifted Hankel determinants H_n(k) are nonzero for n ≤ 1000 and k ≤ 2000, and in a larger computation up to n ≤ 131072.
- The sequence has no repetitions of exponent greater than 2.
- For every j, the windows of order n = 2^j starting at k = 2^j and k = 2^j + 1 give nonzero determinants (proved for all j).
- A few strongly periodic window families (periods 2^j, 3·2^j, 5·2^j, 7·2^j) have circulant-like determinants that factor through cyclotomic polynomials.
- Every small prime p has many zeros of H_n(k) mod p, so an Apwenian-type argument modulo a single prime cannot work. However, the 2-adic valuations stay small (mostly ≤ 18 for n ≤ 256) except for symmetric spikes near n = 2^j on exactly those periodic windows, and the 3-adic valuations stay ≤ 12 for n ≤ 128.

The obstacle is the large majority of windows, which have no periodic structure. My question: do you think a p-adic version of the number-wall / Hankel continued fraction method, or an approach through the 2-Mahler functional equation of the generating function, is a realistic route? Or is there another tool you would try first?

Thank you very much for your time.

Best regards,
[Name]
[Affiliation]
