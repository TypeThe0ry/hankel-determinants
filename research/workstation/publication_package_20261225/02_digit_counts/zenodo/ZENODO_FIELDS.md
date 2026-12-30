# Zenodo deposit: field by field

Fill the Zenodo 'New upload' form exactly as below. Stop before **Publish**.

| Zenodo field | Value |
|---|---|
| Files (upload) | `paper.pdf`<br>`supplement.zip` |
| Do you already have a DOI? | No → click **Get a DOI now!** (reserves a DOI; write it down for the cover letter) |
| Resource type | Publication / Preprint |
| Title | Hankel determinants of digit-counting sequences: a last-digit reduction and zero sets in every base |
| Publication date | today (Zenodo default) |
| Creators | Family name: Fu · Given name: Yutian · Affiliation: UWCSEA Dover, Singapore · ORCID: only if TT gives one · Role: (none / Author) |
| Description | the text in the block below (paste as plain text) |
| Licenses | Creative Commons Attribution 4.0 International (CC BY 4.0) (Zenodo default; keep it) |
| Keywords and subjects | Hankel determinant; digit counting; block-counting sequence; automatic sequence; MSC2020: Primary 11B85; Secondary 11A63, 11C20, 15A15 |
| Languages | English |
| Version | v1 |
| Publisher | Zenodo (default) |
| Related works | arXiv:2607.09376 (Sobolewski–Ulas) – relation: References<br>doi:10.5281/zenodo.25519836 (Schubr) – relation: References |
| Communities, Funding, Alternate identifiers, References | leave empty |
| Visibility / access | Public, files public |

## Description (paste this)

```
For a base $b\ge2$ and a digit $a\in\{1,\dots,b-1\}$ let $c(m)$ be the number of digits equal to $a$ in the base-$b$ expansion of $m$, and let $H_n=[c(i+j)]_{0\le i,j<n}$. We show that removing the last digit expresses $\det H_n$, together with the sum of the entries of its adjugate, through the corresponding quantities of order $\lceil n/b\rceil$ and four numbers attached to the Hankel matrices of the first differences of $c$ of orders $\lfloor n/b\rfloor$ and $\lfloor n/b\rfloor+1$; the same holds for these difference matrices themselves. The coefficients are polynomials, which come from the determinant of a matrix of fixed size, by a compression lemma for Kronecker products, and can be computed for every $b$ and $a$. For the digit $2$ in base $4$ the resulting rational recursions keep all relevant ratios in the interval $[-\frac14,\frac13]$, and we prove that $\det H_n\ne0$ for all $n\ge3$. The two ternary cases follow in a few lines. For the digits $a\ge3$ in bases $4$ and $5$ the matrices are singular for a set of orders of positive upper density, and we determine this set exactly in terms of the base-$b$ digits of $n-1$; for instance, for the digit $3$ in base $4$, $\det H_n=0$ exactly when $n-1$ is $0$, has leading digit $1$, or consists of a digit $2$ followed only by digits $1$ and $2$. For the largest digit $a=b-1$ we evaluate the coefficients by hand in every base and determine the zero set for every $b\ge4$: $\det H_n=0$ exactly when $n-1$ is $0$, has leading digit $1$, has a digit in $\{2,\dots,b-3\}$, or consists of a digit $b-2$ followed only by digits $1$ and $b-2$. The same method, with a circulant matrix that is quadratic in the cyclic shift, gives the zero set for the digit $a=b-2$ in every base $b\ge5$: $\det H_n=0$ exactly when $n-1$ is $0$, has leading digit in $\{1,\dots,b-4\}$, has a digit in $\{3,\dots,b-4\}$, or consists of a digit $b-3$ followed only by digits $2$ and $b-3$. For every digit $a$ and every base, $\det H_n=0$ whenever $n-1$ has leading digit in $\{1,\dots,a-2\}\cup\{a+2,\dots,b-3\}$ (the second part for $a\ge2$) or a digit in $\{a+2,\dots,b-a-3\}\cup\{b-a+1,\dots,a-2\}$; so the matrices are singular for almost all orders when $2a\le b-5$ or $2a\ge b+3$. These results answer instances of Problem 6.9 of Sobolewski and Ulas. Among the bases $b\le5$ this leaves only the digit $1$ in bases $4$ and $5$ and the digit $2$ in base $5$. We report the zero sets for $b\le9$ and $n\le200$, state a conjectural description for the digit $b-3$ of which we prove one half, and state conjectures for the digit $1$ in base $4$ and the digit $2$ in base $5$, verified with the recursions up to $n=10^6$ and $n=2\cdot10^5$; for the digit $1$ in base $4$ we prove that the singular orders $n\le X$ number $O(X/\sqrt{\log X})$, and for the digit $b-3$ in bases $6$ and $8$ that the conjectured description is correct up to $O(X/\sqrt{\log X})$ orders, by an anti-concentration argument. For the digit $1$ in base $5$ the singular orders up to $566$ are the $n$ with $2n-1$ a power of $5$, and we prove that all such $n$ are singular; but $\det H_{567}=0$ too, so these orders are not the whole zero set.

AI use: the statements, proofs, programs and text were produced by Claude models (Anthropic) through Claude Code under the direction of the author, and checked by further independent instances of the same model acting as referees; the paper has not been read by a human referee. The author is responsible for the content. Full statement in the section 'Use of AI tools' of the paper.
```

