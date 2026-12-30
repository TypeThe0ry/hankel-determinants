# Zenodo deposit: field by field

Fill the Zenodo 'New upload' form exactly as below. Stop before **Publish**.

| Zenodo field | Value |
|---|---|
| Files (upload) | `paper.pdf`<br>`supplement.zip` |
| Do you already have a DOI? | No → click **Get a DOI now!** (reserves a DOI; write it down for the cover letter) |
| Resource type | Publication / Preprint |
| Title | Linear rank bounds for the shifted Hankel matrices of Shallit's four-letter morphic word |
| Publication date | today (Zenodo default) |
| Creators | Family name: Fu · Given name: Yutian · Affiliation: UWCSEA Dover, Singapore · ORCID: only if TT gives one · Role: (none / Author) |
| Description | the text in the block below (paste as plain text) |
| Licenses | Creative Commons Attribution 4.0 International (CC BY 4.0) (Zenodo default; keep it) |
| Keywords and subjects | Hankel determinant; morphic word; automatic sequence; rank; Shallit problem; morphic word; MSC2020: Primary 11B85; Secondary 15B05, 68R15 |
| Languages | English |
| Version | v1 |
| Publisher | Zenodo (default) |
| Communities, Funding, Alternate identifiers, References | leave empty |
| Visibility / access | Public, files public |

## Description (paste this)

```
Let $a=1223231423141232\cdots$ be the fixed point of the morphism $1\mapsto12$, $2\mapsto23$, $3\mapsto14$, $4\mapsto32$, and let $K_n(k)=(a_{k+i+j})_{0\le i,j<n}$. Shallit asked in 2014 whether $\det K_n(k)\ne0$ for all $n\ge1$ and $k\ge0$. This question remains open, and this note does not answer it. We prove, with computer assistance, that for every $k$ the matrix $K_n(k)$ is nonsingular for $n\le131072$, has rank at least $0.6143\,n$ for all $n$, and has rank at least $0.9748\,n$ for $n\ge2^{48}$. For each fixed $k$, consecutive orders $r<R$ with nonzero determinant therefore satisfy $R\le2.1834\,r+1$, and $R\le1.0518\,r+O(1)$ as $r\to\infty$. Likewise, for each order $n$ a run of consecutive shifts $k$ with zero determinant has length at most $1.1834\,n+1$, and at most $0.0518\,n+O(1)$ for large $n$. The method compresses the Hankel form by tile polynomials of the morphism. We show that it is invariant under adding a constant to the sequence, so by itself it cannot give more than corank at most one; the remaining question is exactly whether a certain rational number attached to each window is zero.
```

