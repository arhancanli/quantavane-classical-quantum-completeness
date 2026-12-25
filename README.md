# Classical and quantum completeness are not equivalent on closed manifolds

**Arhan Canli** (Quantavane). Preprint, version 1.0, 26 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
Take a differential operator of degree 2 on a closed manifold that is formally self-adjoint, for example the wave operator of a Lorentzian metric. It has a classical side: the flow of its symbol, for a wave operator the geodesics. The flow may be complete or not. And it has a quantum side: the operator may have exactly one self-adjoint extension (it is then called essentially self-adjoint, or quantum complete) or many.

**Yves Colin de Verdière** and **Corentin Le Bihan** ([arXiv:2004.06937](https://arxiv.org/abs/2004.06937), Ann. Fac. Sci. Toulouse 31 (2022) 1287–1302, [doi:10.5802/afst.1719](https://doi.org/10.5802/afst.1719)) stated, as a possible answer, the conjecture that the two kinds of completeness are equivalent (Conjecture 1.2 in the journal, 1.1 in the arXiv version). They proved it for operators on the circle whose leading coefficient has only zeros of finite order, for operators of degree 1, and for generic and for conformally flat Lorentzian metrics on 2-tori. **Kouichi Taira** ([arXiv:2004.07547](https://arxiv.org/abs/2004.07547)) proved it for operators of real principal type on the circle.

## The result
The conjecture as printed is false in every dimension from three on. The direction that fails is "essentially self-adjoint implies complete".

- **Theorem 1.** A closed, locally homogeneous Lorentzian 4-manifold with incomplete lightlike, timelike and spacelike geodesics whose wave operator is essentially self-adjoint.
- **Theorem 2.** On a closed 3-manifold a family of Lorentzian metrics g_t. For every t a non-empty open set of geodesics is incomplete. For almost every t the wave operator is essentially self-adjoint.
- **Theorem 3.** Closed Lorentzian manifolds of dimension 5 and 4 for which almost every geodesic is complete and both deficiency indices of the wave operator are infinite. In dimension 4 every geodesic with rational momentum along the torus fibres is complete too.

All examples are torus bundles over the circle. There the wave operator splits into Schrödinger operators on the line, one for each orbit of lattice vectors, while the geodesics may have any real momentum.

## What stays open
- Whether completeness of **every** orbit implies essential self-adjointness on closed manifolds. Nothing here speaks against it.
- Dimension 2, beyond the results of Colin de Verdière and Le Bihan.
- Generic metrics. The examples are special, and we do not know whether they survive a small change of the metric. The equivalence may well be true for generic metrics.
- The exceptional parameters t in Theorem 2.

Closed Lorentzian manifolds contain closed timelike curves. The examples are not models of physical spacetimes.

## Whose ideas these are
- The question and the conjecture: Y. Colin de Verdière, C. Le Bihan.
- On the non-compact line the two properties are known not to be equivalent: see J. Rauch, M. Reed (1973) and M. Reed, B. Simon (1975, Section X.1). Theorems 2 and 3 (dimension 4) use reflection and tunnelling in a similar way on closed manifolds.
- Incomplete compact locally homogeneous Lorentzian manifolds: R. Hermann (1964), M. Guediri, J. Lafontaine (1995).
- The splitting on such torus bundles, for Riemannian metrics: A. V. Bolsinov, H. R. Dullin, A. P. Veselov ([math-ph/0503046](https://arxiv.org/abs/math-ph/0503046)).

The search for earlier work was limited; Section 1.4 of the paper says what was looked at. We make no claim of priority.

## Program
The proofs are by hand and do not use a computer. `programs/examples.py` (Python 3.9 or newer, standard library only, less than two minutes) checks the matrices with exact integers and illustrates the estimates numerically:

    cd programs
    ./run_and_check.sh python3 examples.py

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the program, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
