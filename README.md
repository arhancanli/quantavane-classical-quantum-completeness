# Classical and quantum completeness on closed manifolds: neither implies the other

**Arhan Canli** (Quantavane). Preprint, version 2.0, 26 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
Take a differential operator of degree 2 on a closed manifold that is formally self-adjoint, for example the wave operator of a Lorentzian metric. It has a classical side: the flow of its symbol, for a wave operator the geodesics. The flow may be complete or not. And it has a quantum side: the operator may have exactly one self-adjoint extension (it is then called essentially self-adjoint, or quantum complete) or many.

**Yves Colin de Verdière** and **Corentin Le Bihan** ([arXiv:2004.06937](https://arxiv.org/abs/2004.06937), Ann. Fac. Sci. Toulouse 31 (2022) 1287–1302, [doi:10.5802/afst.1719](https://doi.org/10.5802/afst.1719)) stated, as a possible answer, the conjecture that the two kinds of completeness are equivalent (Conjecture 1.2 in the journal, 1.1 in the arXiv version). They proved it for operators on the circle whose leading coefficient has only zeros of finite order, for operators of degree 1, and for generic and for conformally flat Lorentzian metrics on 2-tori. **Kouichi Taira** ([arXiv:2004.07547](https://arxiv.org/abs/2004.07547)) proved it for operators of real principal type on the circle.

## The result
In every dimension from three on neither property implies the other, already for wave operators of Lorentzian metrics. So the conjecture as printed is false in both directions from dimension three on. The theorems of Colin de Verdière and Le Bihan listed above are not touched.

**Essentially self-adjoint, but not complete**
- **Theorem 1.** A closed, locally homogeneous Lorentzian 4-manifold with incomplete lightlike, timelike and spacelike geodesics whose wave operator is essentially self-adjoint.
- **Theorem 2.** On a closed 3-manifold a family of Lorentzian metrics g_t. For every t a non-empty open set of geodesics is incomplete. For almost every t the wave operator is essentially self-adjoint.

**Complete, but not essentially self-adjoint**
- **Theorem 3.** The real-analytic Lorentzian metric

      g = ds² + dx₂² − 4 dx₁ dx₃ + sin⁴(πs) (dx₃ − s dx₂ + s² dx₁)²

  on the quotient of R⁴ by the translations of x by Z³ and by (x₁, x₂, x₃, s) → (x₁, x₂ + 2x₁, x₃ + x₂ + x₁, s + 1). All geodesics are complete, and both deficiency indices of the wave operator are infinite.
- **Theorem 4.** A smooth example of this kind in dimension 3.

**A sufficient condition**
- **Theorem 5.** Let the principal symbol p of a formally self-adjoint operator of order 2 satisfy dp ≠ 0 on its characteristic set. If some smooth positive function on the cotangent bundle without the zero section, homogeneous of degree 1, is constant along the flow on the characteristic set, then the operator is essentially self-adjoint, whatever its lower order terms are. This covers all closed Lorentzian manifolds with a timelike conformal Killing field. The paper also has three classes of metrics in which completeness does imply essential self-adjointness.

All examples are torus bundles over the circle. There the wave operator splits into Schrödinger operators on the line, one for each infinite orbit of lattice vectors. In Theorem 3 a particle needs a time of order 1/k to pass the k-th of infinitely many slow places, and the sum of these times is infinite. A wave needs only about k^(−4/3), and this sum is finite.

## What stays open
- Dimension 2 in general is not treated here, beyond the results of Colin de Verdière and Le Bihan.
- Generic metrics. The examples are special, and we do not know whether they survive a small change of the metric. The equivalence may be true for generic metrics.
- Which stronger condition should replace completeness. A uniform exponential bound on the flow is not enough (Theorem 3). Is a uniform bound for all times enough? The paper asks this as a question.
- Real-analytic examples of the second kind in dimension 3, and the exceptional parameters t in Theorem 2.

## Changes in version 2.0
Version 1.0, released earlier on the same day, contained Theorems 1 and 2 and left the direction "complete implies essentially self-adjoint" open. Theorems 3, 4 and 5 were added in version 2.0. Theorem 3 of version 1.0 (almost every geodesic complete, infinite deficiency indices) is now Proposition 10 for its part (a); its part (b) says less than the present Theorem 3 and was left out.

Closed Lorentzian manifolds contain closed timelike curves. The examples are not models of physical spacetimes.

## Whose ideas these are
- The question and the conjecture: Y. Colin de Verdière, C. Le Bihan.
- On the non-compact line the two properties are known not to be equivalent: see J. Rauch, M. Reed (1973) and M. Reed, B. Simon (1975, Section X.1). Theorem 2 uses reflection in a similar way on closed manifolds, and Theorems 3 and 4 use slow places that stop a particle but not a wave.
- Incomplete compact locally homogeneous Lorentzian manifolds: R. Hermann (1964), M. Guediri, J. Lafontaine (1995).
- The splitting on such torus bundles, for Riemannian metrics: A. V. Bolsinov, H. R. Dullin, A. P. Veselov ([math-ph/0503046](https://arxiv.org/abs/math-ph/0503046)).
- Commutator arguments as in the proof of Theorem 5: E. Nelson (1972). Completeness of compact Lorentzian manifolds with a timelike conformal Killing field: A. Romero, M. Sánchez (1995).

The search for earlier work was limited; Section 1.5 of the paper says what was looked at. We make no claim of priority.

## Programs
The proofs are by hand and do not use a computer. Two programs (Python 3.9 or newer, standard library only, less than two minutes each) check matrices and identities with exact integers and fractions and illustrate the estimates numerically:

    cd programs
    ./run_and_check.sh python3 examples.py
    ./run_and_check.sh python3 transfer.py

`examples.py` belongs to Theorems 1 and 2, `transfer.py` to Theorems 3 and 4.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
