Program for "Classical and quantum completeness are not equivalent on closed manifolds".

Python 3.9 or newer, standard library only. The proofs of the paper do not use it.
examples.py    Part 1, exact integers and fractions: characteristic polynomials, position of their roots, eigenvectors, the relation
               ((A^T)^k l).v = lambda^k (l.v) behind the splitting into modes, inverse metrics, the inequalities of Theorem 3(b).
               Part 2, floating point, an illustration and no proof: one mode and one lightlike geodesic of Theorem 1; norms of the
               transfer matrices of Theorem 3(b) and of Theorem 2 (here with the same Lambda on both sides of the zero; in
               the paper the two values differ by the fixed factor lambda). Two controls (a wrong eigenvector, a metric without zeros).
The program ends with the line "RESULT ALL CHECKS PASSED"; otherwise the line gives the number of failures and the exit code is 1.
run_and_check.sh is used by the workflow:   ./run_and_check.sh python3 examples.py
