Programs for "Classical and quantum completeness on closed manifolds: neither implies the other", version 2.0.

Python 3.9 or newer, standard library only. The proofs of the paper do not use them.
examples.py    Theorems 1 and 2, Proposition 10.
               Part 1, exact integers and fractions: characteristic polynomial, position of its roots, eigenvectors, the relation
               ((A^T)^k l).v = lambda^k (l.v) behind the splitting into modes, inverse metrics.
               Part 2, floating point, an illustration and no proof: one mode and one lightlike geodesic of Theorem 1; norms of the
               transfer matrices of Theorem 2 (here with the same Lambda on both sides of the zero; in the paper the two values
               differ by the fixed factor lambda). Two controls (a wrong eigenvector, a metric without zeros).
transfer.py    Theorems 3 and 4.
               Part 1, exact fractions and numbers a + b sqrt(3): the invariant forms and the dual metric of Theorem 3, the orbits
               (a+k^2,k,1), the matrix B of Lemma 14, the parity in Lemma 13, the odd integers and the matrix E of Section 6.
               Part 2, floating point, an illustration and no proof: the phases of Lemma 13; the transfer matrices of Lemma 14, whose
               distance from the limit falls like k^(-4/3); the size and the square integrals of solutions; the time of a geodesic
               near the k-th zero; the period matrix of Theorem 4, which approaches E. Controls: even a, where the solutions grow;
               zeros of one kind only (trace 2); a wrong phase (trace above 2).
Each program ends with the line "RESULT ALL CHECKS PASSED"; otherwise the line gives the number of failures and the exit code is 1.
run_and_check.sh is used by the workflow:   ./run_and_check.sh python3 examples.py   and   ./run_and_check.sh python3 transfer.py
