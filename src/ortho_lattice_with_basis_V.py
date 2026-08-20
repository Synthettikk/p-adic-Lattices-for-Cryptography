from sage.all import *


def norm_infty(vect):
    """
    Infinity norm: returns the max of absolute values of the components of vect.
    """
    n = len(vect)
    norm = max(abs(vect[i]) for i in range(n))
    return norm

def valuation_infty(vect):
    """
    returns the min of valuations of coordinates of vect
    """
    return min(vect[i].valuation() for i in range(len(vect)))


def orthogonalize(E, A, N = norm_infty):
    """
    Inputs:
        E: list [e1,...,en] of an N-orthogonal basis of V
        A: list [alpha1,...,alpham], each alpha_i being a vector
            expressed in the basis E

    Output:
        list of beta_i, N-orthogonal basis of L
    """
    E = list(E)
    A = list(A)
    m = len(A)
    n = len(E)

    for i in range(m):
        # 1) reorder alpha_i,...,alpha_m so that N(alpha_i) is maximal
        jmax = max(range(i, m), key=lambda k: N(A[k]))
        if jmax != i:
            A[i], A[jmax] = A[jmax], A[i]

        # 2) reorder e_i,...,e_n so that N(a_ii e_i) is maximal
        # here we take the index j that maximizes |a_ij|_p * N(e_j)
        jmax = max(range(i, m), key=lambda j: abs(A[i][j]) * N(E[j]))
        if jmax != i:
            E[i], E[jmax] = E[jmax], E[i]
            # we also permute the coordinates of all alpha_k
            for k in range(m):
                row = list(A[k])
                row[i], row[jmax] = row[jmax], row[i]
                A[k] = vector(A[k].parent(), row)

        # 3) elimination
        pivot = A[i][i]
        for l in range(i + 1, m):
            coeff = A[l][i] / pivot
            A[l] = A[l] - coeff * A[i]

    return A


p = 2
K = Qp(p, prec=10)

# N-orthogonal basis of V
e1 = vector(K, [1, 0])
e2 = vector(K, [0, 1])
E = [e1, e2]

# basis of L
b1 = vector(K, [1, K(p) ** 4])
b2 = vector(K, [1 + K(p) ** 2, K(p) ** 3])

A = [b1, b2]

B_orth = orthogonalize(E, A)

for v in B_orth:
    print(v)


