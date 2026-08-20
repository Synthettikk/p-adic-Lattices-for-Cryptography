from sage.all import *
from norms_over_Qp import Norm


def LVP_with_ortho_base(N, E, lattice):
    """
    Inputs:
        E : list [e1,...,en] of an N-orthogonal basis of V
        lattice : list [alpha1,...,alpham], each alpha_i being a vector
            expressed in the basis E (matrix of a_ij / basis of the lattice L)

    Output:
        v : the (second) longest vector in L
    """
    E = list(E)
    lattice = list(lattice)
    m = len(lattice)
    n = len(E)
    i = 0

    while i < m:
        # reorders alpha_i,...,alpha_m so that N(alpha_i) is maximal
        jmax = max(range(i, m), key=lambda k: N(lattice[k]))
        if jmax != i:
            lattice[i], lattice[jmax] = lattice[jmax], lattice[i]

        if i > 0 and N(lattice[i-1]) > N(lattice[i]) : break

        # reorder e_i,...,e_n so that N(a_ii e_i) is maximal
        # here we take the index j that maximizes |a_ij|_p * N(e_j)
        jmax = max(range(i, m), key=lambda j: abs(lattice[i][j]) * N(E[j]))
        if jmax != i:
            E[i], E[jmax] = E[jmax], E[i]
            # we also permute the coordinates of all alpha_k
            for k in range(m):
                row = list(lattice[k])
                row[i], row[jmax] = row[jmax], row[i]
                lattice[k] = vector(lattice[k].parent(), row)

        pivot = lattice[i][i] # to do it properly, we should test that pivot is invertible
        for l in range(i + 1, m):
            coeff = lattice[l][i] / pivot
            lattice[l] = lattice[l] - coeff * lattice[i]

        i += 1

    return p * lattice[0] if N(p * lattice[0]) > N(lattice[i]) else lattice[i]


# Config 

p = 2
K = Qp(p, prec=10)
norm_infty = Norm([1, 1], matrix(K, [[1, 0], [0, 1]]), p)

# N-orthogonal basis of V
e1 = vector(K, [1, 0])
e2 = vector(K, [0, 1])
E = [e1, e2]

# basis of L
b1 = vector(K, [K(p) ** 2, 0])
b2 = vector(K, [1, K(p)])

A = [b1, b2] # matrix of a_ij

longest_vect = LVP_with_ortho_base(norm_infty.oracle, E, A)

print(f"p = {p}")
print(f"Orthogonal basis = {E}")
print(f"lattice = {A}")
print(f"longest vector = {longest_vect}")

