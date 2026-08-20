from sage.all import *
from norms_over_Qp import Norm


def CVP_with_ortho_base(N, E, lattice, t):
    """
    Inputs:
        E: list [e1,...,en] of an N-orthogonal basis for V
        lattice: list [alpha1,...,alpham], where each alpha_i is a vector
            expressed in the E basis (matrix of a_ij / lattice basis L)
        t: the target vector expressed in the E basis (target)

    Output:
        v: the vector in L closest to t
    """
    E = list(E)
    lattice = list(lattice)
    m = len(lattice)
    n = len(E)

    v, s = 0, t
    for i in range(m):
        # Reorder alpha_i, ..., alpha_m so that N(alpha_i) is max
        jmax = max(range(i, m), key=lambda k: N(lattice[k]))
        if jmax != i:
            lattice[i], lattice[jmax] = lattice[jmax], lattice[i]

        if N(s) > N(lattice[i]) : break

        # Reorder e_i, ..., e_n so that N(a_ii e_i) is max
        # Here, we choose the index j that maximizes |a_ij|_p * N(e_j)
        jmax = max(range(i, m), key=lambda j: abs(lattice[i][j]) * N(E[j]))
        if jmax != i:
            E[i], E[jmax] = E[jmax], E[i]
            # also swap the coordinates of all the alpha_k values
            for k in range(m):
                row = list(lattice[k])
                row[i], row[jmax] = row[jmax], row[i]
                lattice[k] = vector(lattice[k].parent(), row)

        pivot = lattice[i][i] # should check if pivot is inv for safety
        s, v = s - (s[i] / pivot) * lattice[i], v + (s[i] / pivot) * lattice[i] 

        if s == 0: break 

        for l in range(i + 1, m):
            coeff = lattice[l][i] / pivot
            lattice[l] = lattice[l] - coeff * lattice[i]

    return v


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

t = vector(K, [K(1), K(0)]) # (1, 0) isnt in the lattice

closest_vect = CVP_with_ortho_base(norm_infty.oracle, E, A, t)

print(f"p = {p}")
print(f"ortho basis = {E}")
print(f"lattice = {A}")
print(f"t = {t}")
print(f"closest vector = {closest_vect}") 
