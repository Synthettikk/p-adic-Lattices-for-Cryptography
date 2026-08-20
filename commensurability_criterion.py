from sage.all import *
from itertools import islice
from norms_over_Qp import Norm

def pretty_print(Classes):
    """Just to display Classes correctly"""
    print("Commensurability classes :")
    for i, classe in enumerate(Classes):
        print(f"\nClasse {i}:")
        for j, vect in enumerate(classe):
            print(f"  Vecteur {j}: {vect}")


def in_pZ(x, p, eps=1e-12):
    """
    Checks whether a real number x belongs to p^Z (integer powers of a prime p).

    Uses a logarithmic approach: checks whether log_p(x) is an integer within a
    numeric tolerance, using floor and ceil to avoid rounding errors.

    Parameters:
        x: positive real
            The number to test.
        p: prime number (integer ≥ 2)
            The base of the powers.
        eps: float, optional
            Numeric tolerance for determining whether log_p(x) is an integer (default 1e-12).

    Returns:
        (bool, int or None)
            - (True, r) if x = p^r for an integer r (up to eps)
            - (False, None) otherwise, or if x ≤ 0 or p is invalid
    """
    if x <= 0 or p <= 0 or p == 1:
        return False, None
    
    k = log(x, p) # pseudo-valuation
    
    # Test floor and ceil
    for r in [floor(k), ceil(k)]:
        if abs(k - r) <= eps:
            return True, r
    
    return False, None


def is_commensurable(vect1, vect2, N):
    """Check whether vect1 and vect2 are commensurable with respect to the norm N"""
    return in_pZ(N.oracle(vect1) / N.oracle(vect2), p)

def commensurabily_classes(B, N):
    """Takes as input a list B of vectors and a norm N,
    and returns the commensurability classes"""
    Classes = []
    remain = B.columns() # vectors in B are columns
    while len(remain) > 0:
        vect0 = remain[0]
        classe = [vect0]
        new_remain = []
        for vect in islice(remain, 1, None): #`is slice` creates an iterable without making a copy
            commensurable, valuation = is_commensurable(vect, vect0, N)
            if commensurable:
                vect_prime = R(p)**(valuation) * vect
                classe.append(vect_prime)
            else: 
                new_remain.append(vect)
        Classes.append(classe)
        remain = new_remain
    return Classes

def get_M_barre(Bloc, N):
    """
    Takes as input a block of vectors, all of the same norm,
    and returns the matrix M_barre containing the most significant digits of the dominant rows
    """
    M_barre = []
    l = len(Bloc) # vectors/columns number
    if l < 2 : return M_barre # need >= 2 vectors 
    rho = N.oracle(Bloc[0]) # all vectors are supposed to have same norm
    for r in range(N.n):
        flag, d_r = in_pZ(rho / N.c[r], p)
        if not flag:
            continue 
        #else 
        line = [0] * l
        for j in range(l):
            Lr_bj = N.L(Bloc[j], r)
            if(Lr_bj.valuation() <= -d_r):
                line[j] = Lr_bj.expansion()[0] # get first digit
        M_barre.append(line)
    return matrix(F_p, M_barre)


def is_orthogonal(B, N):
    """
    Takes as input a list B of vectors and a norm N,
    and returns true if the family is N-orthogonal, else false
    """
    Classes = commensurabily_classes(B, N)
    pretty_print(Classes)
    print(f"Commensurability classes : \n{Classes}") # for demo
    if len(Classes) == B.ncols() : return True 

    for classe in Classes:
        if len(classe) <= 1: continue 
        M_barre = get_M_barre(classe, N)
        print(f"\nM_barre = {M_barre}") # for demo
        if M_barre.ncols() > M_barre.nrows(): return False 
        if M_barre.nullity() != 0 : return False # .nullity() = dim kernel
    return True


# Config
p = 5
R = Qp(p, prec=40)
F_p = GF(p)

# norm
N = Norm([float(pi), 2**(1/2), 1], [[1, 0, 0], [1, 1, 0], [1, 1, 1]], p)

# matrix B
B = matrix(R, [
    [1, 1 + p**2, p**(-2)],
    [p**4, p**3, 1],
    [p**(-2) + p, p + p**2, 1]
])

print("B =")
print(B)
print()

result = is_orthogonal(B, N)
print(f"\nColumns in B N-orthogonals ? {result}")
