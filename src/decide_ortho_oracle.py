from sage.all import*
from itertools import product, islice
from norms_over_Qp import Norm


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
    
    # Test floor & ceil
    for r in [floor(k), ceil(k)]:
        if abs(k - r) <= eps:
            return True, r
    
    return False, None


def is_commensurable(vect1, vect2, N):
    """Check whether vect1 and vect2 are commensurable with respect to the norm N"""
    return in_pZ(N(vect1) / N(vect2), p)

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


def is_ortho_oracle(B, N, p):
    classes = commensurabily_classes(B, N)
    N_calls = B.ncols() # includes calls in the class calculation

    for classe in classes:
        l = len(classe)
        if l <= 1: continue
        rho = N(classe[0])
        for i in range(l):
            for coeffs_after in product(range(p), repeat=l - i - 1):
                lambdas = [0] * i + [1] + list(coeffs_after)
                v = sum(lambdas[j] * classe[j] for j in range(l))
                N_calls += 1
                if N(v) < rho:
                    return False, N_calls
    
    return True, N_calls


# Config
p = 5
R = Qp(p, prec=40)
F_p = GF(p)

# norm from the example
N = Norm([float(pi), 2**(1/2), 1], [[1, 0, 0], [1, 1, 0], [1, 1, 1]], p)

# matrix B from the example
B = matrix(R, [
    [1, 1 + p**2, p**(-2)],
    [p**4, p**3, 1],
    [p**(-2) + p, p + p**2, 1]
])

print("B =")
print(B)
print()

result, Norm_calls = is_ortho_oracle(B, N.oracle, p)
print(f"\nColumns of B N-orthogonal? {result}")
print(f"Oracle calls : {Norm_calls}")

