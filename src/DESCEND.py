from sage.all import *
from norms_over_Qp import Norm
from itertools import product, islice



def in_pZ(x, p, eps=1e-12):
    """
    Checks whether a real number x belongs to p^Z (integer powers of a prime p).

    Uses a logarithmic approach: checks whether log_p(x) is an integer within a
    numeric tolerance, using floor and ceil to avoid rounding errors.

    Parameters:
        x: positive real
            The number to test.
        p: prime number (integer >= 2)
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
    """Test if vect1 and vect2 are commensurables for N"""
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
        for vect in islice(remain, 1, None): #is slice creates an iterable without making a copy 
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


def CVP(N, t, W, p, norms_W = None):
    """
        p adic closest vector by descend
        
        Args:
            N: norm (oracle)
            t: target vector 
            W: list subspace Vect(e_1, ..., e_k-1)
            p: prime
            norms_W: (optionnal) list of W vector norms for opti
        
        Returns:
            x: orthogonal projection of t 
            gamma: norm of x
        """
    x = t 
    gamma = N(x)

    # if we dont have it, compute 
    if norms_W is None:
        norms_W = [N(e) for e in W]

    while True:
        J = []
        K = [] # for the k_j

        # get J 
        for j in range(len(W)):
            is_com, k_j = in_pZ(norms_W[j] / gamma, p)
            if is_com: 
                J.append(j)
                K.append(k_j) # K[idx] will correspond to J[idx] 

        found = False # better approx

        if not J: break # nothing to search 

        # else
        betas = product(range(p), repeat=len(J))
        next(betas) # discard (0, ..., 0)

        for beta in betas:
            y = x - sum(R(beta[idx]) * R(p**K[idx]) * W[j] for idx, j in enumerate(J))
            N_y = N(y)
            if(N_y < gamma):
                x = y 
                gamma = N_y 
                found = True # better approx
                break

        # if no better approx, then x is opti
        if not found: break  

    return x, gamma


def DESCEND(N, B, p):
    """
        p-adic orthogonalisation with oracle
        
        Args:
            N: norm (oracle)
            B: base ; vectors list 
            p: prime
        
        Returns:
            E: orthogonal base [e_1, ..., e_n]
            gammas: [N(e_1), ..., N(e_n)]
        """
    n = B.ncols()
    E = [B.column(0)]
    gammas = [N(B.column(0))]

    # Tip: Keep a list of the initial vectors that haven't been processed yet
    # This replaces the complex mathematical condition “b_j \notin W”
    B_avail = [B.column(i) for i in range(1, n)]

    for _ in range(1, n):

        # 1. takes smallest avail vector (argmin)
        t = min(B_avail, key=lambda b: N(b))
        B_avail.remove(t) 

        # 2. ortho via CVP 
        x, gamma = CVP(N, t, E, p, norms_W=gammas)

        # 3. add to the ortho base 
        E.append(x)
        gammas.append(gamma)

    return E, gammas



# Config
p = 5
R = Qp(p, prec=10)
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
print("is not N-orthogonal, let's orthogonalize it : ")

result_base, gammas = DESCEND(N.oracle, B, p)
result_base_matrix = matrix(R, result_base).T

print("\nNew base :")
print(result_base)
print("\nGammas :")
print(gammas)

# Certification 
print(f"\nIs new base N-ortho ? : {is_ortho_oracle(result_base_matrix, N.oracle, p)[0]}")
