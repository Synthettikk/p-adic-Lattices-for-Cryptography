from sage.all import *
from itertools import product
import time


def lvp_naive(alpha_list, j, p):
    """
    alpha_list : list of base vectors of the lattice
    j : parameter
    p : prime number
    
    Returns the j vectors with the largest p-adic absolute values
    """
    m = len(alpha_list)
    max_b = p ** (j - 1)
    
    S_j = {}
    abs_count = 0  # counter for number of times abs() was called
    
    # Iteration over all tuples (b_1, ..., b_m)
    for b_tuple in product(range(max_b), repeat=m):
        v = sum(b * alpha for b, alpha in zip(b_tuple, alpha_list)) # v = sum_{i = 1}^m b_i alpha_i
        abs_v = abs(v) # here abs is |.|_p
        abs_count += 1
        
        # adds v in S_j if there isn't already another vector with the same absolute value
        if abs_v not in S_j:
            S_j[abs_v] = v
    
    # Add p^(j-1) * alpha_1
    special_v = (p ** (j - 1)) * alpha_list[0]
    abs_special = abs(special_v)
    abs_count += 1
    if abs_special not in S_j:
        S_j[abs_special] = special_v
    
    # Sorts by absolute value descending: they are all different so we get the desired result
    sorted_pairs = sorted(S_j.items(), key=lambda x: x[0], reverse=True)
    
    return [v for _, v in sorted_pairs[:j]], abs_count


# ===== Concrete example =====
if __name__ == "__main__":
    p = 2
    precision = 10
    
    # Creates K = Q_2(cuberoot(2)) as an extension of Q_2 by X^3 - 2
    R = PolynomialRing(Qp(p, precision), 'X')
    X = R.gen()
    poly = X**3 - 2

    # K = Q[X] / (X^3 - 2)
    K = Qp(p, precision).extension(poly, names='cbrt2')
    cbrt2 = K.gen() # returns the generator used to generate K : cuberoot(2)

    # The generators of lattice L = L(1, cuberoot(2))
    alpha_1 = K(1) # the unit 1 of K
    alpha_2 = cbrt2  # cuberoot(2)

    
    print(f"Extension K = Q_{p}(cuberoot(2))")
    print(f"Lattice L = L(1, cuberoot(2))")
    print(f"m = 2, p = {p}, n = 3 (degree of the extension)")
    print()
    
    # Test with j = 3
    j = 3
    start = time.time() 
    result, nb_abs = lvp_naive([alpha_1, alpha_2], j=j, p=p)
    elapsed = time.time() - start # measures execution time

    
    print(f"Naive LVP result with j = {j}:")
    print(f"Number of calls to abs() : {nb_abs}")
    print(f"Execution time : {elapsed:.6f}s")

    for i, v in enumerate(result, 1):
        val = abs(v)
        print(f"v_{i} = {v}")
        print(f"lambda_{i} = |v_{i}|_p = {val}")
        print()


