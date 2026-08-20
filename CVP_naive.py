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
        v = sum(b * alpha for b, alpha in zip(b_tuple, alpha_list))
        abs_v = abs(v) # here abs is |.|_p
        abs_count += 1
        
        if abs_v not in S_j:
            S_j[abs_v] = v
    
    # Add p^(j-1) * alpha_1
    special_v = (p ** (j - 1)) * alpha_list[0]
    abs_special = abs(special_v)
    abs_count += 1
    if abs_special not in S_j:
        S_j[abs_special] = special_v
    
    # Sort by absolute value descending
    sorted_pairs = sorted(S_j.items(), key=lambda x: x[0], reverse=True)
    
    return [v for _, v in sorted_pairs[:j]], abs_count


def cvp_naive(alpha_list, t, p, max_j=10):
    """
    Naive CVP algorithm on p-adic lattices
    
    alpha_list : list of base vectors of lattice L
    t : target vector in K - L
    p : prime number
    max_j : limit on j to avoid combinatorial explosion
    
    Returns : (s, mu_list, vector_list, abs_count, case_msg)
      s : number of solutions
      mu_list : list of mu_1, mu_2, ..., mu_s (distances)
      vector_list : list of vectors v_1, v_2, ..., v_s
      abs_count : total number of calls to abs()
      case_msg : description of case treated
    """
    
    m = len(alpha_list)
    abs_count = 0
    r = abs(t)
    abs_count += 1
    
    # ===== CASE 1: |t|_p > lambda_1 =====
    lambda_1 = max(abs(alpha) for alpha in alpha_list)
    abs_count += m
    
    if r > lambda_1:
        return 1, [r], [0], abs_count, "Case 1: |t|_p > lambda_1"
    
    # ===== CASE 2 and 3: |t|_p <= lambda_1 =====
    # Find j_0 such that lambda_{j_0+1} < r <= lambda_{j_0}
    # Note, the j_0 mathematical corresponds to j_0 + 1 python
    j_0 = None
    lambda_list = [lambda_1]
    # remark on easy FVP to give v_1 :
    if r == lambda_1:
        vector_list_lambda = [0]
    else:
        vector_list_lambda = [alpha_list[0]]
        
    
    for j in range(2, max_j):
        vecs_j, lvp_count = lvp_naive(alpha_list, j, p)
        abs_count += lvp_count
        
        if vecs_j:
            lambda_j = abs(vecs_j[j-1])
            abs_count += 1
            lambda_list.append(lambda_j)
            vector_list_lambda.append(vecs_j[j-1])
            
            # Check if we found j_0
            if j_0 is None and j >= 2:
                if lambda_list[j - 1] <= r < lambda_list[j - 2]:
                    j_0 = j - 2
                    break
        else:
            break
    
    if j_0 is None:
        # Search if r = lambda_j for some j
        for j, lam in enumerate(lambda_list):
            if abs(r - lam) < 1e-15:  # p-adic equality
                j_0 = j
                break
    
    if j_0 is None:
        return None, [None], [None], abs_count, "Error: impossible to locate r, increase max_j"
    
    # ===== CASE 2: lambda_{j_0+1} < r < lambda_{j_0} =====
    if j_0 + 1 < len(lambda_list) and lambda_list[j_0 + 1] < r < lambda_list[j_0]:
        s = j_0 + 2
        mu_list = lambda_list[:j_0+1] + [r]
        vectors = vector_list_lambda[:j_0+1] + [0]  # vector 0 for the last distance
        return s, mu_list, vectors, abs_count, f"Case 2: lambda_{{{j_0+2}}} < r < lambda_{{{j_0+1}}}"
    
    # ===== CASE 3: |t|_p = lambda_{j_0} (exactly) =====
    if abs(r - lambda_list[j_0]) < 1e-15:
        return cvp_case3(alpha_list, t, lambda_list, vector_list_lambda, j_0, p, abs_count, max_j)
    
    return None, [None], [None], abs_count, "Error: case not identified, increase max_j"


def cvp_case3(alpha_list, t, lambda_list, vector_list_lambda, j_0, p, abs_count, max_j):
    """
    Case 3: |t|_p = lambda_{j_0} (exactly)
    Progressive enumeration with increase of J
    """
    
    m = len(alpha_list)
    J = j_0
    lambda_j0 = lambda_list[j_0]
    lambda_1 = lambda_list[0]
    
    for iteration in range(max_j):
        B_k = {}  # {dist: v}
        max_b = p ** J
        
        # Enumerate all Sigma b_i*alpha_i with 0 <= b_i <= p^J - 1
        for b_tuple in product(range(max_b), repeat=m):
            v = sum(b * alpha for b, alpha in zip(b_tuple, alpha_list))
            abs_v = abs(v)
            abs_count += 1
            
            # Keep only those with |v|_p = lambda_{j_0}
            if abs(abs_v - lambda_j0) < 1e-10:
                dist = abs(t - v)
                abs_count += 1
                
                # Store: one representation per distance
                if dist not in B_k:
                    B_k[dist] = v
        
        if not B_k:
            J += 1
            continue
        
        # Sort by distance descending
        sorted_B_k = sorted(B_k.items(), key=lambda x: x[0], reverse=True)
        
        eta_k = sorted_B_k[-1][0]  # minimum distance
        threshold = (p ** (-J)) * lambda_1
        
        if eta_k > threshold:
            # Found! Construction...
            mu_list = lambda_list[:j_0+1] + [dist for dist, _ in sorted_B_k]
            vectors = [v for v in vector_list_lambda[:j_0+1]] + [v for _, v in sorted_B_k]
            s = len(mu_list)
            
            msg = f"Case 3: |t|_p = lambda_{{{j_0+1}}} (found after {iteration+1} iteration(s))"
            return s, mu_list, vectors, abs_count, msg
        else:
            J += 1
    
    return None, None, None, abs_count, "Case 3: no convergence after max_j iterations"


# ============ USAGE EXAMPLE ============

if __name__ == "__main__":
    # Example 2 from paper: K = Q_2(a = cuberoot(2))
    p = 2
    K = Qp(p, prec=20)
    
    # Extension: K = Qp[x]/(x^3 - p)
    R = PolynomialRing(K, 'x')
    x = R.gen()
    K_ext = K.extension(x**3 - p, names='a')
    a = K_ext.gen()

    
    # Lattice: L = Zp + Zp*cuberoot(2)
    alpha_list = [K_ext(1), a]
    
    print("=" * 70)
    print("Example: K = Q_2(cuberoot(2)), a = cuberoot(2), L = Z_2 + Z_2*cuberoot(2)")
    print("=" * 70)
    
    # Test LVP: compute lambda_1, lambda_2, lambda_3, ...
    print("\n[LVP] Computation of lambda_j:")
    for j in range(1, 8):
        start = time.time()
        vecs, count = lvp_naive(alpha_list, j, p)
        elapsed = time.time() - start
        
        if vecs:
            print(f"  lambda_{j} = {abs(vecs[j-1]):.6f}  ({count} abs calls, {elapsed:.6f}s)")
        else:
            print(f"  lambda_{j} = ???")
    
    # Test CVP: find the closest vector
    print("\n[CVP] Search for closest vector:")
    t = 1 + a**2
    
    print(f"  Target vector: t = 1 + a^2")
    print(f"  |t|_p = {abs(t):.6f}")
    
    start = time.time()
    s, mu_list, vecs, count, msg = cvp_naive(alpha_list, t, p, max_j=8)
    elapsed = time.time() - start
    
    # Display results
    print(f"\n  {msg}")
    print(f"  s = {s}")
    print(f"  mu = {[float(mu) if mu is not None else 'None' for mu in mu_list]}")
    print(f"  v = {[vect if vect is not None else 'None' for vect in vecs]}")
    print(f"  ({count} abs calls, {elapsed:.6f}s)")

