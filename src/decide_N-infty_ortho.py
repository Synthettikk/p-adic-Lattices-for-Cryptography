from sage.all import *
from itertools import combinations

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

def normalize(B):
    """
    Takes as input a matrix B of M_{n, m}(Q_p), finds a diagonal matrix 
    T of M_{m, m}(Z_p) such that the vectors of C := B T have norm 1.
    Returns: C, T
    """
    n, m = B.nrows(), B.ncols()
    T_diag = []
    C_cols = []

    for j in range(m):
        col_j = B.column(j)
        # retrieves the minimal valuation in the column
        min_val = valuation_infty(col_j)
        # constructs t_j such that t_j >= 0 and to compensate all 
        # negative valuations of col_j of B
        t_j = R(p ** (-min_val))
        T_diag.append(t_j)
        C_cols.append([col_j[i] * t_j for i in range(n)])
        # (it would be better to work only on valuations)

    C = matrix(R, [[C_cols[j][i] for j in range(m)] for i in range(n)])
    T = matrix(R, m, m, {(i, i): T_diag[i] for i in range(m)})

    return C, T

def test_N_ortho_mineur(B):
    """
    Tests the N_infty-orthogonality of a matrix of p-adic vectors.
    
    Args:
        B: matrix whose COLUMNS are the vectors b_i

    Goes through valuations (integers) to avoid potential rounding errors
    related to the computation of p-adic norms (reals)
    
    Returns:
        True if N_infty-orthogonal, False otherwise
    """
    B = matrix(B)
    m = B.ncols()  # number of vectors (columns)
    n = B.nrows()  # size of each vector
    
    # Computation of the sum of valuations of vect
    sum_vp_bj = sum(valuation_infty(vect) for vect in B.columns())
    
    print(f"Sum of v_p of b_j : {sum_vp_bj}")
    
    # For each combination of m rows
    for I in combinations(range(n), m):
        sous_matrice = B[list(I), :]
        vp_delta = (sous_matrice.determinant()).valuation()
        
        print(f"Rows {I}: vp_delta = {vp_delta}")
        
        if vp_delta == sum_vp_bj:
            return True
    
    return False


def test_N_ortho_C_barre(B):
    """
    Tests the N_infty-orthogonality of a matrix of p-adic vectors.
    
    Args:
        B: matrix whose COLUMNS are the vectors b_i
    
    Returns:
        True if N_infty-orthogonal, False otherwise
    """
    B = matrix(B)
    m = B.ncols()  # number of vectors (columns)
    n = B.nrows()  # size of each vector

    C, _ = normalize(B)
    C_barre = C.change_ring(GF(p)) # reduces mod p by sending into F_p

    rk_C_barre = C_barre.rank()
    print(f"Rank of C_barre = {rk_C_barre}")

    return rk_C_barre == min(m, n)




# Config
p = 3
R = Qp(p, prec=20)
O_R = Zp(p, prec=20)

B = matrix(R, [
    [1, p**2],
    [p**2, p]
])

print("B =")
print(B)
print()

b1 = B.column(0)
b2 = B.column(1)
print(f"b1 = {b1}, N(b1) = {norm_infty(b1)}")
print(f"b2 = {b2}, N(b2) = {norm_infty(b2)}")
print()

# Détails 
C, T = normalize(B)
print(f"\nDetails:\nC = \n{C}\nT = \n{T}")

test_N_ortho_C_barre(B)
result = test_N_ortho_mineur(B)
print(f"N-ortho? : {result}")
