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

def normalize(B):
    """
    Takes as input a matrix B of M_{n, m}(Q_p), finds a diagonal matrix 
    T of M_{m, m}(Z_p) such that B T is in M_{n, m}(Z_p).
    Returns: C, T
    """
    n, m = B.nrows(), B.ncols()
    T_diag = []
    C_cols = []

    for j in range(m):
        col_j = B.column(j)
        # retrieves the minimal valuation in the column
        min_val = min(col_j[i].valuation() for i in range(n))
        # constructs t_i such that t_i >= 0 and to compensate all 
        # negative valuations of col_i of B
        t_j = R(p ** max(-min_val, 0))
        T_diag.append(t_j)
        C_cols.append([col_j[i] * t_j for i in range(n)])

    C = matrix(R, [[C_cols[i][j] for i in range(m)] for j in range(n)])
    T = matrix(R, m, m, {(i, i): T_diag[i] for i in range(m)})

    return C, T


def vp_diag_det(M):
    """
    Argument: M a rectangular diagonal matrix
    Returns: the valuation of the product of the diagonal elements of M
    """
    return sum(M[i, i].valuation() for i in range(min(M.nrows(), M.ncols())))


def test_N_ortho_SNF(B):
    """
    Tests the N-orthogonality of a matrix of p-adic vectors.
    
    Args:
        B: matrix whose COLUMNS are the vectors b_i
        N: norm function
    
    Returns:
        True if N-orthogonal, False otherwise
    """
    
    #n, m = B.nrows(), B.ncols()
    C, T = normalize(B)
    D, _, _ = matrix(O_R, C).smith_form()
    vp_detT = vp_diag_det(T)
    vp_detD = vp_diag_det(D)
    print("vp_detT = ", vp_diag_det(T))
    print("vp_detD = ", vp_diag_det(D))

    # Computes the sum of valuations of column vectors of B
    sum_vp_bj = sum(valuation_infty(vect) for vect in B.columns())
    print("sum_vp_bj = ", sum_vp_bj)

    # Comparison
    return vp_detD - vp_detT == sum_vp_bj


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

# Details
C, T = normalize(B)
D, _, _ = matrix(O_R, C).smith_form()
print(f"\nDetails:\nC = \n{C}\nT = \n{T}\nD = \n{D}")

result = test_N_ortho_SNF(B)
print(f"N-orthogonality: {result}")
