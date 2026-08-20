from sage.all import *

def norm_example_iii(vect):
    return max(2 * abs(vect[0]), (1/2) * abs(vect[1]))

def pseudo_inv_mectric_crit(B, A = identity_matrix(2), c = [2, 1/2], N = norm_example_iii):
    """
    Takes as input the square matrix B of column vectors whose
    N-orthogonality is to be tested, and calculates the norm N
    Returns True if the family is N-orthogonal, else False
    """
    M = A * B
    n = len(M.columns())
    try:
        W = M.inverse()
    except:
        return False
    
    for i in range(n):
        inv_Nbi = 1 / (N(B.column(i))) # 1 / N(b_i)
        print(f"1/N(b_{i+1}) = {inv_Nbi}")
        for j in range(n):
            abs_w_ij = abs(W[i, j])
            c_j = c[j]
            coef = abs_w_ij / c_j
            print(f"|w_{i+1}{j+1}| / c_{j+1} = {coef}")
            if coef > inv_Nbi: 
                return False
            
    return True

    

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
print(f"b1 = {b1}, N(b1) = {norm_example_iii(b1)}")
print(f"b2 = {b2}, N(b2) = {norm_example_iii(b2)}")
print()

result = pseudo_inv_mectric_crit(B)
print(f"\nColumns in B N-orthogonals ? {result}")
