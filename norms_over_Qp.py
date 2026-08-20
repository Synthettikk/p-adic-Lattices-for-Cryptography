from sage.all import Qp

class Norm:
    def __init__(self, c, A, p, prec = 40):
        self.c = c # c_r list
        self.A = A # L_r list (rows of A, Q_p matrix)
        self.n = len(c)
        self.p = p
        self.R = Qp(p, prec = prec)

    def L(self, vect, r):
        """Compute L_r(vect), where r is the rth row of A"""
        return sum(self.A[r][j] * vect[j] for j in range(self.n))
    
    def oracle(self, vect):
        """Computes the vector norm"""
        return max(abs(self.R(self.L(vect, r))) * self.c[r] for r in range(self.n))



# Next step is to put commensurability computing in here
# only using oracle