from sage.all import*

def get_ortho_basis_K(poly, p):
    """
    Builds a p-orthogonal basis of Q_p(theta).
    """
    # 1. Create the global number field
    #K.<theta> = NumberField(poly)
    K = NumberField(poly, 'theta')
    theta = K.gen()  # theta is the generator
    
    # 2. Factorization of p in the maximal order
    # We assume the polynomial is irreducible over Q_p, so there is only one ideal above p
    primes = K.primes_above(p) # Montes (round 2 opti), O(poly)
    if len(primes) > 1:
        raise ValueError("Error : The polynomial splits over Q_p.")
        
    P_ideal = primes[0]
    e = P_ideal.ramification_index() # Ramification index
    f = P_ideal.residue_class_degree() # Residue class degree
    
    print(f"Local structure at p={p}: e = {e}, f = {f}")
    
    # 3. Algorithmic extraction of the uniformizer
    # Sage can find an element of valuation 1/e
    varpi = K.uniformizer(P_ideal) # O(1)
    print(f"Uniformizer found: varpi = {varpi}")
    print(f"Valuation: v_P(varpi) = {varpi.valuation(P_ideal)}")
    
    # 4. Extraction of residue field generators (k = F_{p^f})
    k = P_ideal.residue_field()
    gen_k = k.gen()
    
    # Lift the basis (1, gen, gen^2, ..., gen^{f-1}) in K
    s_lifts = [(gen_k**i).lift() for i in range(f)]
    print(f"Lifted generators of k: {s_lifts}")
    
    # 5. Construction of the orthogonal basis (s_i * varpi^j)
    B_ortho = []
    for j in range(e):
        for s in s_lifts:
            B_ortho.append(s * (varpi**j))
            
    return K, B_ortho


# ==========================================
# TEST ON THE EXAMPLE
# ==========================================
# R.<X> = QQ[]
R = PolynomialRing(QQ, 'X')
X = R.gen()
F = X**3 - 3*X**2 + 3*X - 5
p = 2

print("Running the algorithm on F(X) = X^3 - 3*X^2 + 3*X - 5...")
K, B_ortho = get_ortho_basis_K(F, p)

print("\n--- N-orthogonal basis found ---")
for i, b in enumerate(B_ortho):
    print(f"e_{i+1} = {b}")
