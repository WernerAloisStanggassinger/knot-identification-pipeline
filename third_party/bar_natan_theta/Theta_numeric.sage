# Theta_numeric.sage
# ==================
# Our numeric variant (Stanggassinger / Claude Code) of Theta() of Bar-Natan and van der Veen (arXiv:2509.18456).
# As suggested in their Implementation section (Implementation.tex l.78): with (t1, t2) specialized to rational
# values, the symbolic inversion over Q(t1,t2) is replaced by three separate rational matrix inversions.
# Returns (Delta1, theta, theta*Delta1*Delta2*Delta3, exponent); the third entry is what Theta.sage returns.
#
# Default specialization as in the paper: t1=22/7, t2=21/13.

def Theta_numeric(Knot, t1=None, t2=None):
    if t1 is None: t1 = QQ(22)/7
    if t2 is None: t2 = QQ(21)/13
    [Cs, phi] = Knot
    n = Cs.nrows()
    field = QQ

    def build_A_and_det(tv):
        A = identity_matrix(field, 2*n+1)
        for c in Cs:
            s = int(c[0]); i = int(c[1]); j = int(c[2])
            tps = tv**s
            A[i, i+1] += -tps        # += as in Theta.m (fixed 2026-11-03: '=' overwrote the diagonal 1 when i == j+1, a kink)
            A[i, j+1] += tps - 1
            A[j, j+1] += -1
        return A, A.det()

    A1, dA1 = build_A_and_det(t1)
    A2, dA2 = build_A_and_det(t2)
    t3 = t1 * t2
    A3, dA3 = build_A_and_det(t3)

    # exponent of the Delta normalization
    sum_phi   = sum(QQ(int(p)) for p in phi)
    sum_signs = sum(QQ(int(c[0])) for c in Cs)
    expo = (-sum_phi - sum_signs) / 2

    if expo.denominator() == 1:
        e = ZZ(expo)
        norm1 = t1**e
        norm2 = t2**e
        norm3 = t3**e
        Delta1 = norm1 * dA1
        Delta2 = norm2 * dA2
        Delta3 = norm3 * dA3
        delta_field = field
    else:
        # half-integer case: over AA = algebraic real field
        AAf = AA
        Delta1 = AAf(t1)**AAf(expo) * dA1
        Delta2 = AAf(t2)**AAf(expo) * dA2
        Delta3 = AAf(t3)**AAf(expo) * dA3
        delta_field = AAf

    G1 = A1.inverse()
    G2 = A2.inverse()
    G3 = A3.inverse()

    def F1(s, i, j):
        t1s = t1**s; t2s = t2**s
        t12s = t1s * t2s
        t2_2s = t2**(2*s)
        denom = t2s - 1
        return s * (
            QQ(1)/2
            + t2s*G1[i,i]*G2[j,i]
            + ((t1s - 1)*t2_2s*G1[j,i]*G2[j,i])/denom
            - G1[i,i]*G2[j,j]
            - (t1s - 1)*t2s*G1[j,i]*G2[j,j]/denom
            - G3[i,i]
            - (t2s - 1)*G2[j,i]*G3[i,i]
            + 2*G2[j,j]*G3[i,i]
            + (t12s - 1)*G3[j,i]/denom
            - t2s*(t12s - 1)*G1[i,i]*G3[j,i]/denom
            - (t1s - 1)*(t2s + 1)*(t12s - 1)*G1[j,i]*G3[j,i]/denom
            + (t12s - 1)*G2[i,j]*G3[j,i]/denom
            + (t12s - 1)*G2[j,i]*G3[j,i]
            + (t2s - 2)*(t12s - 1)*G2[j,j]*G3[j,i]/denom
            + G1[i,i]*G3[j,j]
            + (t1s - 1)*t2s*G1[j,i]*G3[j,j]/denom
            - G2[i,i]*G3[j,j]
            - t2s*G2[j,i]*G3[j,j]
        )

    def F2(s0, i0, j0, s1, i1, j1):
        t1s0 = t1**s0; t2s0 = t2**s0
        t1s1 = t1**s1; t2s1 = t2**s1
        t12s1 = t1s1*t2s1
        denom = t2s1 - 1
        return s1 * (
            (t1s0 - 1)*t2s0*(t12s1 - 1)*G1[j1,i0]*G2[i1,i0]*G3[j0,i1]
            - (t1s0 - 1)*(t12s1 - 1)*G1[j1,i0]*G2[i1,j0]*G3[j0,i1]
            - (t1s0 - 1)*t2s0*(t12s1 - 1)*G1[j1,i0]*G2[j1,i0]*G3[j0,i1]
            + (t1s0 - 1)*(t12s1 - 1)*G1[j1,i0]*G2[j1,j0]*G3[j0,i1]
        ) / denom

    def Gam1(ph, k):
        return ph*G3[k,k] - QQ(ph)/2

    theta = QQ(0)
    for c in Cs:
        theta += F1(int(c[0]), int(c[1]), int(c[2]))
    for c1 in Cs:
        for c2 in Cs:
            theta += F2(int(c1[0]), int(c1[1]), int(c1[2]),
                        int(c2[0]), int(c2[1]), int(c2[2]))
    for k in range(2*n + 1):
        theta += Gam1(int(phi[k]), k)

    theta_total = theta * Delta1 * Delta2 * Delta3
    return (Delta1, theta, theta_total, expo)
