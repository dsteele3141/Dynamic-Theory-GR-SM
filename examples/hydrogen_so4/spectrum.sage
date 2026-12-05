# hydrogen_so4/spectrum.sage -- the hydrogen spectrum from SO(4), without solving
# the Schroedinger equation.
#
# Input (from so4_algebra): on states of energy E < 0, M = A / sqrt(-2 m E) obeys
#   [M_i, M_j] = i hbar eps L_k,  L.M = 0,  M^2 = -m k^2/(2E) - L^2 - hbar^2.
# J(+-) = (L +- M)/2 are two commuting su(2) algebras with equal Casimirs
# hbar^2 j(j+1), so 4 hbar^2 j(j+1) = L^2 + M^2 = -m k^2/(2E) - hbar^2, giving
#   E_n = -m k^2 / (2 hbar^2 n^2),  n = 2j + 1,  degeneracy n^2.
from audit.harness import Record

rec = Record("hydrogen_so4/spectrum")

rec.section("[1] so(4) = su(2) + su(2), in the defining representation")
# L_i rotate in the (j,k) plane, M_i in the (i,4) plane: real antisymmetric 4x4.
def gen(a, b):
    G = matrix(QQ, 4, 4)
    G[a, b], G[b, a] = -1, 1
    return G
Lm = [gen(1, 2), gen(2, 0), gen(0, 1)]
Mm = [gen(0, 3), gen(1, 3), gen(2, 3)]
br = lambda a, b: a * b - b * a
rec.check("[L_x, L_y] = L_z and [L_x, M_y] = M_z and [M_x, M_y] = L_z (so(4))",
          br(Lm[0], Lm[1]) == Lm[2] and br(Lm[0], Mm[1]) == Mm[2]
          and br(Mm[0], Mm[1]) == Lm[2])
Jp = [(Lm[i] + Mm[i]) / 2 for i in range(3)]
Jm = [(Lm[i] - Mm[i]) / 2 for i in range(3)]
rec.check("J+ and J- commute", all(br(a, b) == 0 for a in Jp for b in Jm))
rec.check("J+ and J- each close an su(2): [J_x, J_y] = J_z",
          br(Jp[0], Jp[1]) == Jp[2] and br(Jm[0], Jm[1]) == Jm[2])

rec.section("[2] Energy levels")
hb, m, k = var('hb m k', domain='positive')
E, j = var('E j')
Msq = -m * k**2 / (2 * E)            # M^2 + L^2 + hbar^2 from A^2 = m^2k^2 + 2mE(L^2+hb^2)
sol = solve(4 * hb**2 * j * (j + 1) == Msq - hb**2, E)
En = sol[0].rhs()
n = var('n')
rec.check("E = -m k^2 / (2 hbar^2 n^2) with n = 2j + 1",
          bool((En - (-m * k**2 / (2 * hb**2 * (2 * j + 1)**2))).simplify_full() == 0))
Ebad = solve(4 * hb**2 * j * (j + 1) == Msq, E)[0].rhs()     # hbar^2 term dropped
rec.control("dropping the quantum hbar^2 term still gives a 1/n^2 spectrum",
            bool((Ebad - (-m * k**2 / (2 * hb**2 * (2 * j + 1)**2))).simplify_full() == 0))

rec.section("[3] Degeneracy")
l = var('l')
rec.check("j x j = l = 0..2j, so the level n carries sum (2l+1) = n^2 states",
          bool(sum((2 * l + 1), l, 0, n - 1).simplify_full() == n**2))

rec.section("[4] Against measurement")
me = 9.1093837015e-31; e = 1.602176634e-19; eps0 = 8.8541878128e-12
hbar = 1.054571817e-34
E1_eV = (me * (e**2 / (4 * pi * eps0))**2 / (2 * hbar**2)) / e
mu_over_me = 1 / (1 + 1 / 1836.15267343)
E1_H = E1_eV * mu_over_me                       # reduced mass
rec.check("E_1 = %.6f eV: the Rydberg energy 13.605693 eV (CODATA 2018)" % N(E1_eV),
          abs(N(E1_eV) - 13.605693122994) < 1e-6)
rec.check("Lyman-alpha (n=2 -> 1, reduced mass) = 121.567 nm (measured 121.567 nm)",
          abs(N(2 * pi * hbar * 299792458 / (0.75 * E1_H * e)) * 1e9 - 121.567) < 0.002)

rec.done()
