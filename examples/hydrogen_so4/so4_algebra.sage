# hydrogen_so4/so4_algebra.sage -- Pauli's hidden SO(4) symmetry of hydrogen
#
# Operators act on an ARBITRARY function f(x, y, z), so every commutator identity
# below is an exact identity between differential operators, not a check on
# particular states.  Inputs (typed by hand; pinned in audit.json):
#   H   = p^2/(2m) - k/r
#   L   = x cross p
#   A   = (p x L - L x p)/2 - m k x/r     (symmetrised Runge-Lenz vector)
# Results (Pauli 1926): [H, L] = [H, A] = 0, so(3) for L, A a vector under L,
# [A_i, A_j] = -2 i hbar m H eps_ijk L_k, A.L = 0, A^2 = m^2 k^2 + 2 m H (L^2 + hbar^2).
from audit.harness import Record

rec = Record("hydrogen_so4/so4_algebra")

x, y, z = var('x y z', domain='real')
hb, m, k = var('hb m k', domain='positive')
X = [x, y, z]
r = sqrt(x**2 + y**2 + z**2)
f = function('f')(x, y, z)


def comp(a, b): return lambda u: a(b(u))
def add(*ops): return lambda u: sum(o(u) for o in ops)
def scal(c, a): return lambda u: c * a(u)
def comm(a, b): return lambda u: a(b(u)) - b(a(u))
def zero(e): return bool(SR(e).simplify_full() == 0)

# ---- inputs -----------------------------------------------------------------
def P(i): return lambda u: -I * hb * diff(u, X[i])                  # p_i
def Xop(i): return lambda u: X[i] * u                               # x_i
def L(i): return add(comp(Xop((i + 1) % 3), P((i + 2) % 3)),        # L = x cross p
                     scal(-1, comp(Xop((i + 2) % 3), P((i + 1) % 3))))
def H(u): return sum(-hb**2 / (2 * m) * diff(u, X[i], 2) for i in range(3)) - k / r * u
def A(i):                                                           # Runge-Lenz
    j, l = (i + 1) % 3, (i + 2) % 3
    pxL = add(comp(P(j), L(l)), scal(-1, comp(P(l), L(j))))
    Lxp = add(comp(L(j), P(l)), scal(-1, comp(L(l), P(j))))
    return add(scal(QQ(1) / 2, pxL), scal(-QQ(1) / 2, Lxp), lambda u: -m * k * X[i] / r * u)
# -----------------------------------------------------------------------------

rec.section("[1] Conserved quantities")
rec.check("[H, L_x] = 0", zero(comm(H, L(0))(f)))
for i in range(3):
    rec.check("[H, A_%s] = 0" % "xyz"[i], zero(comm(H, A(i))(f)))

def A_classical(i):          # p x L - m k x/r, not symmetrised
    j, l = (i + 1) % 3, (i + 2) % 3
    return add(comp(P(j), L(l)), scal(-1, comp(P(l), L(j))), lambda u: -m * k * X[i] / r * u)
rec.control("the unsymmetrised (classical) Runge-Lenz vector commutes with H",
            zero(comm(H, A_classical(0))(f)))
def H_shifted(u): return H(u) + hb**2 / (m * r**2) * u     # adds a 1/r^2 tail
rec.control("A is conserved for -k/r plus a 1/r^2 tail",
            zero(comm(H_shifted, A(0))(f)))

rec.section("[2] The so(4) algebra")
rec.check("[L_x, L_y] = i hbar L_z", zero(comm(L(0), L(1))(f) - I * hb * L(2)(f)))
rec.check("[L_x, A_y] = i hbar A_z", zero(comm(L(0), A(1))(f) - I * hb * A(2)(f)))
rec.check("[L_x, A_x] = 0", zero(comm(L(0), A(0))(f)))
rec.check("[A_x, A_y] = -2 i hbar m H L_z",
          zero(comm(A(0), A(1))(f) + 2 * I * hb * m * L(2)(H(f))))
rec.control("[A_x, A_y] = +2 i hbar m H L_z (sign reversed)",
            zero(comm(A(0), A(1))(f) - 2 * I * hb * m * L(2)(H(f))))

rec.section("[3] The two Casimir relations")
rec.check("A . L = 0", zero(sum(A(i)(L(i)(f)) for i in range(3))))
A2 = sum(A(i)(A(i)(f)) for i in range(3))
L2f = sum(L(i)(L(i)(f)) for i in range(3))
rec.check("A^2 = m^2 k^2 + 2 m H (L^2 + hbar^2)",
          zero(A2 - (m**2 * k**2 * f + 2 * m * H(L2f + hb**2 * f))))
rec.control("A^2 = m^2 k^2 + 2 m H L^2 (classical form, no hbar^2)",
            zero(A2 - (m**2 * k**2 * f + 2 * m * H(L2f))))

rec.done()
