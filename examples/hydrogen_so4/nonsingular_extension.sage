# hydrogen_so4/nonsingular_extension.sage -- the same machinery applied to the
# non-singular potential V = -k exp(-lambda/r)/r of the test case (repository
# extension; not needed for the SO(4) example itself).
#
# [1] The SO(4) symmetry is broken: [H, A] != 0, so the l-degeneracy of each
#     level n is lifted.
# [2] To first order in lambda, V = -k/r + k lambda / r^2 + O(lambda^2), and the
#     shift of level (n, l) is k lambda <1/r^2>_{nl}, computed here from the exact
#     hydrogen wavefunctions:  Delta E(n,l) = 2 k lambda / (n^3 (2l+1) a^2).
# [3] This agrees with the exact Frobenius treatment in
#     Layer3/Sage/hydrogen_nonsingular_spectrum.sage,
#     Delta E = Lt/(n^3 (2l+1)), Lt = 4 Lambda Ry / a with Ry = k/(2a), Lambda = lambda:
#     two independent routes to the same splitting.
from audit.harness import Record

rec = Record("hydrogen_so4/nonsingular_extension")

x, y, z = var('x y z', domain='real')
hb, m, k, lam = var('hb m k lam', domain='positive')
X = [x, y, z]
r = sqrt(x**2 + y**2 + z**2)

def P(i): return lambda u: -I * hb * diff(u, X[i])
def comp(a, b): return lambda u: a(b(u))
def add(*ops): return lambda u: sum(o(u) for o in ops)
def scal(c, a): return lambda u: c * a(u)
def L(i): return add(lambda u: X[(i + 1) % 3] * P((i + 2) % 3)(u),
                     lambda u: -X[(i + 2) % 3] * P((i + 1) % 3)(u))
def A(i):
    j, l = (i + 1) % 3, (i + 2) % 3
    pxL = add(comp(P(j), L(l)), scal(-1, comp(P(l), L(j))))
    Lxp = add(comp(L(j), P(l)), scal(-1, comp(L(l), P(j))))
    return add(scal(QQ(1) / 2, pxL), scal(-QQ(1) / 2, Lxp), lambda u: -m * k * X[i] / r * u)
def Hpot(V): return lambda u: sum(-hb**2 / (2 * m) * diff(u, X[i], 2) for i in range(3)) + V * u

rec.section("[1] The non-singular potential breaks SO(4)")
Vns = -k * exp(-lam / r) / r
f = exp(-x**2 - 2 * y**2 - 3 * z**2) * (1 + x * y)          # a test state
cH = (Hpot(Vns)(A(0)(f)) - A(0)(Hpot(Vns)(f)))
val = N(cH.subs({x: 0.3, y: 0.7, z: -0.4, hb: 1, m: 1, k: 1, lam: 0.2}))
rec.check("[H, A_x] f != 0 for V = -k exp(-lambda/r)/r (value %.3e)" % abs(val),
          abs(val) > 1e-6)
cC = (Hpot(-k / r)(A(0)(f)) - A(0)(Hpot(-k / r)(f)))
rec.control("the same test state also gives [H, A_x] f != 0 for the pure Coulomb potential",
            abs(N(cC.subs({x: 0.3, y: 0.7, z: -0.4, hb: 1, m: 1, k: 1}))) > 1e-9)

rec.section("[2] First-order splitting from exact wavefunctions")
s, a = var('s a', domain='positive')
rec.check("V = -k/r + k lambda/r^2 + O(lambda^2)",
          bool((Vns.subs(x=s, y=0, z=0).taylor(lam, 0, 1)
                - (-k / s + k * lam / s**2)).simplify_full() == 0))
R = {(1, 0): 2 * a**(-QQ(3) / 2) * exp(-s / a),
     (2, 0): (2 * a)**(-QQ(3) / 2) * 2 * (1 - s / (2 * a)) * exp(-s / (2 * a)),
     (2, 1): (2 * a)**(-QQ(3) / 2) / sqrt(3) * (s / a) * exp(-s / (2 * a)),
     (3, 0): 2 * (3 * a)**(-QQ(3) / 2) * (1 - 2 * s / (3 * a) + 2 * s**2 / (27 * a**2)) * exp(-s / (3 * a)),
     (3, 1): 8 / (27 * sqrt(6)) * a**(-QQ(3) / 2) * (s / a) * (1 - s / (6 * a)) * exp(-s / (3 * a)),
     (3, 2): (2 * sqrt(2) / (27 * sqrt(5))) * (3 * a)**(-QQ(3) / 2) * (s / a)**2 * exp(-s / (3 * a))}
rec.check("radial functions are normalised",
          all(bool(integrate(Rf**2 * s**2, s, 0, oo).simplify_full() == 1) for Rf in R.values()))
dE = {nl: k * lam * integrate(Rf**2, s, 0, oo).simplify_full() for nl, Rf in R.items()}
rec.check("Delta E(n,l) = 2 k lambda / (n^3 (2l+1) a^2) for n = 1, 2, 3",
          all(bool((dE[(n_, l_)] - 2 * k * lam / (n_**3 * (2 * l_ + 1) * a**2)).simplify_full() == 0)
              for (n_, l_) in R))
rec.check("2s - 2p splitting = k lambda / (6 a^2) > 0 (2s raised)",
          bool((dE[(2, 0)] - dE[(2, 1)] - k * lam / (6 * a**2)).simplify_full() == 0))
rec.control("the splitting vanishes (degeneracy survives)",
            bool((dE[(2, 0)] - dE[(2, 1)]).simplify_full() == 0))

rec.section("[3] Agreement with the exact (Frobenius) treatment in Layer3")
Ry = k / (2 * a)
Lt = 4 * lam * Ry / a
rec.check("Lt/(n^3(2l+1)) with Lt = 4 lambda Ry/a equals the first-order result",
          all(bool((Lt / (n_**3 * (2 * l_ + 1)) - dE[(n_, l_)]).simplify_full() == 0)
              for (n_, l_) in R))

rec.done()
