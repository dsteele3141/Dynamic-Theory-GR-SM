# Example: the hidden SO(4) symmetry of hydrogen

A second derivation carried out with the `audit` toolkit, independent of the main
record. Operators act on an arbitrary function f(x, y, z), so each commutator
identity is an exact identity between differential operators.

| Step | Script | Result |
|---|---|---|
| H1 | `so4_algebra.sage` | [H, L] = [H, A] = 0 for the symmetrised Runge-Lenz vector; the so(4) algebra; A.L = 0; A^2 = m^2k^2 + 2mH(L^2 + hbar^2). Controls: the classical (unsymmetrised) A, a 1/r^2 tail in the potential, the reversed sign of [A_x, A_y] and the classical A^2 all fail. |
| H2 | `spectrum.sage` | so(4) = su(2) + su(2); E_n = -mk^2/(2 hbar^2 n^2) with degeneracy n^2, without solving the Schroedinger equation; the Rydberg energy and Lyman-alpha. Control: dropping the hbar^2 term. |
| H3 | `nonsingular_extension.sage` | Extension to the non-singular potential -k exp(-lambda/r)/r of the main record: SO(4) is broken, and the first-order shift 2k lambda/(n^3(2l+1)a^2) agrees with the exact treatment in `Layer3/Sage/hydrogen_nonsingular_spectrum.sage`. |

Run and audit (about 20 s):

    SAGE=/path/to/sage python3 -m audit run examples/hydrogen_so4/audit.json
    python3 -m audit lint examples/hydrogen_so4/audit.json

Writing it took three scripts and one `audit.json`; the toolkit was used unchanged.
The normalisation check in H3 caught a transcription error made while typing the
3p radial function (a factor 3), before any result depended on it.
