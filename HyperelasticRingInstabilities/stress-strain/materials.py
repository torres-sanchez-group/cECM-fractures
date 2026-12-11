"""Material models and softening gates for the HyperelasticRingInstabilities
stress-strain curves (docs/modelling.md Part 1).

Self-contained (numpy only). Adapted from Scripts/material_softening_curves.py
and Scripts/material_curves_cases.py so the stress-strain figure of the
`latex/` document can be regenerated without the legacy Scripts/ tree.

Everything is written on the isochoric plane path (lam_t, 1/lam_t), J = 1 —
the regime the near-incompressible annulus lives in. Stresses are the Cauchy
hoop-radial difference sig_tt - sig_rr, in units of the shear modulus mu1.

Three intact materials (§1): Neo-Hookean, Gent, Ogden. Two gating mechanisms
(§2): the algebraic necking switch phi(I1) and the phase-field damage gate
g(d). Run parameter values match docs/modelling.md.
"""
import numpy as np

# ------------------------------------------------------------- constants
MU1, MU2 = 1.0, 1000.0          # shear modulus, volumetric penalty (lame2)
EPS = 0.05                      # necking switch width (run value)
IC_MAIN = 2.6                   # necking threshold I_c (run value, +-3% noise)
KAPPA_D, W_CRIT, G_MIN = 0.5, 0.16, 1e-3   # damage gate (run values)
S_D = KAPPA_D / W_CRIT
JM, GLOCK = 100.0, 0.01         # Gent run parameters


# ------------------------------------------------------------- materials
def W_nh(l1, l2):
    I1, J = l1**2 + l2**2, l1 * l2
    return MU1 * (I1 - 2.0 - 2.0 * np.log(J)) + MU2 * (J - 1.0) ** 2


def dW1_nh(l1, l2):
    J = l1 * l2
    return MU1 * (2.0 * l1 - 2.0 / l1) + 2.0 * MU2 * (J - 1.0) * l2


def W_gent(l1, l2):
    I1 = l1**2 + l2**2
    return W_nh(l1, l2) - 0.5 * GLOCK * JM * np.log(1.0 - (I1 - 2.0) / JM)


def dW1_gent(l1, l2):
    I1 = l1**2 + l2**2
    return dW1_nh(l1, l2) + GLOCK * JM * l1 / (JM - I1 + 2.0)


def make_ogden(w1, w2):
    """3-term Ogden (even exponents {2,4,-2}) in closed form in (I1, J).
    Shear split mu1=2*w1*MU1, mu2=w2*MU1, mu3=-2*w3*MU1, w3=1-w1-w2."""
    w3 = 1.0 - w1 - w2
    a, b, c = 2.0 * w1 * MU1, w2 * MU1, -2.0 * w3 * MU1
    muS = a + b + c
    # w3 >= 0 keeps the classical Ogden sign convention (mu_p * alpha_p >= 0).
    # muS = mu_Sigma > 0 is the *volumetric* barrier condition required by the
    # full COMPRESSIBLE solver (Physics.h): it is the coefficient of the
    # -muS*log J term that prevents element inversion as J -> 0. On the
    # isochoric path used for these curves (J == 1) that term is zero and the
    # muS piece cancels in the hoop-radial stress difference, so muS <= 0 is
    # admissible HERE but such a weighting is NOT runnable in a real solve.
    assert w3 >= -1e-12, (w1, w2, w3, muS)
    if muS <= 0:
        print(f"  note: Ogden (w1={w1}, w2={w2}, w3={w3:.2f}) has muS={muS:.2f}"
              " <= 0 (plot-only, not solver-admissible)")

    def W(l1, l2):
        I1, J = l1**2 + l2**2, l1 * l2
        return (0.5 * a * (I1 - 2.0) + 0.25 * b * (I1**2 - 2.0 * J**2 - 2.0)
                - 0.5 * c * (I1 / J**2 - 2.0) - muS * np.log(J)
                + MU2 * (J - 1.0) ** 2)

    def dW1(l1, l2):
        I1, J = l1**2 + l2**2, l1 * l2
        return (a * l1 + b * (I1 * l1 - J * l2)
                - c * (l1 / J**2 - I1 * l2 / J**3)
                - muS / l1 + 2.0 * MU2 * (J - 1.0) * l2)
    return W, dW1


# ------------------------------------------------------------- necking gate
def phi_gate(I1, Ic, eps=EPS):
    """Softening switch phi = 1 - logistic((I1-Ic)/eps) and its I1 derivative."""
    H = 1.0 / (1.0 + np.exp(-(I1 - Ic) / eps))
    return 1.0 - H, -H * (1.0 - H) / eps


# ------------------------------------------------------------- damage gate
D_GRID = np.linspace(0.0, 1.0, 4001)
H_D = D_GRID**2 / (D_GRID**2 + S_D * (1.0 - D_GRID) * (2.0 - D_GRID))
G_OF_D = G_MIN + (1.0 - G_MIN) * H_D

# Damage gate as a function of the intact energy density (material-blind),
# evolved with the relaxation term 0.5*lambdaD*(d-d0)^2 along the run's load
# ramp, then tabulated vs W. Slightly smoother post-onset drop than the pure
# quasi-static minimum. (From Scripts/material_curves_cases.py.)
LAMBDA_D, DLAM_STEP = 3.0, 0.005
_lam_march = np.arange(1.0, 2.2, DLAM_STEP)
W_TAB = _lam_march**2 + 1.0 / _lam_march**2 - 2.0
_G_TAB, _d_prev = [], 1.0
for _w in W_TAB:
    _E = G_OF_D * _w + KAPPA_D * (1.0 - D_GRID) \
        + 0.5 * LAMBDA_D * (D_GRID - _d_prev)**2
    _d_prev = D_GRID[np.argmin(_E)]
    _G_TAB.append(np.interp(_d_prev, D_GRID, G_OF_D))
G_TAB = np.array(_G_TAB)


# --------------------------------------------------- gated stress difference
def make_sd(kind, W, dW1, Ic=IC_MAIN, eps=EPS):
    """Gated hoop-radial Cauchy stress difference sig_tt - sig_rr on the local
    isochoric path, vectorized over the local hoop stretch lam_t."""
    def sd_intact_v(lt):
        lr = 1.0 / lt
        return lt * dW1(lt, lr) - lr * dW1(lr, lt)

    if kind == "intact":
        return sd_intact_v
    if kind == "necking":
        def sd(lt):
            I1 = lt**2 + 1.0 / lt**2
            phi, dphi = phi_gate(I1, Ic, eps)
            dI1 = lt * (2.0 * lt - 2.0 / lt**3)     # lam * dI1/dlam
            return phi * sd_intact_v(lt) + dphi * W(lt, 1.0 / lt) * dI1
        return sd
    if kind == "fracture":
        def sd(lt):
            g = np.interp(W(lt, 1.0 / lt), W_TAB, G_TAB)
            return g * sd_intact_v(lt)
        return sd
    raise ValueError(kind)
