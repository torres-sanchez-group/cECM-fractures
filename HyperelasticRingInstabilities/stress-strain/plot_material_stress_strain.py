"""Analytical material stress-strain curves (no ring geometry).

Companion to plot_dirichlet_stress_strain.py: that figure solves the Dirichlet
ring (radial equilibrium integrated through the annulus thickness). This one
is just the pointwise material response

    sig_tt - sig_rr (lambda) = lambda * dW/dlambda_t - (1/lambda) * dW/dlambda_r

on the isochoric path (lambda_t, 1/lambda_t) -- i.e. the derivative of the
strain energy W, gated the same way (necking / fracture). No ring solve, no
radial integration, no thickness dependence: lambda is applied directly as
the local stretch, so there is a single figure (not one per thickness).

Columns: intact (compression) | necking phi(I1)*W | fracture g(alpha)*W, same
layout, materials and gate parameters as plot_dirichlet_stress_strain.py.
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

matplotlib.rcParams["mathtext.default"] = "bf"

from materials import make_ogden, W_nh, dW1_nh, make_sd, KAPPA_D, W_CRIT

IC_MAIN = 2.8                    # necking threshold I_c (this figure only)
EPS = 0.10                       # necking switch width (this figure only)

PARAM_TEXT = {
    "necking": rf"$I_c$={IC_MAIN:g}, $\epsilon$={EPS:g}",
    "fracture": rf"$\kappa_D$={KAPPA_D:g}, $w_{{crit}}$={W_CRIT:g}",
}

FS_TITLE, FS_LABEL, FS_TICK, FS_LEGEND = 26, 22, 19, 19
FS_WEIGHT = "bold"

SHOW_GRID = True                 # set False to hide the background grid

# Material set: Neo-Hookean + three Ogden weightings (w3 = 1 - w1 - w2).
materials = [("Neo-Hookean", W_nh, dW1_nh, "k", "-", 2.5)]
og_sweep = [(0.60, 0.40),       # w3 = 0.00, muS = +1.6
            (0.45, 0.50),       # w3 = 0.05, muS = +1.3
            (0.00, 0.50)]       # w3 = 0.50, muS = -0.5 (plot-only, see materials.py)
cols = plt.cm.viridis(np.linspace(0.0, 0.85, len(og_sweep)))
for (w1, w2), col in zip(og_sweep, cols):
    # show only the highlighted w1=0.45 weighting; hide the other two Ogdens
    dashed = abs(w1 - 0.45) < 1e-9 and abs(w2 - 0.50) < 1e-9
    if not dashed:
        continue
    W, dW1 = make_ogden(w1, w2)
    w3 = 1.0 - w1 - w2
    ls, lw = "--", 2.4
    mu1 = 2.0*w1
    mu2 = w2
    materials.append((rf"Ogden $\mu_1$={mu1:.2f}, $\mu_2$={mu2:.2f}",
                      W, dW1, col, ls, lw))

KINDS = [("intact", "creasing (Intact material)"),
         ("necking", "necking (geom. softening)"),
         ("fracture", "fracture (damage softening)")]

LAM_COMPRESS = np.linspace(0.5, 1.0, 200)
LAM_TENSION = np.linspace(1.002, 1.45, 400)


def curve(kind, W, dW1, lam_arr):
    sd = make_sd(kind, W, dW1, Ic=IC_MAIN, eps=EPS)
    return sd(lam_arr)


def style_axis(ax, title):
    ax.set_title(title, fontsize=FS_TITLE, fontweight=FS_WEIGHT, pad=20)
    ax.tick_params(axis="both", labelsize=FS_TICK)
    for tl in ax.get_xticklabels() + ax.get_yticklabels():
        tl.set_fontweight(FS_WEIGHT)
    # NB: matplotlib ignores `False` when line props are also passed, so guard it
    if SHOW_GRID:
        ax.grid(True, alpha=0.3, linewidth=0.6)
    else:
        ax.grid(False)
    ax.spines[["top", "right"]].set_visible(False)


fig, axes = plt.subplots(1, 3, figsize=(21.0, 6.4))
for jc, (kind, ktitle) in enumerate(KINDS):
    ax = axes[jc]
    lam_arr = LAM_COMPRESS if kind == "intact" else LAM_TENSION
    ymin, ymax = 0.0, 0.0
    for name, W, dW1, col, ls, lw in materials:
        zo = 5 if isinstance(col, str) else (6 if ls == "--" else 2)
        y = np.asarray(curve(kind, W, dW1, lam_arr))
        ax.plot(lam_arr, y, color=col, ls=ls, lw=lw, zorder=zo,
                label=name if jc == 0 else None)
        fin = y[np.isfinite(y)]
        if fin.size:
            ymin, ymax = min(ymin, fin.min()), max(ymax, fin.max())
    style_axis(ax, ktitle)
    if kind in PARAM_TEXT:
        # necking: top-left; fracture: bottom-right (inside, clear of the peak)
        tx, ty, ha, va = (0.03, 0.95, "left", "top") if kind == "necking" \
            else (0.97, 0.05, "right", "bottom")
        ax.text(tx, ty, PARAM_TEXT[kind], transform=ax.transAxes,
                fontsize=FS_LEGEND, fontweight=FS_WEIGHT, ha=ha, va=va)
    if kind == "intact":
        ax.axvline(1.0, color="0.5", ls=":", lw=1.3, zorder=1)
        ax.set_ylim(1.08 * ymin, -0.06 * ymin if ymin < 0 else 1.0)
        ax.set_xlim(0.5, 1.0)
        ax.set_xticks(np.arange(0.5, 1.001, 0.1))
    else:
        ax.set_ylim(0.0, 1.08 * ymax)          # necking/fracture start at 0
        ax.set_xlim(1.0, 1.45)
        ax.set_xticks(np.arange(1.0, 1.451, 0.1))

axes[0].set_ylabel(r"$\sigma_{\theta\theta}/\mu_1$",
                   fontsize=FS_LABEL, fontweight=FS_WEIGHT)
for ax in axes:
    ax.set_xlabel(r"local stretch $\lambda$",
                  fontsize=FS_LABEL, fontweight=FS_WEIGHT)

handles, labels = axes[0].get_legend_handles_labels()
leg = fig.legend(handles, labels, loc="upper center", ncol=2,
                  fontsize=FS_LEGEND, frameon=False, bbox_to_anchor=(0.5, -0.02))
for text in leg.get_texts():
    text.set_fontweight(FS_WEIGHT)

fig.suptitle("Stress-strain response for the material models",
             fontsize=FS_TITLE + 8, fontweight=FS_WEIGHT, y=1.06)
fig.tight_layout()
fig.subplots_adjust(wspace=0.28)
out = "material_stress_strain.png"
fig.savefig(out, dpi=300, bbox_inches="tight")
print("saved", out)
plt.close(fig)
