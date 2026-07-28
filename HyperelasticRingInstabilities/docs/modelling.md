# HyperelasticRingInstabilities — model reference

This page covers the physics building blocks shared by the three annulus
simulations built on top of `Physics.h`/`Physics.cpp` —
**Compression** (`ProblemRingCompression.cpp`),
**Necking** (`ProblemRingNecking.cpp`) and
**Fracture** (`ProblemRingFracture.cpp`) — and how each simulation wires those
blocks together into the Rayleighian it minimizes with Newton–Raphson.

Part 1 catalogs the building blocks in isolation (materials, softening
mechanisms, regularization, boundary conditions, loading, parameters). Part 2
shows how each simulation assembles them. Part 3 reads the three simulations as
a screening model for the origin of cECM fracture.

The geometry is always an **annulus** (`genAnnulus`, inner radius
$1-$`thickness`, outer radius $1$, mesh size `meshH`, unstructured triangles).
Its inner border is the `Xmin` mesh axis, its outer border is `Xmax`.

Notation: $n=$ `pDim` $=2$ is the in-plane dimension (what the code writes as
`pDim` inside the energy expressions); $\mu_1=$ `lame1`, $\mu_2=$ `lame2`. The
symbol $d$ is reserved throughout for the damage phase field (the third DOF of
the Fracture app), never for the dimension.

---

# Part 1 — Building blocks

## 0. Common kinematics

- Reference configuration $X$ = `xR,yR` (node aux fields); reference metric
  $G_{ab}=\partial_aX\!\cdot\!\partial_bX$, $j_R=\sqrt{\det G}$.
- Target/driven configuration $x_S$ = `xS,yS`, updated every load step by the
  prescribed stretch ramp (see §5).
- Current position $x=x_S+U$, with $U$ = solved DOFs (`Ux,Uy`). Deformation
  gradient measured from the true reference: $F=\partial x/\partial X$.
- Invariants (plane deformation):

$$
C_{ab}=\partial_a x\!\cdot\!\partial_b x,\qquad
J=\frac{\sqrt{\det C}}{j_R},\qquad
I_1=G^{ab}C_{ab}=\operatorname{tr}\mathbf C .
$$

Both element fillings are written as a single scalar energy of the nodal DOFs and
differentiated twice with `autodiff` (`hessian(energy, ...)`), so residual and
tangent are never hand-coded: adding a term to the energy lambda is the only
change needed to change the physics.

---

## 1. Elastic material models (bulk energy density $W(I_1,J)$)

Three interchangeable materials, selected with `materialModel`
(`"Neohookean"`, `"Ogden"`, `"Gent"`; the string is validated by the parameter
list and dispatched to a template instantiation in each app's `main`). These are
the *intact* (undegraded) energy densities — how each one gets suppressed by
softening/damage is §2.

**(a) Neo-Hookean** (`Material::Neohookean`):

$$
W_{NH}=\mu_1\big(I_1-n-2\ln J\big)+\mu_2\,(J-1)^2
$$

**(b) Gent** (`Material::Gent`) — Neo-Hookean plus a finite-extensibility
lock-up term:

$$
W_{G}=W_{NH}\;-\;\tfrac12\,g_{\text{lock}}\,J_m\,\ln\!\Big(1-\frac{I_1-n}{J_m}\Big)
$$

with $g_{\text{lock}}=$ `glock`$\cdot\mu_1$, $J_m=$ `Jm`. The log diverges as
$I_1\to n+J_m$: finite extensibility / re-hardening.

**(c) Ogden** (`Material::Ogden`) — 3-term Ogden restricted to even exponents
$\alpha=\{2,4,-2\}$ on the two in-plane principal stretches $\lambda_1,\lambda_2$,
rewritten in closed form in $I_1,J$ so no eigen-decomposition of $C$ is ever
needed:

$$
\lambda_1^2+\lambda_2^2=I_1,\qquad
\lambda_1^4+\lambda_2^4=I_1^2-2J^2,\qquad
\lambda_1^{-2}+\lambda_2^{-2}=I_1/J^2
$$

$$
W_O=\underbrace{\tfrac{\mu_1^O}{2}(I_1-n)}_{\alpha=2}
+\underbrace{\tfrac{\mu_2^O}{4}\big(I_1^2-2J^2-n\big)}_{\alpha=4}
-\underbrace{\tfrac{\mu_3^O}{2}\Big(\dfrac{I_1}{J^2}-n\Big)}_{\alpha=-2}
-\mu_{\Sigma}\ln J+\mu_2(J-1)^2
$$

with weights `ogdenW1`$=w_1$, `ogdenW2`$=w_2$, $w_3=1-w_1-w_2$ partitioning
the shear modulus:

$$
\mu_1^O=2w_1\mu_1,\qquad \mu_2^O=w_2\,\mu_1,\qquad
\mu_3^O=-2w_3\,\mu_1,\qquad \mu_{\Sigma}=\mu_1^O+\mu_2^O+\mu_3^O
$$

($\mu_1=$ `lame1`, and the volumetric penalty $\mu_2=$ `lame2` is the same
constant used by the other two materials). By construction
$2\mu_{\text{shear}}=\sum_p\mu_p\alpha_p=4\mu_1$ regardless of the split, so
**$w_1=1,\,w_2=0$ reproduces Neo-Hookean exactly** — the safe sanity-check
setting.

> **Stability constraints on $(w_1,w_2)$.** Two conditions must hold or the
> model is either non-physical or numerically unsafe:
> - $w_3=1-w_1-w_2\ge0$ — otherwise $\mu_3^O$ flips sign relative to the
>   classical Ogden convention ($\mu_p\alpha_p\ge0$ required for stability).
> - $\mu_{\Sigma}=\mu_1(4w_1+3w_2-2)>0$ — $\mu_\Sigma$ is the coefficient of
>   the $-\mu_\Sigma\ln J$ volumetric barrier that prevents element inversion as
>   $J\to0$ (playing the same role as $-2\mu_1\ln J$ in Neo-Hookean). If
>   $\mu_\Sigma\le0$ that barrier vanishes or flips sign — the energy can
>   diverge to $-\infty$ instead of $+\infty$ as $J\to0$.
>
> Note that the constraint only binds the *compressible* solver. On the
> isochoric path $J\equiv1$ used by the analytical curves of §3.2 the
> $\mu_\Sigma\ln J$ term is zero and cancels out of the stress difference, so
> plot-only weightings with $\mu_\Sigma\le0$ are admissible there and *not*
> runnable here (`stress-strain/materials.py` prints a note for them).

**Reference weighting.** The defaults in `Physics.h` are
$w_1=0.45$, $w_2=0.50$ ($w_3=0.05$, $\mu_\Sigma=1.3\,\mu_1>0$), and this is the
Ogden material used throughout `latex/instabilities.tex`. The rationale there:
$w_2$ follows the tangent-stiffness ratio $\approx4.8$ at $\lambda=1.4$ reported
by Baldit *et al.* for a hydrated ECM analogue (consistent with Ogden exponents
around 6), $w_3$ is kept small (0.05) as a mild regularization, and $w_1$
follows from $w_1+w_2+w_3=1$.

---

## 2. Gating mechanisms — how $W$ gets suppressed

**(a) Algebraic softening switch $\phi(I_1)$** — used by **Necking**
(`MechanicalFractureModelElementFillingSofteningAutodiff` with `soften=true`):

$$
H=\frac{1}{1+e^{-(I_1-I_c)/\epsilon}},\qquad \phi=1-H,\qquad
W_{\text{gated}}=\phi\,W_{\text{shear}}(I_1,J)+\mu_2\,(J-1)^2
$$

$\phi\to1$ intact ($I_1<I_c$), $\phi\to0$ softened ($I_1>I_c$); $\epsilon=$
`eps` sets the transition width. Only the shear/deviatoric part of $W$
(including the $-\ln J$ barrier) is gated; the near-incompressibility penalty
$\mu_2(J-1)^2$ is kept ungated so volume control survives softening. The
logistic is evaluated branchwise on the sign of $I_1-I_c$ to avoid overflow of
$\exp$. $I_c$ is noisy per element (`NoisyIc`, set once in
`CreateInitialProblemRing2D`: $I_c\cdot(1+u)$ with
$u\sim\mathcal U[-$`IcNoise`$,+$`IcNoise`$]$, drawn from a non-deterministic
`std::random_device` seed, so runs are not bitwise reproducible) — this
symmetry-breaking noise is what seeds necking.

**(b) Phase-field damage $g(d)$** — used by **Fracture**
(`MechanicalFractureModelElementFillingDamageAutodiff`), for all three
materials:

$$
g(d)=g_{\min}+(1-g_{\min})\,\frac{d^2}{d^2+s(1-d)(2-d)},\qquad
s=\frac{\kappa_D}{w_{\text{crit}}},\qquad
W_{\text{gated}}=g(d)\,W(I_1,J)
$$

**Sign convention (important):** $d$ is an *integrity* field, not a damage
amount. $d=1$ is intact ($g=1$, full stiffness) and $d\to0$ is fully broken
($g\to g_{\min}$); the app initializes `d` $=1$ everywhere and damage grows by
$d$ *decreasing*. (`latex/instabilities.tex` calls the same field $\alpha$.)
$d$ is a genuine solved DOF (not an algebraic function of $I_1$), $g_{\min}=$
`gMin` is a residual-stiffness floor blended in smoothly to avoid a
non-differentiable kink, $\kappa_D=$ `kappaD`, $w_{\text{crit}}=$
`critEnergyD`. Unlike §2a, $g(d)$ multiplies the **whole** energy density —
deviatoric part *and* volumetric penalty $\mu_2(J-1)^2$. See §3b for the phase
field's own energy terms.

**(c) No gating** — **Compression** uses the same softening filling but with
`soften=false`, so $\phi\equiv1$: the intact material of §1 with no switch and
no damage field, just the §3c viscous term. Note the *postprocessing* block of
that filling still evaluates $\phi(I_1,I_c)$ unconditionally and reports it in
the `phi` global integral, so in a compression run `phi` is a pure diagnostic of
how far $I_1$ sits from `Ic` — it gates nothing.

---

## 3. Regularization

**(a) Gradient regularization of $I_1$** — Necking only, optional
(`regularization` template flag, enabled by the app when `regL`$>10^{-8}$):

$$
E_{\text{reg}}=\tfrac12\,g_{\text{reg}}\,\|\nabla_0 I_1\|^2,\qquad
g_{\text{reg}}=\ell^2\,\frac{\mu_1}{2\epsilon},\qquad
\|\nabla_0 I_1\|^2=G^{cb}(\partial_c I_1)(\partial_b I_1)
$$

$\ell=$ `regL`; the prefactor $\mu_1/2\epsilon$ is the curvature of the
softening switch. Sets the width of the necking band. $\partial_c I_1$ is taken
with the full product rule on $I_1=G^{ab}C_{ab}$, i.e. including the derivative
of the reference metric ($\partial_c G^{ab}$, built from the basis-function
Hessians), so a curved/non-uniform reference mesh is handled consistently.

**(b) Phase-field's own regularization** — Fracture only, always active
(intrinsic to the damage DOF, not an option):

$$
E_{\text{damageSurface}}=\kappa_D(1-d)+\tfrac12\gamma_D\|\nabla_0 d\|^2,\qquad
\gamma_D=\tfrac12\kappa_D\,\ell_D^2\ (\ell_D=\texttt{lenshD})
$$

With the §2b convention ($d=1$ intact) the term $\kappa_D(1-d)$ *grows* as $d$
decreases: it is the energy price of creating damage, i.e. the driving term of
the surface energy. To it are added a relaxation term
$\tfrac12\lambda_D(d-d_0)^2$ ($\lambda_D=$ `lambdaD`) penalizing the change in
$d$ between load steps, and an irreversibility penalty
$\tfrac13\kappa_{\text{reheal}}(d-d_{\min})^3$ ($\kappa_{\text{reheal}}=$
`penaltyRehealD`), switched on only where $d>d_{\min}$, which softly forbids $d$
from rising back above its historical minimum $d_{\min}$ (`dmin` node aux field)
— i.e. forbids healing. This plays the same conceptual role as (a) — setting a
length scale for the localized band — but through a real field, not a gradient
penalty on an algebraic switch.

**(c) Viscous relaxation** — present in **Compression and Necking**, $\propto1/\Delta t$:

$$
E_{\text{visc}}=\frac{\eta\,j_0}{2\Delta t}\,(C-C_0):C_0^{-1}(C-C_0)C_0^{-1}
$$

$\eta=$ `viscosity`. It penalizes the *rate* of change of the metric — an
incremental viscous regularization, not a static one — and is what makes the
relaxation loop of Part 2 meaningful ($E_{\text{visc}}\to0$ marks a relaxed
state at fixed load).

Two code details worth knowing:

- $C_0,j_0$ come from the previous iterate's displacements evaluated on the
  **current** target: $x_0=x_S(\lambda_{\text{now}})+U_0$. So the affine part of
  the load increment is not itself penalized; only the deviation of $U$ from
  $U_0$ is.
- **Fracture has no viscous term.** Its Rayleighian is purely
  elastic + damage; the metric-rate tensors are still computed in the filling but
  no longer enter the returned energy, and the app registers no `ViscousEnergy`
  global integral, so there `RayleighianElastic == Rayleighian`. The
  `viscosity` parameter is simply ignored by that app.

---

## 4. Boundary conditions

All three simulations pin the **outer** annulus border (`Xmax`) to its
stretched target position with a Dirichlet condition on the displacement,
hardwired in each `main` (`setBoundaryCondition("Ux"/"Uy", MAxis::Xmax, 0.0)`;
there is no run-time switch for the tether):

$$
U_x=U_y=0\quad\text{on }X_{\max}\quad\Longrightarrow\quad x=x_S\text{ there.}
$$

So the outer border rigidly follows the driven configuration $x_S$ of §5
(shrinking in Compression, growing in Necking/Fracture), while the **inner**
border (`Xmin`) is left free (traction-free — no condition is imposed on it, and
no external load is applied anywhere). The interior displacement field is what
the Newton solve resolves. The damage DOF `d` carries no boundary condition.

---

## 5. Loading (stretch ramp)

The driven coordinates are an affine isotropic scaling of the reference about
the origin (`setStretchedCoordinates`, `Physics.cpp`):

$$
x_S=\lambda\,X,\qquad \lambda=\texttt{stretchRatio}.
$$

- **Necking / Fracture** — monotonic tension, capped by `maxStretch`:

$$
\lambda=\min(1+\dot\epsilon\,t,\ \lambda_{\max}),\qquad
\dot\epsilon=\texttt{stretchSpeed},\ \lambda_{\max}=\texttt{maxStretch}.
$$

- **Compression** — monotonic compression, uncapped (`maxStretch` unused):

$$
\lambda=1-\dot\epsilon\,t.
$$

Each app writes the current $\lambda$ into the `stretchRatio` parameter next to
the call, purely so that diagnostics can read it back.

---

## 6. Parameters and defaults

Defaults as declared in `Params::DefaultValues` (`Physics.h`). Any of them can
be overridden on the command line or from a config file
(`ProcessParameters`: config file + command-line overrides, or command line
alone); each run dumps its resolved values to `<prefix>_config.txt`.

| parameter | default | meaning | used by |
|---|---|---|---|
| `materialModel` | `Neohookean` | `Neohookean` / `Ogden` / `Gent` (§1) | all |
| `lame1` $\mu_1$ | 1.0 | shear modulus | all |
| `lame2` $\mu_2$ | 1000.0 | volumetric penalty $(J-1)^2$ | all |
| `ogdenW1`, `ogdenW2` | 0.45, 0.50 | Ogden shear split (§1c) | Ogden only |
| `Jm`, `glock` | 100.0, 0.01 | Gent lock-up (§1b) | Gent only |
| `thickness`, `meshH` | 0.20, 0.005 | annulus wall and mesh size | all |
| `Ic`, `IcNoise`, `eps` | 2.8, 0.03, 0.10 | softening switch (§2a) | Necking (diagnostic elsewhere) |
| `regL` $\ell$ | 0.005 | gradient regularization (§3a) | Necking |
| `kappaD`, `critEnergyD` | 0.1, 0.16 | $\kappa_D$, $w_{\text{crit}}$ (§2b) | Fracture |
| `lenshD` $\ell_D$ | 0.05 | crack width (§3b) | Fracture |
| `lambdaD`, `penaltyRehealD` | 1.0, 2.0e3 | damage relaxation / irreversibility (§3b) | Fracture |
| `gMin` | 1e-2 | residual stiffness floor (§2b) | Fracture |
| `viscosity` $\eta$ | 0.01 | viscous relaxation (§3c) | Compression, Necking |
| `stretchSpeed`, `maxStretch` | 1.0, 2.0 | load ramp (§5) | all / tension only |
| `deltaT`, `maxTime` | 1e-3, 3.0 | time stepping | all |
| `relaxTol`, `maxRelaxIters` | 1e-4, 150 | relaxation loop | Compression, Necking |
| `bucklingTol`, `bucklingGrowth` | 1e-3, 3.0 | onset detection | diagnostics |
| `postBucklingSteps` | 4 | steps to run past the onset | Compression |
| `solMaxIters` | 100 | Newton iterations | all |
| `prefix`, `outEvery`, `outputDebug` | `ring`, 1, false | output control | all |

Solver (`CreateSolver`, `Utils.cpp`): MUMPS direct linear solver inside
Newton–Raphson, absolute residual and solution tolerances $10^{-8}$, energy
line search on the `Rayleighian` global integral.

Per-element diagnostics carried on `elemAuxF` for every app (written to the VTK
output): `Rayleighian`, `RayleighianElastic`, `ViscousEnergy`, `J`, `Im2` ($I_1$),
`phi`, `NoisyIc`, `MeshQuality`.

---

# Part 2 — How each simulation assembles the pieces

## Compression (`ProblemRingCompression.cpp`)

- **Basis**: Lagrangian (order 1). DOFs `Ux,Uy`; node aux `xR,yR,xS,yS`.
- **Material**: any of the three (§1), via `materialModel`, with
  `soften=false` and `regularization=false` — bulk energy only (§1) plus the
  §3c viscous term. No §2 gating, no §3a/§3b regularization.
- **Border**: Dirichlet on `Xmax` (§4).
- **Loading**: compression, uncapped (§5).
- **Time stepping**: runs a **relaxation loop** of up to `maxRelaxIters` Newton
  solves per load step, re-basing $U_0\leftarrow U$ before each solve and
  accepting the step once
  `ViscousEnergy < relaxTol · max(|RayleighianElastic|, 1e-12)` (quasi-static
  limit at fixed load). `analyzeSolution` detects the buckling onset and the run
  stops `postBucklingSteps` after it — this stop is unique to this app.
- **Non-convergence**: $\Delta t$ is cut by 1.25 (and Newton's iteration cap
  raised tenfold if the same step fails twice without improving), the state is
  reset to $U_0$, and the run aborts if $\Delta t<10^{-7}$. Same in all three
  apps.

## Necking (`ProblemRingNecking.cpp`)

- **Basis**: subdivision surfaces (order 2), so the gradient term of §3a is
  resolvable. DOFs `Ux,Uy`; node aux `xR,yR,xS,yS`.
- **Material**: any of the three (§1), selected via `materialModel`.
  `regularization` (§3a) auto-enabled when `regL`$>10^{-8}$.
- **Gating**: $\phi(I_1,I_c)$ softening switch (§2a), always on.
- **Border**: Dirichlet on `Xmax` (§4).
- **Loading/stepping**: stretch capped at `maxStretch` (pure tension study),
  with the **same relaxation loop as Compression** (`relaxTol`,
  `maxRelaxIters`). It has no post-buckling stop: the run goes to `maxTime`
  (or until $\Delta t$ collapses).

## Fracture (`ProblemRingFracture.cpp`)

- **Basis**: Lagrangian (order 1). Carries a third DOF `d` (damage/integrity,
  §2b) and a fifth node aux field `dmin` (historical minimum of $d$); both are
  initialized to 1 (fully intact).
- **Material**: same three (§1), but the softening switch of §2a is fully
  replaced by the **damage phase field** $d$ (§2b), with its own Ginzburg–Landau
  surface energy, relaxation and irreversibility terms (§3b). All materials are
  gated by $g(d)$ here, deviatoric and volumetric parts alike.
- **Border**: Dirichlet on `Xmax` (§4); no condition on `d`.
- **Loading/stepping**: stretch capped at `maxStretch`; **one Newton solve per
  load step**, no relaxation loop and no viscous term (§3c), with the Newton
  iteration cap raised to 1000. $U_0,d_0$ are re-based once per load step, so
  the relaxation term of §3b measures the change in $d$ over one load step.
  After each converged step, $d$ is clamped $\ge0$ and
  $d_{\min}\leftarrow\min(d,d_{\min})$ to enforce irreversibility going forward.

---

`analyzeSolution` (`Utils.cpp`, all three apps) never changes any energy term
above — it postprocesses the converged border into the per-step diagnostics and
flags the buckling/creasing onset:

- `<prefix>_border_inner_<step>.csv` / `_border_outer_<step>.csv` — the border
  nodes gathered on rank 0 and sorted by material arc length, with reference,
  driven and deformed positions and $\Delta r=r-\bar r_S$.
- `<prefix>_thickness_<step>.csv` — $r_{\text{in}}(\theta)$,
  $r_{\text{out}}(\theta)$ and the wall thickness on a 720-point angular sweep,
  by ray-casting the deformed border polylines from the origin (valid while each
  border stays star-shaped about the origin).
- `<prefix>_instability.csv` — one row per step: mean radii, excess length
  $\varepsilon=L_{\text{def}}/L_{\text{smooth}}-1$ per border, RMS and peak
  undulation amplitude, dominant Fourier mode and wavelength, a
  `buckling`/`creasing`/`smooth` label, mesh quality, inverted-element count,
  border self-intersection flags and min/max thickness.
- Onset detection: primary trigger is a relative jump (past `bucklingGrowth`) of
  the RMS or peak amplitude measured against its value one *load* window
  (0.01 in stretch ratio) earlier, so the same physical event fires at the same
  load whatever $\Delta t$ is; backups are the $\varepsilon$ jump and border
  self-intersection. Element inversion is logged but never latches the onset.
  The onset step is decided on rank 0 and broadcast, so the stop decision in
  Compression is collective.

> **Caveat for the tension runs.** The onset machinery is written for
> compression: the load coordinate it uses internally, and the `stretch_ratio`
> column it writes, are both computed as $1-$`stretchSpeed`$\cdot t$
> irrespective of the app. In Necking and Fracture the applied stretch is
> $1+$`stretchSpeed`$\cdot t$ (§5), so in those runs that column is not the
> applied $\lambda$, and the load-lagged amplitude baseline is looked up on the
> wrong side of the current load. The border/thickness CSVs and the amplitude,
> mode and thickness columns are unaffected.

---

# Part 3 — Possible origins of cECM fracture

This part reads the three simulations of Part 2 as a **minimal, idealized model
for screening elastic instabilities**: the annulus is the cross-section of the
early, approximately tubular heart, and the aim is not to reproduce the in-vivo
cECM shape but to isolate — cheaply and in a controlled way — the mechanical
instabilities a thick hyperelastic ring can undergo under the cyclic loading of
the heartbeat. Mechanically the ring is loaded by the surrounding tissue: the
outer boundary is dragged in and out while the inner (lumen-facing) surface is
free — exactly the Dirichlet-tethered annulus of Part 1 (§4), driven by the
stretch ramp of §5. The schematic
`latex/figures/annulus_model_figure_dirichlet.png` summarizes the geometry and
the three routes. The question this part addresses is: **through which
instability does that loading first produce a localized, matrix-tearing
defect?** Three distinct routes are available in the model, and each is the
physical interpretation of one of the three simulations of Part 2:

| route | loading | gating mechanism | simulation |
|---|---|---|---|
| **creasing** | compression ($\lambda<1$) | none (intact $W$) | Compression (§ Part 2) |
| **necking** | tension ($\lambda>1$) | algebraic softening $\phi(I_1)$ (§2a) | Necking |
| **fracture** | tension ($\lambda>1$) | phase-field damage $g(d)$ (§2b) | Fracture |

All three share the same bulk material (§1) and the same free-inner /
tethered-outer geometry (§4); they differ only in the sign of the loading and in
how — or whether — the stored energy is allowed to collapse locally. The
sections below give the minimal mathematical statement of each (Gent omitted:
only Neo-Hookean §1a and Ogden §1c are considered), then the analytical
stress–strain characterization, and then read off the numerical behavior from
the instability gallery. The prose counterpart of this part, with figures, is
`latex/instabilities.tex`.

## 3.1 Mathematical description of the three mechanisms

Every simulation minimizes a Rayleighian of the common form

$$
\mathcal R[U(,d)] = \underbrace{\int_{\Omega_0} \widehat W\, j_R\,\mathrm dV}_{\text{stored energy}}
\;+\; \underbrace{\frac{\eta\,j_0}{2\Delta t}\!\int_{\Omega_0}\!(C-C_0){:}\,C_0^{-1}(C-C_0)C_0^{-1}\,\mathrm dV}_{E_{\text{visc}}\ \text{(§3c; Compression and Necking only)}}
$$

subject to the Dirichlet tether on $X_{\max}$ (§4). What changes between the
three routes is the *gated* energy density $\widehat W$ and any accompanying
regularization / extra DOF. The intact density $W(I_1,J)$ is one of

$$
W_{NH}=\mu_1\big(I_1-n-2\ln J\big)+\mu_2(J-1)^2
\qquad\text{(Neo-Hookean, §1a)}
$$

$$
W_{O}=\tfrac{\mu_1^O}{2}(I_1-n)+\tfrac{\mu_2^O}{4}\big(I_1^2-2J^2-n\big)
-\tfrac{\mu_3^O}{2}\Big(\tfrac{I_1}{J^2}-n\Big)-\mu_\Sigma\ln J+\mu_2(J-1)^2
\qquad\text{(Ogden, §1c)}
$$

with the shear split $\mu_1^O=2w_1\mu_1,\ \mu_2^O=w_2\mu_1,\
\mu_3^O=-2w_3\mu_1$ (reference weighting $w_1=0.45,\ w_2=0.50,\ w_3=0.05$).
Ogden with the $\alpha=4$ term switched on is **strain-stiffening**;
Neo-Hookean is its $w_1{=}1,w_2{=}0$ limit. This is the single material
difference that drives the Neo-Hookean-vs-Ogden comparison of §3.2–§3.3.

**Creasing (compression, intact material).** No gating: $\widehat W = W$ of
§1, with `soften=false` so $\phi\equiv1$ and no damage field. Loading is
monotonic compression, $\lambda=1-\dot\epsilon\,t<1$ (§5). The instability is
purely *geometric/kinematic* — the free inner surface is the most compressed
material (Part 2 compression note, and `compression_instability.md` §2), and
above a critical hoop compression the axisymmetric state loses uniqueness and
the surface folds onto itself. There is no material failure in the energy: a
crease is self-contact of an intact, fully elastic boundary. Formally the onset
is the first $\lambda$ at which the incremental bifurcation determinant
$D_n(\lambda)=0$ (see `compression_instability.md` §5; the scripts that evaluate
it and compare against the simulated thresholds live in `docs/solvers/`).

**Necking (tension, algebraic softening).** The deviatoric part of $W$ is
gated by the smooth switch of §2a,

$$
H=\frac{1}{1+e^{-(I_1-I_c)/\epsilon}},\quad \phi=1-H,\qquad
\widehat W=\phi\,W_{\text{shear}}(I_1,J)+\mu_2(J-1)^2,
$$

so that once the first strain invariant $I_1$ crosses the per-element threshold
$I_c$ the shear stiffness is erased ($\phi:1\to0$) while the volumetric penalty
is retained. $I_c$ carries multiplicative noise ($I_c(1+u)$, `NoisyIc`), and
this symmetry-breaking is what *seeds* the neck. The band width is set by the
gradient regularization of §3a,

$$
E_{\text{reg}}=\tfrac12 g_{\text{reg}}\|\nabla_0 I_1\|^2,\qquad
g_{\text{reg}}=\ell^2\frac{\mu_1}{2\epsilon},\quad \ell=\texttt{regL},
$$

which prevents the softened region from collapsing to a mesh-width line.
Physically: under tension the matrix thins locally, that thinning raises $I_1$,
which softens the material further — a runaway that concentrates strain into a
narrow necked ligament. It is a *diffuse* softening localization, not yet a
crack: the material is degraded but still connected.

**Fracture (tension, phase-field damage).** The softening switch is replaced by
a genuine phase field $d\in[0,1]$ ($d=1$ intact, $d=0$ broken) that multiplies
the *whole* energy,

$$
\widehat W = g(d)\,W(I_1,J),\qquad
g(d)=g_{\min}+(1-g_{\min})\frac{d^2}{d^2+s(1-d)(2-d)},\quad s=\frac{\kappa_D}{w_{\text{crit}}},
$$

and carries its own Ginzburg–Landau surface energy, relaxation and
irreversibility terms (§3b),

$$
E_{\text{damage}}=\int_{\Omega_0}\!\Big[\kappa_D(1-d)+\tfrac12\gamma_D\|\nabla_0 d\|^2
+\tfrac12\lambda_D(d-d_0)^2+\tfrac13\kappa_{\text{reheal}}\langle d-d_{\min}\rangle^3\Big]j_R\,\mathrm dV,
$$

with $\gamma_D=\tfrac12\kappa_D\ell_D^2$ ($\ell_D=\texttt{lenshD}$) setting the
crack width and the last term (active only where $d>d_{\min}$) forbidding
healing. Unlike necking's $\phi(I_1)$ — an *instantaneous algebraic function* of
the current strain — $d$ is a solved field with memory: once $d\to0$ the
stiffness is gone permanently and the two faces of the crack separate. This is
the only one of the three routes that produces an actual topological break of
the annulus.

The progression across the three is therefore one of increasing irreversibility
and localization: **creasing** (reversible geometric fold of intact material) →
**necking** (irreversible-in-practice diffuse softening, still connected) →
**fracture** (sharp, permanent, topology-changing crack).

## 3.2 Stress–strain characterization

Before running anything, the three mechanisms can be read off a one-dimensional
characterization of the same annulus. The scripts live in `stress-strain/`
(numpy only, no hiperlife):

- `materials.py` — the §1 energies and the two gates of §2 re-implemented on the
  isochoric path $(\lambda_t,1/\lambda_t)$, $J\equiv1$. Returns the gated hoop–radial
  Cauchy stress difference
  $\sigma_{\theta\theta}-\sigma_{rr}=\lambda_t\partial_{\lambda_t}W-\lambda_r\partial_{\lambda_r}W$
  in units of $\mu_1$. The damage gate is not solved pointwise but tabulated
  against $W$ by marching the §3b energy (degradation + $\kappa_D(1-d)$ +
  relaxation $\tfrac12\lambda_D(d-d_0)^2$) along the load ramp and taking the
  minimizing $d$ at each step — which is why the resulting drop is slightly
  smoother than a pure quasi-static minimum.
- `plot_material_stress_strain.py` → `material_stress_strain.png` — the
  *pointwise* material response, $\lambda$ applied directly as the local
  stretch: no ring, no radial integration, no thickness dependence.
- `plot_dirichlet_stress_strain.py` →
  `dirichlet_stress_strain_{midradius,inner,outer}_th{010,020,035}.png` — the
  *ring* response with the boundary conditions of §4.

The ring solve is explicit rather than iterative. Exact incompressibility plus
the outer Dirichlet condition $r(R_{\text{out}})=\lambda R_{\text{out}}$ fix the
whole radial map,

$$
r_{\text{in}}=\sqrt{(\lambda R_{\text{out}})^2-(R_{\text{out}}^2-R_{\text{in}}^2)},\qquad
r(R)=\sqrt{r_{\text{in}}^2+R^2-R_{\text{in}}^2},\qquad \lambda_t=r/R,
$$

and the hoop stress follows by integrating radial equilibrium
$\mathrm d\sigma_{rr}/\mathrm dR=(\sigma_{\theta\theta}-\sigma_{rr})\,R/r^2$
outward from the traction-free inner border ($\sigma_{rr}(R_{\text{in}})=0$).
Two consequences matter for the simulations:

1. **The local stretch exceeds the imposed $\lambda$ near the free inner
   surface** (area conservation), so both gates fire *there* first: the tensile
   mechanisms nucleate at the lumen-facing border and only then spread outward —
   which is exactly where the simulated defects of §3.3 localize. Geometry, not
   the constitutive law, selects the site.
2. Under compression the hole closes at
   $\lambda_{\text{close}}=\sqrt{1-(R_{\text{in}}/R_{\text{out}})^2}$ (0.6 for
   `thickness` $=0.20$, 0.76 for 0.35), where the incompressible branch
   terminates with a diverging hoop stress.

Both figures share the same 1×3 layout — **intact** (compression branch)
$|$ **necking** $\phi(I_1)W$ $|$ **fracture** $g(d)W$ (both tension) — and the
same material set. The three qualitative readings:

- **Intact / creasing.** The compressive hoop stress deepens monotonically with
  no loss of monotonicity: there is no material instability in this branch,
  consistent with creasing being a *geometric* bifurcation of an otherwise
  stable state (§3.1). Strain-stiffening makes Ogden's compressive stress
  magnitude *larger* than Neo-Hookean's at the same $\lambda$.
- **Necking.** The stress rises, peaks, then falls steeply as $\phi$ erases the
  shear stiffness. The descending branch *is* the loss of monotonicity that
  localizes the neck. In the ring solve at mid-radius, `thickness` $=0.20$, the
  peak sits near $\lambda\approx1.30$ ($\sigma_{\theta\theta}/\mu_1\approx2.6$)
  for Neo-Hookean and slightly later and higher for Ogden ($\approx1.31$,
  $\approx2.8$); pointwise (no ring) both peaks move out to
  $\lambda\approx1.37$–$1.38$.
- **Fracture.** The stress climbs to a sharp peak at the onset of damage
  ($\lambda\approx1.19$, $\sigma_{\theta\theta}/\mu_1\approx1.75$ for the same
  ring probe) and then decays as $g(d)$ collapses. The peak marks the load at
  which the crack initiates; it is reached earlier than the necking peak,
  i.e. damage bites before geometric softening does at these parameters.

In every column Ogden reaches its instability at a slightly higher stress and
slightly higher stretch than Neo-Hookean — the one-dimensional signature of the
blunting seen morphologically in §3.3 — but the difference is small and the
ordering never changes. Two bookkeeping notes when comparing these curves to a
run:

- The gate parameters annotated on the figures are the *figure's* values, taken
  partly from `materials.py` and partly overridden in the plot scripts:
  $I_c=2.8$, $\epsilon=0.10$ (both matching the `Physics.h` defaults) but
  $\kappa_D=0.5$, $g_{\min}=10^{-3}$, $\lambda_D=3.0$, against the
  `Physics.h` defaults $\kappa_D=0.1$, $g_{\min}=10^{-2}$, $\lambda_D=1.0$
  (§6). Peak *positions* are therefore indicative for the fracture column, not
  a prediction of a given run.
- `materials.py` defines three Ogden weightings, $(0.60,0.40)$, $(0.45,0.50)$
  and $(0.00,0.50)$, but both plot scripts currently draw only the reference
  $(0.45,0.50)$ next to Neo-Hookean (the other two are skipped). The
  `latex/instabilities.tex` caption still says "three Ogden weightings".

## 3.3 Numerical results — Neo-Hookean vs. Ogden

The final-state gallery is `latex/figures/instabilities_overall.png`: a 2×3
grid, top row **Neo-Hookean**, bottom row **Ogden**, columns
**creasing / necking / fracture**. Arrows mark the loading — inward
(compression) for creasing, outward (tension) for necking and fracture. All six
runs share the same thick annulus (`thickness`$=0.20$) and reach comparable load
levels.

The two readings the gallery supports:

**The route and the site are set by the loading and the gating, not by the
material.** Each column shows the *same* location — the free, most-strained
inner surface — failing through a different physical channel:

- **Creasing (column 1).** The free inner surface folds inward into sharp,
  self-contacting radial creases while the outer border stays circular; the
  lumen becomes a polygon with a handful of inward spikes.
- **Necking (column 2).** Under tension the whole wall thins into a much
  thinner ring whose inner border carries many small-amplitude undulations —
  diffuse localization, no disconnection.
- **Fracture (column 3).** The ring breaks into disconnected segments along a
  few discrete radial cracks that run through the full wall thickness.

**The constitutive law changes only how the defect looks, not which one occurs
or where.** Both rows produce the same three morphologies, nucleating from the
inner boundary in every case. What differs between Neo-Hookean and
strain-stiffening Ogden is the finer detail — how sharp or diffuse the fold is,
how regular the pattern is around the ring, the number of creases or cracks, and
the load level at which it sets in (Ogden slightly later, consistent with the
higher peak stresses of §3.2). The qualitative picture is therefore mainly set
by geometry, loading and softening type, with the material playing a secondary
role.

This is also what the quantitative creasing threshold shows: sweeping
`thickness` and recording the compression at onset gives two curves (Neo-Hookean
and Ogden, `latex/figures/creasing_neohookean_ogden_cyclic.png`) that sit close
together and rise monotonically with thickness — from $\approx20\%$ compression
at `thickness` $=0.35$ to $\gtrsim50\%$ at $0.10$. The analytical counterpart
and the comparison against these simulated thresholds are in
`compression_instability.md` and `docs/solvers/`.

## 3.4 Instabilities — summary description

- **Creasing** — a compressive surface instability of the free inner border of
  the intact annulus (Compression app, no gating). The most-compressed material
  at $R=a$ folds onto itself once the hoop compression exceeds the critical
  value; reversible in principle, purely elastic, no material degradation. It is
  the analogue of Biot/crease instabilities of a compressed soft half-space,
  restricted here to a finite-thickness ring.

- **Necking** — a tensile softening-localization instability (Necking app,
  §2a + §3a). Noise in the failure threshold $I_c$ seeds a band where
  strain-driven softening runs away, thinning the wall into a diffuse necked
  ligament of width set by $\ell=$`regL`. The material is degraded but still
  connected — a precursor to, not yet, a crack.

- **Fracture** — a tensile phase-field crack (Fracture app, §2b + §3b). A real
  phase field $d$ with surface energy, length scale $\ell_D=$`lenshD` and
  irreversibility drops from $d=1$ to $d\to0$ along a localized band,
  permanently removing stiffness and separating the annulus into disconnected
  pieces. This is the only route that changes the topology of the tissue.

For the embryonic cECM these map to three candidate origins of observed matrix
defects: compressive luminal folding during systole (**creasing**), tensile
thinning/localization during diastolic loading (**necking**), and outright
tearing once a damage threshold is exceeded (**fracture**) — with a
strain-stiffening matrix somewhat more resistant to all three than a neo-Hookean
one, though the choice of route and its location are set by geometry and loading
rather than by the constitutive law.
