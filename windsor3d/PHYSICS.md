# windsor3d (user) — Physics in Brief

Concise physics reference for the AutoCFD5 Case 1 (Windsor squareback) WMLES setup.
This is the cleaned-up rewrite of `examples/turbulence/windsor3d_refined`, produced
through the OpenLB agent roster (physics / numerics / geometry review). For how to
build, run and troubleshoot, see [README.md](README.md).

## 1. What is being solved
Incompressible external aerodynamics of the Windsor squareback body + 4 mounting
pins in a parallel-walled wind tunnel at 2.5° yaw, by **wall-modelled LES** on a
**two-level cell-centred refined** D3Q19 lattice. Target: drag / lift / side-force
coefficients and the wake structure, vs the Loughborough experiment.

| Quantity | Value | Note |
|---|---|---|
| Freestream U∞ | 40 m/s | inlet velocity |
| Reynolds number | 2.9 × 10⁶ | **defined on the vehicle length 1.044 m** |
| `charPhysLength` (converter) | **1.044 m** | vehicle length = the Reynolds length |
| Kinematic viscosity ν | **1.44 × 10⁻⁵ m²/s** | = real air at ~15 °C; gives Re=2.9e6 exact |
| Moment ref length `L_REF` | 0.6375 m | wheelbase — **moments only**, not Re |
| Force ref area `A_REF` | 0.112 m² | frontal area, for coefficients |
| Air density ρ | 1.2 kg/m³ | isothermal |
| Reference probe | (−2.0, 0, 1.3) m | freestream normalisation point |

> ✅ **Length-scale clash resolved.** The previous case fed the converter
> `charPhysLength = 0.6375` (wheelbase) with Re=2.9e6, giving ν=8.79×10⁻⁶ — i.e. it
> ran Re=4.75×10⁶ on the real vehicle length (64 % too turbulent, air 0.61× too
> thin). The Reynolds number in the workshop is defined on the **vehicle length
> 1.044 m**; the wheelbase 0.6375 m is only the pitching-moment reference. This
> rewrite uses `charPhysLength = 1.044`, ν = 40·1.044/2.9e6 = **1.44×10⁻⁵** (≈ real
> air), so Re = 2.9×10⁶ is exact. `RESOLUTION` is now voxels across 1.044 m.

## 2. Domain and boundary conditions
Parallel-walled tunnel, 11 m long (x ∈ [−5, 6] m), 1.92 m wide, 1.32 m high.
Body nose x≈−0.56, base x≈+0.48; floor z=0, centreline y=0.

| Material | Region | Condition |
|---|---|---|
| 1 | fluid bulk | WMHRR-LES bulk dynamics |
| 2 | scratch shell | (rename scratch) |
| 3 | inlet (x=−5) | `InterpolatedVelocity` (ramped) |
| 4 | outlet (x=+6) | **`InterpolatedConvection`** (non-reflecting, CHANGE 2) |
| 5 | ground floor | Bouzidi + **turbulent wall model** (grows the BL) |
| 6 | ceiling + sides | `FullSlip` (frictionless / inviscid walls) |
| 7 | body | plain **BounceBack** (validated force path) |
| 8 | pins | plain **BounceBack** |

Only the ground is no-slip with a wall model (matches the experiment: the floor BL
grows while the tunnel walls are treated inviscid). The **outlet is now a convective
(Sommerfeld) boundary** instead of a hard pressure Dirichlet — this lets wake
pressure pulses leave instead of reflecting (see §6). Mean density is held by
`stripeOffDensityOffset` each step, so dropping the pressure anchor is fine.

The **body stays plain bounce-back**: the momentum-exchange force functor
(`SuperLatticePhysBoundaryForce3D`) is validated on bounce-back cells, and there is
no in-tree example computing drag on a Bouzidi boundary. A wall model on the body
was *not* used because the force functor double-counts WM-modified populations
(~100× spurious force). Bouzidi-on-body is a documented phase-2 improvement once the
force path is verified (see README).

## 3. Numerics — why τ stays at 0.5
- **Converter**: `UnitConverterFromResolutionAndLatticeVelocity`, RES=218 →
  **dx₀ ≈ 4.79 mm**, dt₀ ≈ 6.0×10⁻⁶ s, **lattice Mach ≈ 0.07** (u_lat = 0.04).
- **Relaxation time τ₀ ≈ 0.50001.** This is not a tuning choice — it is forced:
  for this converter `ν_lat = u_lat·N/Re` and `τ = 0.5 + 3·ν_lat`, so reaching even
  τ = 0.52 at Re=2.9×10⁶ would need N ≈ 10⁵–10⁶ voxels across the body (µm-scale
  dx) or a supersonic lattice velocity. **A molecular τ of 0.52–0.55 is physically
  unattainable at this Re.** Bulk τ ≈ 0.5 with essentially zero molecular
  dissipation is intrinsic to high-Re WMLES; stability comes from the collision
  operator + SGS eddy viscosity + acoustic treatment, **not** from raising bulk τ.
- **Collision = regularised HRR** (Hybrid Recursive-Regularised), wrapped by a
  Smagorinsky effective-ω. `setTurbulentWallModelDynamics` installs `WMHRRdynamics`
  = third-order equilibrium + `LocalSmagorinskyEffectiveOmega<collision::HRR>`. HRR
  rebuilds the full non-equilibrium from the Hermite projection of the strain-rate
  tensor each step — a **complete regularisation** that projects out the
  ghost/non-hydrodynamic modes that make plain BGK diverge at τ→0.5. This is the
  right operator here; MRT was rejected (no WMHRR-MRT variant exists in this tree and
  it gains nothing at τ→0.5) and WALE was rejected (its in-tree kernel is unwired to
  the WMLES setter and has a tensor-accumulation bug).
- **HRR hybrid weight** `CONST_HRR_HYBRID = 0.99`: 99 % moment-recovered stress +
  1 % FDM strain-rate stress (`FDMstrainRateTensorPostProcessor`) for a little extra
  dissipation.
- **SGS = Smagorinsky, C_s = 0.10** (lowered from 0.17). C_s=0.17 over-dissipated the
  attached shear yet under-damped the separating wake shear layer; the near-wall
  stress is owned by the wall model, not the SGS, so a lower constant is appropriate
  for bluff-body wakes.
- **Wall model**: Spalding profile, sample at 3.5 cells, wall at 0.5 cell, no van
  Driest; needs `OVERLAP ≥ 4` (set to 5). On the ground it is wired
  `setTurbulentWallModelDynamics(...,1)` (bulk) + `setTurbulentWallModel(...,5,&tunnel)`
  feeding `U_TAU`/`Y1` back into the regularised bulk.

## 4. Grid refinement (two levels, Rohde cell-centred coupler)
The AutoCFD5 **baseline g2 grid** is 2.4 mm on the body + near-wake and coarser in
the far wake — so a clean **two-level** scheme matches it directly:

- **L0** (coarse): dx ≈ **4.79 mm**, full tunnel, split by `splitFractional` into 6
  cuboids so one cuboid exactly matches the refinement box.
- **L1** (fine): dx ≈ **2.39 mm** (factor 2, = g2 baseline), box
  **x[−0.7, 2.0] × y[±0.45] × z[0, 0.5] m** covering the body + near wake. The y/z
  extents were widened (±0.45, 0.5) so the side/roof shear layers sit *inside* L1 and
  are not clipped by the coarse↔fine interface. The far wake (x > 2.0) stays on L0
  (≈ g2's 4.8 mm far-wake) — no refinement wasted on the bulk freestream.
- Per coarse step: `coarse.collide → C2F coupler → fine collideAndStream ×2 →
  coarse stream → F2C coupler`. τ is rescaled per level by
  `convectivelyRefineUnitConverter` (dt ∝ dx); the rohde coupler restriction is
  conservative (averages the 2ᵈ fine children back to the coarse cell).
- The L1 `prepareGeometry` prints `[SuperGeometry3D] error!` — this is **benign**:
  `checkForErrors` scans the padding ring, and the refined block's frontier fluid
  cells (which the coupler *requires*) legitimately abut material-0 padding at the
  coarse↔fine interface. `sphere3d` has the identical structure. We call
  `checkForErrors(false)` and log an explanatory info line. (A 3rd level for the g3
  fine grid is future work.)

## 5. Coefficients and probe
`C = F / (½ρU∞²·A_REF)` for drag (x), side (y), lift (z), with the
momentum-exchange force summed over materials {7, 8} on **L1** (the body lives in the
fine region). Probe at (−2, 0, 1.3) m reports freestream u and p (AutoCFD5
normalisation convention). Moments (not yet integrated) would use `L_REF = 0.6375`.

## 6. Stability history and the acoustic fix
The predecessor case NaN'd at physT ≈ 0.09 s (30 % in). The signature — monotonic
`maxCFL` growth (0.12→0.24→NaN) with a bounded ±1000 Pa oscillation at the
freestream probe, while bulk viscosity was high — is a **trapped acoustic mode**
reflecting between the velocity inlet and the *hard pressure outlet*, period ≈ the
domain acoustic transit. The fixes in this rewrite, in order of leverage:
1. **Convective (non-reflecting) outlet** — the primary structural fix; lets the
   acoustic/wake energy leave instead of resonating.
2. **Lower lattice Mach** (u_lat 0.05→0.04, Ma≈0.07) — shrinks the acoustic source
   amplitude (compressibility error ∝ Ma²).
3. **Lower C_s** (0.17→0.10) — the wake shear layer (where C_D sign-flipped) is the
   instability *seed*; this damps it without over-dissipating attached flow.
4. Correct length scale (lower true Re 4.75e6→2.9e6) also slightly eases stability.

Retained startup machinery (from the predecessor): quiet start (u=0), velocity ramp
(`PolynomialStartScale`), optional soft-start viscosity ramp (`SOFTSTART_TAU`), and
`stripeOffDensityOffset`. These damp the *startup* transient; the convective outlet
is what prevents the steady acoustic build-up.

**Documented phase-2 improvements** (not in this build): Bouzidi body (after force-
functor verification), an explicit `SpongeLayerDynamics` zone before the outlet if
residual reflection persists, and a 3rd refinement level for the g3 fine grid.

## 7. Reaching the final state — staged Re/velocity ramp with restart

The production state (Re=2.9e6, U=40 m/s) is reached by a chain of restarted runs
rather than a single cold start, because at the target Re the molecular τ sits at
≈0.5 with no headroom (§3). Each stage loads the previous stage's converged field
(`--LOAD_CHECKPOINT`) and writes its own (`--CHECKPOINT_NAME`); both lattices are
saved/loaded.

**Fixed-`dt` converter.** Across every stage we hold `RESOLUTION`, the lattice
velocity `u_lat=0.04`, the reference `U=40 m/s`, and therefore `dx` and `dt`
constant. In `UnitConverterFromResolutionAndLatticeVelocity`,
`dt=(u_lat/U)·dx` does **not** depend on ν — so changing the target Reynolds number
changes only ω (τ), never the time step. The stored populations are thus an exact,
physically-continuous initial condition for the next stage; only the relaxation
rate changes. `u_lat` is never altered (keeps the CFL ceiling fixed).

**Two independent levers** (both run-time CLI — pick the schedule as the flow
reveals where it struggles):
- **Viscosity lever (`--REYNOLDS`).** Start at a low target Re (higher ν ⇒ higher
  τ headroom, strongly stable), raise toward 2.9e6 over stages. *Use when the run
  blows up at grid scale because the target Re is too high.* Restart-clean (only ω
  changes).
- **Velocity lever (`--U_FRACTION_BEGIN/END`).** Drive the inlet at a fraction of
  U, ramped over the window, held after. Lower fraction ⇒ lower actual flow Re,
  lower Mach, lower acoustic amplitude; `PolynomialStartScale` smooths the
  impulsive turn-on. *Use for startup pressure spikes / acoustic noise.* The
  converter is untouched, so this is restart-clean too; a restart stage sets
  `BEGIN = previous END` so a moving field is never re-ramped from zero.
- **Combined** (recommended for this high-Re external flow): start high ν (low
  `--REYNOLDS`) **and** low `--U_FRACTION_END`, then dial both toward 2.9e6 and 1.0.

**Recommended default schedule** (edit in `windsor3d_ramp.sh`):

| Stage | `--REYNOLDS` | `U_FRACTION` | `MAX_PHYS_T` | loads |
|---|---|---|---|---|
| 0 | 1.0e5 | 0.0 → 1.0 | 0.10 s | cold start |
| 1 | 3.0e5 | 1.0 → 1.0 | 0.10 s | stage 0 |
| 2 | 1.0e6 | 1.0 → 1.0 | 0.10 s | stage 1 |
| 3 | 2.9e6 | 1.0 → 1.0 | 0.30 s | stage 2 |

If a stage NaNs at grid scale, insert an intermediate `--REYNOLDS`; if it spikes at
startup, lower that stage's `--U_FRACTION_END` (and set the next stage's `BEGIN` to
match). **Constraint:** every stage must use the **same RESOLUTION, REF_* box, and
GPU count** — checkpoints are decomposition-specific.
