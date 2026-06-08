# windsor3d — Windsor squareback (AutoCFD5 Case 1), WMLES + grid refinement

External-aerodynamics WMLES of the Windsor squareback body at AutoCFD5 Case 1
conditions, on a two-level cell-centred refined D3Q19 lattice, for multi-GPU
(H200) runs on the Manchester CSF. This is the reviewed rewrite of
`examples/turbulence/windsor3d_refined`. For the physics, see [PHYSICS.md](PHYSICS.md).

## Files
| File | Purpose |
|---|---|
| `windsor3d.cpp` | Driver: converter, cuboid decomposition, two lattices + coupler, `simulate()`. |
| `windsor3d.h` | All case logic: params, geometry, lattice prep, WM, VTK, the time loop. |
| `Makefile` | `EXAMPLE = windsor3d`; includes `../../../default.mk`. |
| `windsor3d.sh` | **Production** SLURM script (2× H200, MPI, UCX_TLS=self,tcp). |
| `windsor3d_smoke.sh` | **Smoke** script (single GPU, low RES, short t) for a quick sanity run. |
| `Windsor_Square_nW.stl`, `Windsor_Pins.stl` | Pre-yawed (−2.5°) body + pins; symlinks to `../../turbulence/windsor3d/`. |

## Build
The build platform is set in the repo-root `config.mk`.
- **Locally** (this checkout): `PLATFORMS = CPU_SISD GPU_CUDA`, `CUDA_ARCH = 86`,
  `PARALLEL_MODE = NONE`. Build with:
  ```bash
  cd examples/user/windsor3d && make
  ```
- **On the CSF cluster**: use the cluster `config.mk` (MPI + `CUDA_ARCH = 90` for
  H200), then `make`. The two `.sh` scripts assume the cluster build.

> The STL paths are relative (`Windsor_*.stl` resolve via the symlinks). Keep the
> symlinks, or copy the real STLs in, when moving the case.

## Run

### Smoke (single GPU, ~minutes)
```bash
sbatch windsor3d_smoke.sh      # or: ./windsor3d $(args from the script) on a GPU node
```
RES=64, REYNOLDS=1e5, short `MAX_PHYS_T` — just checks the case builds geometry,
couples both levels, writes VTK, and does **not** NaN early.

### Production (2× H200, MPI)
```bash
sbatch windsor3d.sh
```
Key parameters (in the script `ARGS`):
`REYNOLDS 2900000`, `RESOLUTION 218` (dx₀≈4.79 mm, L1≈2.39 mm), `LATTICE_CHAR_VELOCITY
0.04` (Ma≈0.07), `SMAGORINSKY 0.10`, `CONST_HRR_HYBRID 0.99`, refinement box
`x[−0.7,2.0] y[±0.45] z[0,0.5]`, `REF_FACTOR 2`. The converter uses
**charPhysLength = 1.044 m** (vehicle length) so Re is on the vehicle, ν=1.44e-5.

**CSF multi-GPU note:** the cluster UCX lacks CUDA transports, so the script forces
`UCX_TLS=self,tcp` (halos staged GPU→host→tcp→host→GPU; correct but comms-bound).
Do not remove this. One node, one MPI rank per GPU, `CUDA_VISIBLE_DEVICES` pinned
per local rank.

## Checking the geometry (before any run)

Finalise the mesh/refinement layout by inspecting the material field in ParaView
**without** simulating:

```bash
./windsor3d_geometry.sh          # local, no SLURM; builds + writes geometry only
# or directly:
./windsor3d --GEOMETRY_ONLY --RESOLUTION <N> --REF_X_MIN ... --REF_FACTOR 2
```

`--GEOMETRY_ONLY` builds both `SuperGeometry`s, writes the per-level material
field, prints the cuboid decompositions + per-cuboid cell counts (sanity-check
per-GPU balance / VRAM here), and exits **before allocating any lattice** — so it
runs locally even at production `--RESOLUTION`. Open the multiblock files
`tmp/vtkData/windsor3d_L0_geometry_iT0000000.vtm` and
`windsor3d_L1_geometry_iT0000000.vtm` (the `.vtm`, **not** the empty `.pvd` —
geometry-only writes no time series), then *Threshold* by the material number to
check: body=7, pins=8, floor=5, inlet=3, outlet=4, free-slip walls=6, fluid=1;
and that the L1 box brackets the body and near wake with nothing important
clipped. Iterate `--RESOLUTION` / `--REF_*` until satisfied, then record those
args — the ramp stages must reuse them. (L1 only carries the materials that
intersect the refined box: 1/5/7/8 — inlet/outlet/side walls live on L0.)

## Reading the output in ParaView
VTK is written per level into `tmp/vtkData/`:
- **Open the `.pvd` master files**, not the raw `.vti`/`.vtm`:
  `<CHECKPOINT_NAME>_L0.pvd` and `<CHECKPOINT_NAME>_L1.pvd` (default
  `CHECKPOINT_NAME=windsor3d` → `windsor3d_L0.pvd` / `windsor3d_L1.pvd`; ramp stages
  name the series after the stage's `--CHECKPOINT_NAME`). These are the time-series
  indices that ParaView understands; load both and overlay.
- Each step writes `physVelocity` and `physPressure` (SI units). At **iT=0** the field
  is the quiet start (u=0 everywhere) — it looks empty; that is expected, step to the
  next frame.
- The geometry/material field is written once at iT=0 as `*_L0_geometry` /
  `*_L1_geometry` (unique per level so they don't collide on disk).
- Increase output frequency for debugging by lowering `--PHYS_VTK_ITER_T` (e.g. 0.005)
  so you get many frames before any instability, rather than a couple of coarse dumps.

## Ramping to the final state (cluster)

The case reaches Re=2.9e6 through a chain of restarted stages, each loading the
previous converged field (see PHYSICS.md §7 for the why). To launch the whole
chain:

```bash
./windsor3d_ramp.sh      # submits all stages with afterok dependencies
```

`windsor3d_ramp.sh` holds the per-stage schedule (Reynolds, velocity fraction,
duration) in editable arrays and submits each stage as an sbatch job depending on
the previous (`--dependency=afterok`). Each stage runs `windsor3d_stage.sh`, which
loads `<prev>_L0/_L1` and saves `<this>_L0/_L1`. Tune the schedule between
attempts:
- grid-scale blow-up → add an intermediate `--REYNOLDS` row;
- startup pressure/acoustic spikes → lower that stage's `U_FRACTION_END`.

**Restart constraints:** all stages must use the **same** `RESOLUTION`, `REF_*`
box, and `-G/-n` (GPU count) as each other and as `windsor3d_geometry.sh` —
checkpoints are tied to the cuboid decomposition. The final usable result is the
last stage's `*_L0.pvd` / `*_L1.pvd` VTK series and its checkpoint.

## Troubleshooting
| Symptom | Cause / action |
|---|---|
| `[SuperGeometry3D] error!` from L1 prepareGeometry | **Benign.** It is the coarse↔fine interface: the refined block's frontier fluid cells (required by the coupler) abut material-0 padding, which `checkForErrors` flags. We call `checkForErrors(false)` and log `[info] ... interface frontier`. Confirm the body/pins are interior to the box (they are for the default box) and ignore it. Identical to `gridRefinement/cellCentered/sphere3d`. |
| NaN early (physT < ~0.1 s), `maxCFL` growing, ±~1000 Pa at the probe, C_D oscillating ± | Trapped inlet↔outlet acoustic mode. This rewrite already mitigates it (convective outlet + Ma 0.07 + C_s 0.10). If it recurs: lower `--LATTICE_CHAR_VELOCITY` to 0.03, lengthen `--RAMP_UP_FRACTION`, or add a sponge layer (phase-2). |
| `Potentially UNSTABLE combination of relaxation time ... charCFLnumber` warning | Expected at this Re — τ is pinned at ≈0.5 (see PHYSICS.md §3). Stability is delegated to the regularised HRR collision + SGS + the acoustic fixes, not to bulk τ. Not an error. |
| Truncated / missing `.vti`, or only an iT=0 frame | A NaN `std::exit` killed an in-flight background write. The loop calls `singleton::pool().wait()` after each VTK dump to flush it crash-safe; ensure that is intact. Also rebuild — a stale binary may predate source edits. |
| Refined run diverges only on the fine level | Check the L1 box faces are not crossing the body or the rear separation edge (they should bracket the whole body); widen `--REF_X_MAX` for production so the downstream face lands in diffused wake. |
| Drag looks ~1.6× too high vs reference | A converter built on the wheelbase (0.6375) instead of the vehicle length (1.044). This rewrite fixes it; verify `charPhysLength = L_VEHICLE = 1.044` in `windsor3d.cpp`. |
| `ERROR: checkpoint '<n>' not loadable` then exit | A ramp stage's `--LOAD_CHECKPOINT` name doesn't match a written `<n>_L0`/`<n>_L1` (typo, or the previous stage didn't reach its final save). Check the previous stage log for `checkpoint saved (final)`; the chain uses `afterok` so a failed stage stops the chain by design. |
| Restart looks discontinuous (velocity jumps, time resets) | `--RESTART_PHYS_T` not set to the cumulative prior time, or `--U_FRACTION_BEGIN` ≠ the previous stage's `END`. `windsor3d_ramp.sh` sets both automatically; if launching a stage by hand, set them to match. |

## Provenance / review notes
This case was set up and reviewed through the OpenLB agent roster:
- **physics**: resolved the length-scale clash (Re on 1.044 m, ν=1.44e-5) and proved
  the molecular τ cannot reach 0.52–0.55 at this Re.
- **numerics**: kept the regularised HRR collision (rejected MRT/WALE with source
  evidence), diagnosed the NaN as a trapped acoustic mode, and chose the convective
  outlet + Ma + C_s fixes.
- **geometry**: built the two-level decomposition, widened the L1 box, and proved the
  L1 `error!` is a benign interface artefact (not a leak); also fixed a latent
  `SuperLatticeGeometry3D`→`SuperGeometryF` compile bug from the predecessor.

### Phase-2 improvements (not in this build)
- **Bouzidi body** (materials 7/8) for a sub-grid-accurate wall at the sharp rear
  edges — only after verifying a Bouzidi-compatible force functor (no in-tree drag
  example uses Bouzidi today).
- **`SpongeLayerDynamics`** graded zone before the outlet if any residual reflection
  remains after the convective outlet.
- **3rd refinement level** (dx≈1.2 mm) hugging the body + near-wake to match the g3
  fine grid; place its faces inside L1 fluid, not across separation.
