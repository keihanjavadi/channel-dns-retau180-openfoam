# Smooth-wall channel flow at Reτ ≈ 180 in OpenFOAM

**Keihan Javadi · Research in progress**

This repository documents a smooth-wall channel benchmark for my work on turbulent skin-friction drag reduction. The goal is to establish a trustworthy baseline against published DNS before simulating textured walls. It contains the OpenFOAM cases and analysis tools, not validated DNS results or evidence of drag reduction.

## What the cases solve

Incompressible flow in a channel of size 2πh × 2h × πh, periodic in the streamwise and spanwise directions, with no-slip walls. The cases use h = 1, bulk velocity Uᵦ = 1 and kinematic viscosity ν = 1/2800, giving Reᵦ = 5600 based on the full channel height. The forcing adjusts to maintain constant bulk velocity. Reτ ≈ 180 is the target, not an imposed value. The `laminar` transport setting means **no turbulence model**; it does not establish what flow state the simulation reaches.

| Directory | Purpose |
| --- | --- |
| [`laptop/`](laptop/) | 64 × 80 × 64 mesh (327,680 cells) for checking the workflow, not for quantitative DNS. |
| [`server/`](server/) | Original 128 × 160 × 128 benchmark setup (2,621,440 cells), retained for comparison. |
| [`server-v2/`](server-v2/) | Reconstruction of the revised production setup from recorded settings: same fine mesh, stronger periodic Fourier perturbations, adaptive stepping with maxCo = 0.6, statistics configured to start at tUᵦ/h = 150. Not a byte-for-byte export of the live server. |
| [`transition-tests/`](transition-tests/) | Three coarse-mesh configurations used to investigate why the original initialization failed to sustain turbulence. Inputs only, not production results. |
| [`kaggle/`](kaggle/) | CPU notebook, session runner, and source template for a separate checkpoint-based fallback. Requires an external OpenFOAM 14 bundle and the original precomputed initial field; see [Kaggle setup](kaggle/README.md). |
| [`validation/`](validation/) | Python post-processing and instructions for obtaining the Lee & Moser reference profiles. |

## What we know so far

The original 16-rank server attempt remained near the laminar pressure-gradient magnitude (0.00107 in case units) at tUᵦ/h ≈ 234. After changing the initial perturbation, the restarted v2 run was reported at tUᵦ/h ≈ 19.2 on 20 December 2026, with a pressure-gradient magnitude of about 0.00561. That is consistent with departure from the laminar baseline, but does not demonstrate statistically stationary turbulence. The live run, completion, and converged statistics are not verified here.

Next: confirm stationarity before collecting statistics, compare wall shear and velocity/stress profiles against the reference DNS, and check averaging-window and timestep sensitivity.

## Running and checking the cases

Use **OpenFOAM Foundation v14**, a matching MPI installation for parallel runs, and a C++ toolchain for the coded initial fields. Load your OpenFOAM environment first. Use a fresh case directory for a different rank count; the runner builds the mesh, runs `checkMesh`, and handles same-rank restarts from saved output. Inspect `log.checkMesh` before trusting results.

```bash
(cd laptop && ./Allrun 4)       # coarse workflow check
(cd server-v2 && ./Allrun 16)   # fine-mesh benchmark, long-running
```

For analysis, install the Python dependencies and [obtain the upstream benchmark profiles](validation/reference/README.md). Once usable statistics exist:

```bash
python3 -m pip install -r requirements.txt
python3 validation/validate.py --case server-v2 --tstart 150
```

For the original `server` case, use `--tstart 400` only if the flow has reached a suitable stationary state. `--tstart` selects the wall-shear and forcing history window; the velocity and stress profiles come from OpenFOAM’s already-accumulated averages. To change their start, configure the function objects before collecting statistics. The script writes a report, wall-unit profiles and comparison figures under the selected case’s `validation/` directory. Its tolerance flags are screening checks, not proof of DNS accuracy.

## Benchmark reference

Lee, M. & Moser, R. D. (2015). *Direct numerical simulation of turbulent channel flow up to Reτ = 5200*. Journal of Fluid Mechanics, 774, 395–415. [doi:10.1017/jfm.2015.268](https://doi.org/10.1017/jfm.2015.268). The comparison here uses their Reτ ≈ 182 case.
