# HAMISH

HAMISH solves the compressible, reacting Navier-Stokes equations for gas-phase
flames in one, two or three dimensions, without a turbulence model (Direct
Numerical Simulation, DNS). It uses a fourth-order finite-volume scheme on an
octree of cubic cells, refines the mesh where the solution needs it (AMR), and
runs in parallel with MPI. Chemistry can range from one step to detailed
mechanisms. Use it to simulate laminar and turbulent flames, or non-reacting
compressible flow, in box-shaped domains.

Original author: Stewart Cant, Cambridge University Engineering Department.
This repository is a fork based on HAMISH v2.17.

[Quick start](#quick-start) |
[Running your own case](#running-your-own-case) |
[Testing](#testing) |
[Layout](#layout) |
[Reference](#reference) |
[Licence](#licence)

## Quick start

Use Linux or WSL. On Ubuntu:

```bash
sudo apt install gfortran openmpi-bin libopenmpi-dev time gnuplot
./GetStarted
```

`GetStarted` compiles the code and utilities, then runs the standard test case:
a one-dimensional stoichiometric methane-air flame. It restarts from a saved
solution and runs for 1000 time steps, which takes a few minutes.

The run has worked if `run/rept.res` ends with
`Hamish: normal termination of program`. To plot the results:

```bash
cd run
gnuplot flame25.gnu
```

## Running your own case

1. Set the array sizes in `src/com_hamish.F90`.
2. Recompile: `cd src && rm -f hamish && touch *.F90 && make`. Removing the old
   program first makes a failed build obvious.
3. In `run`, edit `cont.dat` (control data) and supply `chem.dat`, plus
   `diff.dat` and `radn.dat` if needed.
4. Run on N processes: `cd run && ./Hamish N > hamish.res`

`GetStarted` overwrites `src/com_hamish.F90` and the input files in `run`, so
do not run it again in a checkout that holds your own case. Restart files only
work with the number of processes that wrote them; `src/hamorf` converts them.

For 2D and 3D results, run `./Toview` in `run` to convert the output for
ParaView.

## Testing

Run `tests/run_tests.sh` before opening a pull request. It needs Python 3 and
takes about 80 seconds, and it gives up after 150 seconds. It builds a scratch
copy in `tests/build`, so it does not change your source files or anything in
`run`.

| Check | Acceptance |
| --- | --- |
| Build | `Allmake` creates the solver, all eight pre-processors and the tools |
| 1D methane-air flame, 25-step chemistry | Matches the stored v2.17 results to 1 part in 10^6 |
| 1D propagating flame with AMR | Matches v2.17 to 1 part in 10^6, on the same mesh |
| 3D Taylor-Green vortex | Matches v2.17 to 1 part in 10^6; conserves mass and energy to 1 part in 10^10 |
| The same vortex on two processes | Every cell agrees with one process to 1 part in 10^10 |

The comparisons with v2.17 use the minimum, maximum, mean, root mean square and
first moment in x of every field, not every cell.

The references in `tests/references` record what v2.17 calculates. They show
that a change has not altered the results; they do not validate the physics
against experiment. If a change is meant to alter the results, run
`tests/run_tests.sh --update` and explain the new references in the pull
request.

The older scripts in `run/test_scripts` cannot run, because their case files are
not in this repository.

## Layout

| Path | Contents |
| --- | --- |
| `src` | Solver source; `Allmake` builds everything |
| `src/*_options` | Alternative initial conditions, mesh criteria, Riemann solvers and HDF5 output |
| `src/ppchem` | Pre-processors for chemistry, transport and radiation data |
| `run` | Run directory, scripts and test scripts |
| `tests` | Test script, its cases and stored references |
| `casefiles` | Input and restart files for the standard cases |
| `docs` | User guide: `hamuser.pdf` |

## Reference

R.S. Cant, U. Ahmed, J. Fang, N. Chakraborty, G. Nivarti, C. Moulinec,
D.R. Emerson, "An unstructured adaptive mesh refinement approach for
computational fluid dynamics of reacting flows", J. Comput. Phys. 468, 111480,
2022.

## Licence

BSD 3-Clause. See `LICENSE`.
