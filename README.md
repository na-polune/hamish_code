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

## 🚀 Quick start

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

## 🔥 Running a case

1. Set the array sizes in `src/case_sizes.F90`. Ready-made files for the supplied
   mechanisms are in `src/case_sizes_options`.
2. Recompile: `cd src && rm -f hamish && make`. Removing the old program first
   makes a failed build obvious.
3. In `run`, edit `cont.dat` (control data) and supply `chem.dat`, plus
   `diff.dat` and `radn.dat` if needed.
4. Run on N processes: `cd run && ./Hamish N > hamish.res`. To use T cores for
   each process, run `./Hamish N T > hamish.res`.

`GetStarted` overwrites `src/case_sizes.F90` and the input files in `run`, so
do not run it again in a checkout that holds your own case. Restart files only
work with the number of processes that wrote them; `src/hamorf` converts them.

For 2D and 3D results, run `./Toview` in `run` to convert the output for
ParaView.

## 🧪 GPU trial

The solver itself runs on CPUs. A separate program tests its reaction rates and
molecular transport on an NVIDIA GPU, using the state of the cells in your case.
It compares the results and the times with the CPU.

```bash
sudo apt install gcc-offload-nvptx   # needs GCC 12 or later
cd src && make gputrial
```

Then, in a new directory that holds the input files of the case, including
`sten.dat`:

```bash
OMP_NUM_THREADS=6 mpirun --bind-to none -n 1 /path/to/src/gputrial 200000
```

The number is how many points to calculate. The output says whether a GPU was
found; without one, the GPU version runs on the CPU.

## 📚 Reference

R.S. Cant, U. Ahmed, J. Fang, N. Chakraborty, G. Nivarti, C. Moulinec,
D.R. Emerson, "An unstructured adaptive mesh refinement approach for
computational fluid dynamics of reacting flows", J. Comput. Phys. 468, 111480,
2022.

## 📄 Licence

BSD 3-Clause. See `LICENSE`.
