# Description

Sample file `inout.txt` in this directory shows the method-`G` eigensolver on one NVIDIA GPU. It contains a basis of 1000 ECG functions for the ground state of Be atom ($^1 S^e$, infinite nuclear mass; 5 particles) and optimizes the first basis function with `OPT_CYCLE G`. Method `G` solves the full generalized eigenvalue problem at every energy evaluation, which costs $\mathcal{O}(K^3)$ operations; it is used, for example, to get the energy of a large basis whose `CURRENT_ENERGY` is not known (a truncated or merged basis) before continuing with method `I`.

The script `job.sbatch` is a reference Slurm script for Shabyt (V100), with the changes for Irgetas (H100) in its header. It runs one MPI process with `ECG_GPU=1`, which puts the matrix elements and their gradients on the GPU and lets the program choose the solver.

The method-`G` solver runs on the GPU (cuSOLVER instead of LAPACK `DSYGVX`) when the basis has at least 200 functions and the GPU has enough memory; smaller bases are faster on the CPU. The program prints `Method-G solve: GPU (K=1000)` in `output.txt`.

Build the 5-particle GPU binary as described in `../gpu_basis_generation_C_1Se-01/README.md`, with `nparticles=5`. Then copy `inout.txt` and `job.sbatch` into a job directory such as `jobs/gpu_Be_1Se/` and run `sbatch job.sbatch` there.

The calculation takes about 10 seconds on one V100 (Shabyt) or H100 (Irgetas) GPU; with `ECG_GPU_EIG=0` (LAPACK on one CPU core) it takes about 24 seconds on Shabyt. The initial energy of the basis is -14.6673531093 and the energy after the optimization is about -14.66735311.
