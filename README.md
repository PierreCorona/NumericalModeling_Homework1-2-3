# Numerical Modeling and Simulation for Acoustics: Homework

MATLAB codes, plots and report for the three homework assignments of the course
*Numerical Modeling and Simulation for Acoustics* (Prof. I. Mazzieri), A.Y. 2026/2027.

**Authors:** Luigi Schipani, Pierre Corona

## Contents

| Folder | Topic | Methods |
| --- | --- | --- |
| [`HW1_NUMERICAL`](HW1_NUMERICAL) | 1D wave equation with telegraph and Kelvin–Voigt damping | P1 finite elements, Strang splitting, Newmark |
| [`HW2_NUMERICAL`](HW2_NUMERICAL) | Acoustic propagation in ducts with variable cross-section, vocal tract profiles, moving outlet | Spectral elements, leap-frog, Crank–Nicolson |
| [`HW3_NUMERICAL`](HW3_NUMERICAL) | 1D Euler equations: entropy wave, nonlinear acoustic steepening and shock formation | Finite volumes with Rusanov and HLL fluxes |

Each folder contains the assignment text, the MATLAB scripts (`MATLAB_*`) and the
resulting figures (`*_GRAFICI`).

- [Full report](NUMERICAL_MODELING_HOMEWORK1,2%263.pdf): derivations, results and discussion for all three homeworks
- [Presentation slides](PPT_NUMERICALMODELING_HW1,2%263.pdf)

## Running the codes

Open the `MATLAB_*` folder of a homework in MATLAB and run the script of the point you
are interested in (`punto` means "point", so `..._punto3.m` solves Point 3).
Keep the files of each folder together: some HW2 scripts load the vocal tract profiles from
`Sections.m`, and the HW3 scripts for Points 2 and 3 use the solver `solve_euler_fvm.m`.
