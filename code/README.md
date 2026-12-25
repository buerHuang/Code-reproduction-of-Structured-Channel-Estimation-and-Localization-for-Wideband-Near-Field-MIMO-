# MATLAB simulations

This implementation covers the single line-of-sight (LoS) experiments in Figures 2, 5 and 6 of [An et al.](https://doi.org/10.1109/TWC.2026.3734164). The scripts were tested in MATLAB R2022b.

## Run a simulation

Set the MATLAB current folder to `code` and run any one of the following scripts.

| Script | Output | Configurations |
| --- | --- | --- |
| [Fig2.m](Fig2.m) | Angle, range and position RMSE with the corresponding bounds | 64 × 64 antennas, 128 and 256 subcarriers |
| [Fig5.m](Fig5.m) | Channel NMSE for FrFT + Gauss–Newton and an ML baseline | 32 × 32 and 64 × 64 antennas, 128 subcarriers |
| [Fig6.m](Fig6.m) | Position RMSE before and after refinement | 64 × 64 antennas, 64, 128 and 256 subcarriers |

Each script generates its own observations. No input data files are required. The scripts save trial errors and summary statistics in `results/` and write editable MATLAB figures, PNGs and vector PDFs to `figures/`. To redraw a figure from saved data, run only the final plotting section of its script.

## Settings

Edit the parameters at the top of each script. The defaults use 150 Monte Carlo trials per SNR point (`N_iter`), 25 candidate positions (`N_search`) and a search radius of 0.25 m (`radius`). For a quick check, set `N_iter = 3`.

The candidate set includes the FrFT estimate. Setting `N_search = 1` starts Gauss–Newton directly from that estimate. The ML baseline in Figure 5 uses its own polar dictionary and delay-based initialization.

## Reproduction details

- The SNR axis uses the received energy of one unitary DFT pilot block divided by the noise variance per complex sample. Averaging 16 pilot blocks reduces the LS noise variance to `N0/16`.
- The FrFT peak conversion follows the kernel in Eq. (36) and the propagation phase in Eq. (4). The code accounts for the offset between zero-based FFT indexing and the array center.
- Eq. (48) in the paper fits a separate complex gain on each subcarrier. This implementation fits one common complex gain across all subcarriers during candidate selection and Gauss–Newton refinement. This distinction affects range estimation.
- The candidate grid, numerical solver and ML initialization are implementation choices. The scripts cover LoS only.

The script organization follows the style of the MATLAB examples for *Near-Field Rainbow* by M. Cui et al.
