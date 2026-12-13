# Protonation products in Scheme 5

The supplementary tables compare C3 protonation of INTa3 with N-protonation of 4b. The calculations use ORCA 6.0.0, r²SCAN-3c and the conductor-like polarizable continuum model for chloroform or ethylene glycol. The geometries in the tables come from unconstrained optimizations. The electronic energies in Figure S2 use a separate single-point method described in the [scan records](../).

## Table S1. From the enamine to the iminium ion

The [path index](paths.csv) identifies the parent scan, its one-based starting step, the initial displacement energy in millihartree and the directory suffix for each pair of intrinsic reaction coordinate (IRC) branches. The first letter after `inta3` denotes the starting geometry and the last letter the face of attack. Different starting structures can relax to the same stationary point. The table counts each successful starting approach once.

1. Copy the profile's `ts.inp` and `start.xyz` into an empty working directory and run ORCA on `ts.inp`. The inputs request 16 processes. The starting geometry is the indicated frame of the parent scan. For [geometry b, face a in ethylene glycol](glycol/inta3-b-c3-a/), the optimization from step 9 reached the limit of 120 cycles. Only the two input files are supplied for this unsuccessful approach.
2. Use the resulting `ts.xyz` and `ts.hess` or the archived pair to run `irc.inp`. The input in the profile directory requests both directions. For geometry b in chloroform, run the input in each branch directory separately with the same pair of saddle files. The suffixes `-005` and `-020` denote 0.005 and 0.020 millihartree. Table S1 uses the former. These runs test sensitivity to the first displacement. All other profiles use 0.200 millihartree.
3. The directories beginning with `f` and `b` correspond to ORCA's forward and backward directions. The normal mode sign determines these labels. Each `path.xyz` contains the displaced points in order, and `start.xyz` is the final geometry of that branch at full precision. Copy this geometry and the solvent-specific [chloroform](chcl3/opt.inp) or [ethylene glycol](glycol/opt.inp) input into a fresh directory. Run ORCA on `opt.inp`. The archived `opt.xyz` and `frequencies.txt` give the minimum and its harmonic frequencies.

Each assigned saddle has one imaginary mode in which C3–H and H–Cl change in opposite directions. The energies decrease away from the saddle on both branches. The short paths establish the local direction of motion. The free optimizations yield INTa3 with HCl on one side and INTa4 with chloride on the other. The iminium ion has a shorter N–C2 bond and a longer C2–C3 bond than the enamine.

## Table S2. N-protonation of 4b

For each profile ending in `-n-lp`, use step 14 of the matching N–H scan, provided here as `start.xyz`, with the same solvent-specific `opt.inp` as in step 3. No distance constraint remains. These four optimizations test whether the ammonium ion retains the alkene. The relative populations of protonation states in solution require additional information.

## Numerical checks

From the repository root, run `python3 analysis/stationary_points.py` with Python 3.12. The script checks atom order and starting geometries against the scans, projects each imaginary mode onto the two changing distances, checks the IRC energies and identifies the relaxed endpoints by connectivity. Six rigid-body modes are excluded. All 84 remaining modes must be positive for each minimum. The [result table](../../results/stationary-points.csv) gives the lowest vibrational frequency in cm⁻¹ and distances in Å. In Table S1 a negative frequency is printed as its magnitude followed by i. Distances refer to the iminium ion in Table S1 and to N-protonated 4b in Table S2. H denotes atom 29 and Cl denotes atom 30 in the [one-based XYZ numbering](../#structures-and-numbering).
