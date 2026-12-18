# Explicit solvent and C5 protonation

[Table S6](../../../results/table-s6.csv) gives the contribution of the liquid to the force toward C5 protonation. Run `python3 analysis/c5_forces.py` from the repository root with Python 3.12 and NumPy. The [script](../../../analysis/c5_forces.py) checks the source structures and final frames, verifies the two independent seeds per condition and projects the atomic forces. The [unrounded results](../../../results/c5-periodic-forces.csv) include both the solvated and reference forces. Each box contributes one final configuration. The means use the unrounded values.

## Starting structures and liquid configurations

The [source map](sources.txt) lists the system, one-based ORCA frame, C5–H and H–Cl distances in Å, SHA-256 digest and path relative to the repository root. Frames 4 and 10 of the [face a scans](../scans/) without explicit glycol correspond to C5–H distances of 2.10 Å (encounter) and 1.50 Å (transfer). In each solvent, the neutral singlet contains one adduct and HCl. There is no borane. The 28 reacting atoms remain fixed. In the XYZ files C5, H and Cl are atoms 2, 27 and 28, respectively.

Each region contains two Packmol 100.4.0 packings, r1 and r2. Each directory provides the two molecular inputs, packmol.inp, the packed geometry.xyz and the CP2K input md.inp. To regenerate a packing, run `packmol < packmol.inp` in a clean copy of its directory. The cubic 18.5 Å cell contains 43 chloroform or 62 ethylene glycol molecules. The two solvents use their own ORCA geometries.

For dynamics, build [CP2K 2026.2](https://github.com/cp2k/cp2k/tree/5d87da7c0b9238e83a835570ca9909bf441a969b) with the [constraint patch](constraints.patch). Apply it in the source root with `git apply --unidiff-zero /path/to/constraints.patch` at that revision. It passes the motion constraints to the i-PI force environment. Install tblite 0.8.0 (conda-forge Linux build gfortran_hdf8bc47_0). The [driver](run_md.py) uses a persistent periodic GFN2-xTB calculator with accuracy 0.1 and at most 180 iterations. Set CP2K_BIN and TBLITE_LIBRARY to the executable and shared library if needed. The driver supplies the socket path. For example, from this directory run

```sh
OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 OMP_DYNAMIC=FALSE OMP_STACKSIZE=128M \
python3 run_md.py glycol/inta1/transfer/r1 run-1
```

The driver runs one CP2K process with two threads. The canonical simulations used stochastic velocity rescaling at 363.15 K (50 fs time constant) and 2500 steps of 0.5 fs. The first 2000 steps allowed the liquid to relax. The final 500 temperatures are in temperature.csv. The dft folder contains the exact frame at 1.25 ps and its checksum. Repeated trajectories can diverge numerically. Use the archived frames to reproduce the tabulated forces.

## Periodic forces

For each dft folder and each shared reference folder, copy geometry.xyz and input.inp into a fresh directory. Run `cp2k.ssmp -i input.inp -o cp2k.out` with [CP2K 2026.2](https://github.com/cp2k/cp2k/tree/c1bff3eeb8972254e258443ce82eba94a1408fbb). Set CP2K_DATA_DIR to the [data directory](https://github.com/cp2k/cp2k/tree/c1bff3eeb8972254e258443ce82eba94a1408fbb/data) of that revision. Verify its three files against [parameters.sha256](parameters.sha256). The paired calculations use PBE-D3(BJ), UZH TZV2P bases and matching GTH pseudopotentials, four grids with cutoffs of 720 and 60 Ry, and inner and outer self-consistency thresholds of 10⁻⁷. The 16 solvated frames share eight references because packings at each geometry differ only in the liquid. Each folder includes the atomic forces in hartree per bohr and a convergence excerpt.

The coordinate ξ = d(H,Cl) − d(H,C5) increases toward C5 protonation. For the Cartesian derivative g of ξ and diagonal mass matrix M, the projection direction is M⁻¹g/(gᵀM⁻¹g). The solvent contribution is the scalar product of that direction with the solvated minus reference atomic forces, using the same reacting atoms at the same positions in the same periodic cell. Positive values favor proton transfer. Forces have the opposite sign to the energy gradients reported for hydride transfer. These local forces do not determine reaction rates or activation Gibbs energies.
