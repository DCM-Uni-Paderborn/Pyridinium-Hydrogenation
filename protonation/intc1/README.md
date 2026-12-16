# Protonation of INTc1 by HCl

Tables S3 and S4 compare protonation at the fluorinated C3 and at C5 after hydride addition at C2 of 1b. Protonation at C5 gives INTc2, retaining the C3=C4 bond (Scheme 5). Only the proton-transfer step is examined here.

## Structures and solvent models

The ring starts at C4 and runs through C5, C6, N, C2 and C3. In the zero-based ORCA inputs, C3 and C5 have indices 5 and 1, respectively. Fluorine is atom 6 and the hydride added at C2 is atom 25. The last two atoms of the reacting complex are H and Cl (26 and 27, or 36 and 37 with explicit glycol). All calculations use neutral singlets. The starting structures contain INTc1 and HCl without the borane.

The directory names specify site, starting face (a or b) and solvent model. Both sites start from the same optimized INTc1 in each solvent. Face a follows the cross product of the vectors to the preceding and following ring atoms. Face b uses the opposite direction. Both chloroform (chcl3) and ethylene glycol (glycol) use a continuum solvent (eg0p). In glycol, eg1p and eg1q also include one freely moving glycol molecule in different initial orientations around HCl. The O–H···Cl distance is free throughout.

## Table S3

Each directory in [scans](scans/) contains the ORCA 6.0.0 input and starting coordinates, 14 successive optimized geometries in path.xyz, a common single-point input for that path and the paired electronic energies in hartree. The target C–H distance decreases from 2.40 to 1.10 Å. At each step all other coordinates relax at r²SCAN-3c/CPCM. The 224 PW6B95-D3(BJ)/def2-QZVP single points use SMD with the same solvent.

To repeat a scan, run ORCA on scan.inp with start.xyz in a fresh directory. For each frame, supply the corresponding XYZ block as opt.xyz in a separate directory and run smd.inp. Input files include the parallel settings, grids and convergence thresholds. The second lines of XYZ files are comments only. They are not file dependencies.

The [profile table](../../results/intc1-profiles.csv) reports the largest rise from the lowest preceding energy to a local maximum of the single-point profile. A maximum must exceed both neighbors. The columns ending in start_A and peak_A identify the two distances used for each rise. C5 has the smaller rise in all eight matched comparisons. These electronic energies exclude vibrational and thermal corrections.

## Table S4

The [selected paths](paths/) start from unconstrained transition-state searches with initial C–H and H–Cl distances of 1.56 and 1.53 Å. Chloroform face a gives a matched pair with verified endpoints. Glycol face b gives verified C3 paths for all three models. Inclusion requires exactly one imaginary mode with opposite C–H and H–Cl displacements, convergence of the intrinsic reaction coordinate (IRC) in both directions and unconstrained minima with the expected connectivity. A product with a new C–Cl bond is excluded.

Run ts.inp using start.xyz. Copy ts.hess to initial.hess for irc.inp and ts.xyz to opt.xyz for smd.inp. The two IRC trajectories end at the starting geometries in end-f and end-b. Run opt.inp there for the endpoint optimizations and frequencies. For the [separate reactants](references/), run opt.inp followed by smd.inp. Use clean working directories so that archived results remain intact.

Each energies.csv for a saddle or reference gives the final SMD energy and the ORCA G − E(el) correction at 363.15 K and 1 atm, in hartree. The correction includes zero-point energy and uses quasi-rigid-rotor harmonic-oscillator entropies with a 100 cm⁻¹ reference frequency. The imaginary mode is excluded. The separated references are INTc1 and HCl for eg0p or INTc1 and the corresponding HCl–glycol complex for eg1p and eg1q. For association of two species into one, the 1 M standard-state correction is −RT ln(RT C°/p°), or −2.45 kcal mol⁻¹ at 363.15 K. The [activation Gibbs energies](../../results/intc1-barriers.csv) use 627.509474 kcal mol⁻¹ per hartree. Negative frequencies in the CSV denote imaginary modes.

The [C5 searches in glycol](c5-glycol-searches/) document the limit of the comparison. Six started directly, six from relaxed profiles and two from chloroform structures. Thirteen reached the optimization limit. The remaining mode has negligible H–Cl displacement. The mode check requires opposite signed projections, each at least 0.1 in magnitude, onto the two bond stretches. None of these searches establishes a C5 free-energy barrier in glycol.

## Reproduction

From the repository root, run `python3 analysis/intc1.py` with Python 3.12. The [script](../../analysis/intc1.py) checks the scan distances, frequencies, transfer modes and optimized IRC endpoints, then writes both tables. This step requires only the standard library and the archived files.
