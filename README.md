# Solvent effects on pyridinium hydrogenation

Data for *Coupling Eutectic Solvent Formation and Borane Catalysis: Hydrogenation of Pyridinium Chlorides in Ethylene Glycol*, by Rundong Zhou, Ashour A. Ahmed, Thomas D. Kühne and Jan Paradies. The calculations cover the first hydride transfer to C2, C4 or C6 of N-benzyl-3-fluoropyridinium (1b), contacts with ethylene glycol and subsequent protonation by HCl.

| Result in the manuscript | Source data | Numerical result |
| --- | --- | --- |
| Transition-state structures and relative Gibbs energies at 90 °C | [Six ORCA calculations from Jan Paradies](orca/) | [Quasi-RRHO thermochemistry](results/transition-state-thermochemistry.csv) |
| Dipole moments at the six hydride-transfer saddle points | [ORCA property files](orca/) and [dipole analysis](analysis/dipoles.py) | [Dipole vectors and magnitudes](results/dipoles.csv) |
| Kinetic preference for C4 and conditional yield of 4b | [Thermochemistry analysis](analysis/thermochemistry.py) and [Table 1](results/table-1.csv) | [Branching ratios and upper bounds](results/branching.csv) |
| Activation Gibbs energies at 298.15 K in Figure 2 | [Energy entries for the separate ions and saddles](results/figure-2-energies-298K.csv) | [Barriers and solvent shifts for C4, C2 and C6](results/figure-2-solvent-shifts.csv) |
| Solvent contribution at the initial C4 saddle geometry | [Chloroform](forces/chloroform/c4/initial/) and [ethylene glycol](forces/ethylene-glycol/c4/initial/) | [Two starting solvent packings per solvent](results/c4-initial-solvent-gradients.csv) |
| Influence of explicit chloroform on the hydride-transfer gradient | [Selected MD trajectories](dynamics/chloroform/) and [24 periodic DFT single points](forces/chloroform/) | [Saddle replicas](results/solvent-gradient.csv) and [matched encounter and saddle sampling times](results/encounter-saddle-gradients.csv) |
| Solvent contributions in both solvents at matched sampling times | [C2 and C4 trajectories](dynamics/ethylene-glycol/) and [paired forces](forces/ethylene-glycol/) | [Saddle replicas at 0.125 and 0.250 ps](results/solvent-gradient.csv) and [original packings at 0.250 and 0.750 ps](results/encounter-saddle-gradients.csv) |
| Ethylene glycol contacts at C4, Supporting Information, Figure S1 | [Cluster, density and surface calculations](nci/) from the [periodic structure](forces/ethylene-glycol/c4/step-2500/solvated/geometry.xyz) | [Distances, angles and critical points](results/contacts.csv) and [contact plots](figures/ethylene-glycol-contacts.png) |
| Protonation of INTa3, INTc2 and 4b, Scheme 5 and Supporting Information, Figure S2 | [44 relaxed scans and 616 single points](protonation/) and [analysis](analysis/protonation.py) | [Point energies and selection](results/protonation.csv) and [energy profiles](figures/protonation.svg) |
| C3 protonation of INTa3 and N-protonation of 4b, Scheme 5 and Supporting Information, Tables S1 and S2 | [Reaction paths, Hessians, free optimizations and frequencies](protonation/stationary/) and [analysis](analysis/stationary_points.py) | [Vibrational frequencies and bond lengths](results/stationary-points.csv) |
| First protonation of INTc1 at C3 or C5, Scheme 5 and Supporting Information, Tables S3 and S4 | [16 relaxed scans, 224 single points, reaction paths and references](protonation/intc1/) and [analysis](analysis/intc1.py) | [Electronic energy rises](results/intc1-profiles.csv) and [activation Gibbs energies](results/intc1-barriers.csv) |
| C5 protonation of INTa1 and INTc1, Scheme 5 and Supporting Information, Table S5 | [Products, reactants, 22 scans and INTa1 reaction path](protonation/c5/) and [analysis](analysis/c5_comparison.py) | [Reaction Gibbs energies and electronic rises](results/c5-comparison.csv) and [C5 barrier for INTa1 in glycol](results/c5-inta1-barrier.csv) |
| Periodic solvent contribution to C5 protonation of INTa1 and INTc1, Table S6 | [16 liquid configurations and eight fixed references](protonation/c5/periodic/) and [force projection](analysis/c5_forces.py) | [Individual projections](results/c5-periodic-forces.csv) and [Table S6](results/table-s6.csv) |
| Experimental selectivity and substrate scope | [Yield table](results/table-1.csv), [reaction schemes and figures](figures/) | Entries 1 and 9 of Table 1 give measured 4b yields of 30% and 7% |
| Site electrophilicity of 1b | [Figure 2 from the manuscript](figures/figure-2-electrophilicity-and-saddles.png) | [Values printed in the figure](results/figure-2-electrophilicity.csv) |

## Transition states

The six directories under `orca/` retain the original site and solvent labels. Each contains the original path endpoints (`start.xyz`, `end.xyz`), r²SCAN-3c/CPCM path and frequency input, optimized encounter complex, saddle and product, reaction path, and saddle Hessian. The PW6B95-D3(BJ)/def2-QZVP single point uses solvent-specific SMD parameters. Its input, converged property output and SMD output are included. The original `sp.inp` uses orbitals from the preceding ORCA calculation (`ts.gbw`); the archived electronic energies and Hessians suffice for reproducing the tables directly.

The `qrrho-excerpt.txt` files retain the ORCA reference thermochemistry at 298.15 K. The analysis uses the same 100 cm⁻¹ quasi-RRHO entropy interpolation at 363.15 K and excludes the imaginary transfer mode. C4 defines the energy zero separately in each solvent. Assuming a common equilibrated reactant ensemble and equal transmission coefficients, the initial C4/(C2 + C6) ratios are 6.32 in chloroform and 11.65 in ethylene glycol. The corresponding bounds on 4b assume irreversible first transfer and formation of 4b exclusively after attack at C2 or C6.

[Figure 2](figures/figure-2-electrophilicity-and-saddles.png) gives the activation Gibbs energies at 298.15 K relative to the separately solvated borohydride anion and pyridinium cation. The [energy table](results/figure-2-energies-298K.csv) transcribes the electronic energies, thermal corrections and separated-ion references from Jan Paradies’s original worksheet (Bn, rows 42–47 and 52–57). Subtracting the sum of the two ion Gibbs energies from each saddle Gibbs energy and multiplying by 627.50947 kcal mol⁻¹ per hartree reproduces all six values. In the order C4, C2, C6 these are 5.9, 7.3, 10.0 kcal mol⁻¹ in chloroform and 19.8, 21.6, 24.9 kcal mol⁻¹ in ethylene glycol. The barriers rise by 13.82, 14.27 and 14.86 kcal mol⁻¹, respectively, upon changing from chloroform to ethylene glycol at 298.15 K. The branching analysis at 363.15 K uses differences between saddle Gibbs energies in the same solvent.

The dipole magnitudes in chloroform and ethylene glycol, respectively, are 13.6 and 13.4 D for C4, 8.6 and 8.8 D for C2, and 6.0 and 6.1 D for C6. The analysis checks the norm of the total dipole vector in each `sp.property.txt` against the stored magnitude and converts atomic units to debye with a factor of 2.541746.

## Explicit solvent

The six [site- and solvent-specific starting boxes](dynamics/) document independent saddle-point packings of the neutral ion pair with 41 chloroform or 59 ethylene glycol molecules. Each directory includes the solute, solvent and Packmol input with its seed. The cubic box edge is 18.5 Å. Canonical CP2K 2026.2 inputs define GFN2-xTB, the CSVR thermostat (363.15 K, time constant 50 fs), the 0.5 fs time step and the constraint ξ = d(B,H) − d(H,Cᵢ). Atoms 27 and 26 are B and H. Atoms 5, 1 and 3 are C2, C4 and C6, respectively (one-based XYZ indices). The sampled C2 and C4 trajectories use CP2K constrained dynamics with periodic energies and forces supplied by tblite 0.8.0 through an i-PI socket. The canonical inputs also specify the native CP2K/tblite calculation.

The C2 and C4 saddle-replica production directories for both solvents contain the restart after 1 ps of equilibration, the continuation input, and positions and energies through steps 2001–2500. The frames at steps 2250 and 2500 correspond to 0.125 and 0.250 ps of production. Machine-identifying header comments were removed from the restart files. Each snapshot record identifies the original restart and the frame by their SHA-256 checksums.

The `encounter/` and `saddle/` directories under C2 and C4 in each solvent contain the original packings, the Packmol and CP2K inputs, the production restart and the first 1500 production steps. The driver input records the i-PI socket used to supply the periodic forces. In each original packing the encounter and saddle were sampled at 0.250 and 0.750 ps. The other saddle packing was sampled at 0.125 and 0.250 ps.

After 1 ps of equilibration, the saddle replicas at 0.125 ps of production give solvent contributions of +2.37 and +1.70 kcal mol⁻¹ Å⁻¹ at C2 and C4 in chloroform and +3.48 and +5.53 in ethylene glycol. At 0.250 ps, the original and replica packings give C2 contributions of +0.81 and +1.48 in chloroform versus +2.46 and +2.61 in ethylene glycol. The corresponding C4 contributions are +2.02 and +1.34 versus +3.98 and +5.35 kcal mol⁻¹ Å⁻¹. At 0.750 ps in the original packings, the corresponding C2 values are +1.02 and +3.95, and the C4 values are +2.20 and +7.31 kcal mol⁻¹ Å⁻¹, in chloroform and ethylene glycol, respectively. Each value describes a single configuration.

At the solvent-specific ORCA C4 saddle geometry, two independently packed solvent boxes were evaluated before equilibration. Both use the same ion-pair coordinates within each solvent and share its ion-pair force calculation. The first and second packings contribute +1.42 and +1.96 kcal mol⁻¹ Å⁻¹ in chloroform and +5.17 and +2.38 kcal mol⁻¹ Å⁻¹ in ethylene glycol. These are potential-energy derivatives for individual configurations. A positive contribution raises the derivative towards hydride addition relative to the ion pair in the same cell. The [four paired values](results/c4-initial-solvent-gradients.csv) are reported separately from the MD samples.

Periodic GPW/PBE-D3(BJ) forces were calculated for the full solvated frame and for the same 60 ion-pair atoms in the same cell. The inputs use matching UZH TZV2P bases and GTH pseudopotentials, four grids, and 720/60 Ry cutoffs. The archived parameter hashes identify the CP2K 2026.2 UZH files and D3 parameter file. Each single point includes coordinates, input, atomic forces in atomic units and the converged output excerpt. The tabulated solvent contribution is the solvated gradient minus the ion-pair gradient along the inverse-mass-weighted coordinate normal. These are configuration-specific energy derivatives. A free-energy barrier requires sampling and integration over the reaction coordinate. [UZH protocol and parameter files](https://github.com/DCM-Uni-Paderborn/UZH-protocol)

## Protonation by HCl

[Figure S2](figures/protonation.svg) compares electronic energies along constrained C–H and N–H distances in chloroform and ethylene glycol. The proton approaches C3 in INTa3 and C3 or C4 in INTc2 and 4b. The N-protonation profiles of 4b descend for both starting structures in each solvent. Each curve has its own energy zero at 2.40 Å. The [calculation records](protonation/) explain the atom numbering and the selection of 592 plotted points. These scans do not determine activation Gibbs energies.

[Tables S1 and S2](protonation/stationary/) compare the structures after unconstrained optimization. C3 protonation of the enamine INTa3 gives the iminium ion INTa4 and chloride in both solvents. N-protonation of 4b leaves its C3=C4 bond intact in all four optimizations. This structural difference may help explain why further reduction can stop at 4b. The same trends in both solvents leave the size of the solvent effect on the product ratio unresolved.

[Tables S3 and S4](protonation/intc1/) address the preceding protonation of INTc1. The energy rises less for C5 than for C3 on both faces in both solvents, including both starting orientations of explicit glycol. In chloroform, the verified C5 and C3 barriers on face a are 7.3 and 14.3 kcal mol⁻¹ at 363.15 K. The comparison in ethylene glycol rests on the electronic profiles. This preference supports the route through INTc2 to 4b.

[Table S5](protonation/c5/) compares C5 protonation of the two hydride adducts. On face a at 363.15 K, switching the continuum from chloroform to ethylene glycol changes the reaction Gibbs energy from +2.9 to −1.9 kcal mol⁻¹ for INTa1 and from −0.3 to −6.7 kcal mol⁻¹ for INTc1. Protonation is thermodynamically more favorable for INTc1 in all ten matched pairs. The C5 activation Gibbs energy for INTa1 in continuum glycol is 7.5 kcal mol⁻¹. The corresponding barrier for INTc1 in glycol remains undetermined.

[Table S6](protonation/c5/periodic/) compares the solvent contribution to the force toward C5 protonation at two C5–H distances. At 1.50 Å, both ethylene glycol configurations give a larger contribution than either chloroform configuration for each adduct. The means increase from +5.1 to +12.1 kcal mol⁻¹ Å⁻¹ for INTa1 and from +6.1 to +12.8 kcal mol⁻¹ Å⁻¹ for INTc1. The solvent effect is smaller at 2.10 Å. These comparisons concern the sampled structures.

## Experimental material

Table 1 is transcribed from the manuscript supplied by Jan Paradies on 9 December 2026 (version 2). It preserves the reported ratios and rounding. An en dash denotes an entry without a reported yield. Superscript b marks 10 mol% catalyst 3d. The yields were determined by ¹H NMR spectroscopy with 1,2-dichloroethane as internal standard. The figures retain the authors’ original presentation of the screens, reaction pathways, substrate scope, NMR/DSC results and site electrophilicities. The NMR/DSC item is the plotted figure. Raw instrument records and the electronic files underlying the electrophilicity panel were unavailable for this deposit. Figure 1 shows NMR and DSC measurements on 1c. The computed hydride-transfer pathways concern 1b. For entries 1 and 9 of Table 1, the measured yields give 2b/4b ratios of 26/30 and 78/7, a 12.86-fold increase. The table displays the ratios rounded to 0.9 and 11.1.

## Reproduce the reported numbers

With Python 3.12 and NumPy installed, run the following commands from the repository root.

```sh
python3 analysis/thermochemistry.py
python3 analysis/solvent_gradients.py
python3 analysis/dipoles.py
python3 analysis/contacts.py
python3 analysis/protonation.py
python3 analysis/stationary_points.py
python3 analysis/intc1.py
python3 analysis/c5_comparison.py
python3 analysis/c5_forces.py
```

The first script checks the six Figure 2 barriers against the separated-ion energy entries and the archived ORCA saddle differences at 298.15 K. It also reproduces the relative Gibbs energies, branching ratios and conditional yields at 363.15 K. The second matches the 24 MD snapshots to their trajectories and the four initial C4 configurations to the deposited packings, then projects the solvated and ion-pair forces. The last script reproduces Table S6 from the 24 periodic single points for protonation. The other scripts recover the dipole moments, check both contacts, reconstruct the protonation profiles and verify the modes and connectivity of the stationary points. The scripts write their tables to [results](results/). See [the cluster calculation](nci/) for the software versions and instructions for Figure S1. Supplementary figure and table numbers refer to the computational supplement.
