# Protonation by HCl in chloroform and ethylene glycol

Each curve in [Figure S2](../figures/protonation.svg) is a sequence of 14 constrained geometry optimizations. We shortened the distance from the H atom of HCl to a selected C or N atom and relaxed the remaining coordinates at each distance. The horizontal axis measures a distance in ångströms. There is no time variable in these static calculations.

| Species | Sites | Approaches per starting geometry | Starting geometries per solvent | Scans per solvent |
| --- | --- | --- | --- | --- |
| INTa3 | C3 | Two faces | 2 | 4 |
| INTc2 with chloride | C3 and C4 | Two faces per site | 2 | 8 |
| 4b | C3 and C4 | Two faces per site | 2 | 8 |
| 4b | N | Lone-pair side | 2 | 2 |

The four N-protonation profiles of 4b comprise [geometry a](chcl3/4b-a-n-lp/) and [geometry b](chcl3/4b-b-n-lp/) in chloroform and [geometry a](glycol/4b-a-n-lp/) and [geometry b](glycol/4b-b-n-lp/) in ethylene glycol. The energy decreases along all four approaches. In each solvent the C3 curves of INTa3 turn downward, whereas the C3 and C4 curves of INTc2 and 4b rise at short distances. The calculated differences are electronic energies without zero-point or thermal corrections.

[Tables S1 and S2](stationary/) follow selected scans with unconstrained geometry optimizations and frequency calculations. The reaction paths from the INTa3 saddle points test which minima lie on either side. The four N-protonation optimizations start directly from the last scan points of 4b.

## Structures and numbering

[The scan index](scans.csv) identifies every calculation by solvent, substrate, starting structure, target atom and approach. The two starting structures are labeled a and b. The independent final suffix a or b identifies the face of the alkene. The suffix lp denotes approach toward the nitrogen lone pair. Tilt and azimuth specify the initial direction of approach in degrees relative to the local normal or lone-pair direction. The supplied start.xyz files contain the actual 30-atom geometries, including one HCl molecule with an initial H–Cl distance of 1.29 Å.

We added hydride at C6 to the C5 protonation products INTa2 and INTc2, removed the chloride counterion and preoptimized with MMFF94s to obtain INTa3 and 4b, respectively. For INTc2 we retained the ion pair. The source labeled glycol/inta3-alt uses the chloroform starting geometry a in the ethylene glycol continuum. The source labels record provenance. Every scan can start directly from its deposited input and coordinates.

In the one-based XYZ order, atoms 1–6 are C4, C5, C6, N, C2 and C3. Atom 7 is F. For INTc2, atom 28 is the counterion. Atoms 29 and 30 are H and Cl of the added HCl. The scan constraints in ORCA use zero-based indices. All systems are neutral singlets.

## Calculation records

Each directory listed in the profile column of [scans.csv](scans.csv) contains four files.

| File | Contents |
| --- | --- |
| `start.xyz` | Initial complex for that approach |
| `scan.inp` | Original ORCA 6.0.0 r²SCAN-3c input with the solvent-specific conductor-like polarizable continuum model |
| `geometries.xyz` | Fourteen successive optimized structures, concatenated in scan order. Each comment records the optimization energy in hartree. |
| `energies.txt` | Excerpts from the 14 converged single-point outputs, including solvent, convergence, dispersion and final energy |

The 14 single-point inputs for each solvent are identical across the 22 profiles of that solvent. They are stored once under [chloroform](chcl3/single-points/) or [ethylene glycol](glycol/single-points/). Each uses PW6B95-D3(BJ)/def2-QZVP with the solvation model based on density (SMD). The final energy includes the SMD and dispersion corrections.

## Reproduce the figure

From the repository root, run `python3 analysis/protonation.py` with Python 3.12. This reads the archived ORCA excerpts and XYZ frames, checks all 616 energies and distances, then writes [the point table](../results/protonation.csv) and [the vector figure](../figures/protonation.svg). The script uses the Python standard library. The table gives distances in Å, final energies in hartree and relative energies in kcal mol⁻¹. For each curve the script subtracts the first single-point energy at 2.40 Å and multiplies the difference by 627.509474.

To repeat a scan, copy `scan.inp` and `start.xyz` to an empty working directory and run ORCA 6.0.0 on `scan.inp` using 16 processes as specified in the input. The C–H constraint ends at 1.10 Å and the N–H constraint at 1.03 Å. To repeat the single points on the archived structures, run `python3 analysis/protonation.py --export single-points` from the repository root. This creates a new directory with all 616 pairs of original inputs and coordinates. Run ORCA on each `smdNNN.inp` in the corresponding profile directory. To use newly optimized structures, substitute the matching numbered XYZ frames for `smdNNN.xyz`.

## Selection of points

The displayed column in the table selects 592 of 616 points. Thirty-six curves are complete. Seven end before the first geometry with a C–Cl distance below 2.04 Å (four), a C2–C3 distance above 1.80 Å (two), or a C5–H distance above 1.35 Å (one, atoms 2 and 27). In one chloroform C4 scan of 4b the proton was already on N at the first point (N–H below 1.26 Å). That scan is omitted from the figure. The table retains every excluded point and the reason for the exclusion. The dots indicate the last retained points.
