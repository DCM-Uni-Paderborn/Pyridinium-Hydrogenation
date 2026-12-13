# Ethylene glycol contacts at the C4 saddle coordinate

[Figure S1](../figures/ethylene-glycol-contacts.png) shows two contacts in a single configuration of the pyridinium–triarylborohydride ion pair. [The periodic coordinates](../forces/ethylene-glycol/c4/step-2500/solvated/geometry.xyz) and [snapshot record](../forces/ethylene-glycol/c4/step-2500/snapshot.json) identify step 2500 of the second C4 packing in ethylene glycol, with packing seed 121100. The fragment comprises the entire ion pair and two ethylene glycol molecules, atoms 1–60, 571–580 and 241–250 in the original one-based order.

Run `python3 analysis/contacts.py` at the repository root with Python 3.12 and NumPy to check the frame checksum, atomic coordinates, contact distances and angles, the density matrix and the two surface files. The [table](../results/contacts.csv) uses the atom numbers of the original periodic frame and gives the density and second Hessian eigenvalue at each critical point in atomic units.

## Reproduce the calculation

Use Python 3.12 and the [pinned packages](requirements.txt) in a separate environment. Run the scripts below inside this directory in a working copy. The first two commands recalculate the archived numerical data. The last two can also run directly on the deposited arrays.

```sh
python3 density.py
python3 surfaces.py
python3 panels.py
python3 si_panels.py
```

The PySCF calculation treats the frozen neutral singlet with PBE/def2-TZVP, the def2-universal-JFIT auxiliary basis, grid level 2 and an energy tolerance of 10⁻⁸ hartree. The input specifies a memory budget of 56,000 MB. [The density matrix](c4-density.npz) also contains atomic coordinates in Å, source indices, the total energy and method metadata. The [convergence excerpt](density-excerpt.txt) records the final energy.

The surface calculation evaluates the reduced density gradient and the eigenvalues of the density Hessian on a local grid spaced by 0.025 Å. It retains the connected component of the surface at a reduced density gradient of 0.40 nearest each critical point. The [C–H···O](CH-O-fine.npz) and [O–H···F](OH-F-fine.npz) files include the vertices, faces, signed densities, critical point properties and scatter data within 0.80 Å. The [surface excerpt](fine-excerpt.txt) records the numerical checks. The rendering scripts use off-screen PyVista and Matplotlib to generate the contact panels and the combined figure.
