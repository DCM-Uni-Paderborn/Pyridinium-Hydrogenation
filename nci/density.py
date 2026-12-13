"""Fixed C4 cluster from the archived periodic trajectory, PBE electron density."""

import hashlib
from pathlib import Path

import numpy as np
from pyscf import __version__, dft, gto

base = Path(__file__).resolve().parent
xyz = base.parent / "forces/ethylene-glycol/c4/step-2500/solvated/geometry.xyz"
assert (
    hashlib.sha256(xyz.read_bytes()).hexdigest()
    == "2b2452d5e71c5afb4a92d502b93999e19fcda6dd65e706ae32254c7004fe8606"
)
rows = [line.split() for line in xyz.read_text().splitlines()[2:]]
assert len(rows) == 650
# Complete ion pair plus glycol molecules 52 and 19 in Packmol order (one-based).
ids = [*range(60), *range(570, 580), *range(240, 250)]
elems = [rows[i][0] for i in ids]
pos = np.array([rows[i][1:] for i in ids], float)
assert np.all(np.ptp(pos, axis=0) < 18.5)
assert "".join(elems[60:]) == "OCCOHHHHHH" * 2
assert [elems[i] for i in [4, 19, 63, 73, 79, 42]] == ["C", "H", "O", "O", "H", "F"]
for a, b in [(19, 63), (79, 42)]:
    print("Contact", a + 1, b + 1, np.linalg.norm(pos[a] - pos[b]))
basis = "def2-tzvp"


def build():
    return gto.M(
        atom=list(zip(elems, pos)),
        unit="Angstrom",
        charge=0,
        spin=0,
        basis=basis,
        verbose=4,
        max_memory=56000,
        output=None,
    )


if __name__ == "__main__":
    print("PySCF", __version__)
    mol = build()
    mf = dft.RKS(mol).density_fit(auxbasis="def2-universal-jfit")
    mf.xc = "PBE"
    mf.grids.level = 2
    mf.conv_tol = 1e-8
    mf.max_cycle = 80
    mf.chkfile = None
    mf.kernel()
    assert mf.converged
    dm = mf.make_rdm1()
    assert abs(np.sum(dm * mf.get_ovlp()) - mol.nelectron) < 1e-6
    np.savez(
        base / "c4-density.npz",
        density=dm,
        atoms=pos,
        labels=elems,
        source_indices=np.array(ids) + 1,
        energy=mf.e_tot,
        basis=basis,
        xc=mf.xc,
        version=__version__,
    )
