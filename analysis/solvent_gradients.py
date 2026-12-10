"""Project paired periodic DFT forces along the hydride-transfer coordinate."""

import csv
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
H_MASS = 1.00794
B_MASS = 10.811
C_MASS = 12.0107
KCAL_PER_ANGSTROM = 627.509474 / 0.52917720859
SITES = {2: 4, 4: 0, 6: 2}  # CP2K index minus one
CELL = 18.5


def read_forces(directory, elements):
    output = (directory / "output-excerpt.txt").read_text()
    if (
        "PROGRAM ENDED AT" not in output
        or "SCF run converged" not in output
        or "SCF run NOT converged" in output
    ):
        raise ValueError(f"No verified converged calculation in {directory}")
    rows = [
        line.split()
        for line in (directory / "atomic-forces.xyz").read_text().splitlines()
    ]
    rows = [r for r in rows if len(r) == 6 and r[0].isdigit()]
    if [r[2] for r in rows] != elements or [int(r[0]) for r in rows] != list(
        range(1, len(elements) + 1)
    ):
        raise ValueError(f"Atom order mismatch in {directory}")
    forces = np.array([r[3:6] for r in rows], float)
    if not np.isfinite(forces).all():
        raise ValueError(f"Nonfinite force in {directory}")
    return forces


def coordinate_normal(atoms, carbon):
    a = atoms[26] - atoms[25]
    b = atoms[carbon] - atoms[25]
    a -= CELL * np.rint(a / CELL)
    b -= CELL * np.rint(b / CELL)
    bh = np.linalg.norm(a)
    hc = np.linalg.norm(b)
    grad = np.zeros((3, 3))
    grad[0] = a / bh
    grad[2] = -b / hc
    grad[1] = -grad[0] - grad[2]
    inv_mass = np.array([1 / B_MASS, 1 / H_MASS, 1 / C_MASS])[:, None]
    normal = inv_mass * grad / np.sum(inv_mass * grad**2)
    if abs(np.sum(grad * normal) - 1) > 1e-12:
        raise ValueError("Invalid normal derivative")
    return bh, hc, normal


def packed_geometry(directory, site):
    rows = (directory / "geometry.xyz").read_text().splitlines()
    atoms_xyz = [r.split() for r in rows[2:] if r.strip()]
    elements = [r[0] for r in atoms_xyz]
    atoms = np.array([r[1:4] for r in atoms_xyz], float)
    if len(atoms) != int(rows[0]) or not np.isfinite(atoms).all():
        raise ValueError(f"Invalid geometry in {directory}")
    carbon = SITES[site]
    indices = [26, 25, carbon]
    assert [elements[j] for j in indices] == ["B", "H", "C"]
    bh, hc, normal = coordinate_normal(atoms, carbon)
    return elements, indices, bh, hc, normal


def projected_gradient(forces, indices, normal):
    return float(-np.sum(normal * forces[indices]) * KCAL_PER_ANGSTROM)


def evaluate(site, step, window=None, solvent="chloroform"):
    path = ROOT / "forces" / solvent / f"c{site}"
    if window is not None:
        path /= window
    path /= f"step-{step}"
    meta = json.loads((path / "snapshot.json").read_text())
    wet, dry = (path / x for x in ("solvated", "ion-pair"))
    geom = (wet / "geometry.xyz").read_bytes()
    if hashlib.sha256(geom).hexdigest() != meta["geometry_sha256"]:
        raise ValueError(f"Different solvated geometry at {path}")
    if geom.splitlines()[2:62] != (dry / "geometry.xyz").read_bytes().splitlines()[2:]:
        raise ValueError(f"Different ion-pair geometry at {path}")
    source = ROOT / "dynamics" / solvent / f"c{site}"
    if window is not None:
        source /= window
    source /= "production"
    if (
        source != ROOT / meta["source"]
        or meta["md_step"] != step
        or meta["offset_steps"] != step - 2000
        or meta["production_ps"] != (step - 2000) * 0.0005
    ):
        raise ValueError(f"Different production selection in {path}")
    energies = np.loadtxt(source / "energies.dat", ndmin=2)
    if (
        not np.array_equal(energies[:, 0], np.arange(2001, 2001 + len(energies)))
        or len(energies) < step - 2000
        or abs(energies[step - 2001, 4] - meta["energy_Eh"]) > 2e-7
    ):
        raise ValueError(f"Energy record differs from {path}")
    with gzip.open(source / "positions.xyz.gz", "rb") as stream:
        for index in range(2001, step + 1):
            size = stream.readline()
            header = stream.readline()
            if int(header.split(b",")[0].split(b"=")[1]) != index:
                raise ValueError("Noncontiguous trajectory")
            frame = (
                size + header + b"".join(stream.readline() for _ in range(int(size)))
            )
    if frame != geom:
        raise ValueError(f"Snapshot is absent from {source}")
    slopes = []
    for directory in (wet, dry):
        elements, ids, bh, hc, normal = packed_geometry(directory, site)
        if abs(bh - hc - meta["target_A"]) > 8e-5:
            raise ValueError("Wrong constrained coordinate")
        slopes.append(projected_gradient(read_forces(directory, elements), ids, normal))
    return [
        solvent,
        site,
        step,
        meta["production_ps"],
        *slopes,
        slopes[0] - slopes[1],
    ]


def initial_c4(solvent):
    source = ROOT / "dynamics" / solvent / "c4"
    base = ROOT / "forces" / solvent / "c4/initial"
    dry = base / "ion-pair"
    labels, ids, _, _, normal = packed_geometry(dry, 4)
    if len(labels) != 60:
        raise ValueError(f"Unexpected ion-pair size in {dry}")
    isolated = projected_gradient(read_forces(dry, labels), ids, normal)
    for packing, origin in (
        ("first-packing", source / "saddle"),
        ("second-packing", source),
    ):
        wet = base / packing
        xyz = (wet / "geometry.xyz").read_bytes()
        if (
            xyz != (origin / "geometry.xyz").read_bytes()
            or xyz.splitlines()[2:62]
            != (dry / "geometry.xyz").read_bytes().splitlines()[2:]
        ):
            raise ValueError(f"Different initial coordinates in {wet}")
        if (wet / "parameters.sha256").read_bytes() != (
            dry / "parameters.sha256"
        ).read_bytes():
            raise ValueError(f"Different basis or potential parameters in {wet}")
        labels, ids, _, _, normal = packed_geometry(wet, 4)
        wet_slope = projected_gradient(read_forces(wet, labels), ids, normal)
        yield solvent, packing, wet_slope, isolated, wet_slope - isolated


if __name__ == "__main__":
    with (ROOT / "results/solvent-gradient.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            [
                "solvent",
                "site",
                "MD_step",
                "production_ps",
                "solvated_kcal_mol_A",
                "ion_pair_kcal_mol_A",
                "solvent_contribution_kcal_mol_A",
            ]
        )
        writer.writerows(
            evaluate(site, step, solvent=solvent)
            for solvent in ("chloroform", "ethylene-glycol")
            for site in (2, 4)
            for step in (2250, 2500)
        )
    with (ROOT / "results/encounter-saddle-gradients.csv").open(
        "w", newline=""
    ) as stream:
        writer = csv.writer(stream)
        writer.writerow(
            [
                "solvent",
                "site",
                "window",
                "MD_step",
                "production_ps",
                "solvated_kcal_mol_A",
                "ion_pair_kcal_mol_A",
                "solvent_contribution_kcal_mol_A",
            ]
        )
        for solvent in ("chloroform", "ethylene-glycol"):
            for site in (2, 4):
                for window in ("encounter", "saddle"):
                    for step in (2500, 3500):
                        _, _, *values = evaluate(site, step, window, solvent)
                        writer.writerow([solvent, site, window, *values])
    with (ROOT / "results/c4-initial-solvent-gradients.csv").open(
        "w", newline=""
    ) as stream:
        writer = csv.writer(stream)
        writer.writerow(
            [
                "solvent",
                "packing",
                "solvated_kcal_mol_A",
                "ion_pair_kcal_mol_A",
                "solvent_contribution_kcal_mol_A",
            ]
        )
        for solvent in ("chloroform", "ethylene-glycol"):
            writer.writerows(initial_c4(solvent))
