"""Reproduce the solvent forces in Table S6 from the 24 periodic single points."""

import csv
import hashlib
import itertools
import json
import re
from pathlib import Path

import numpy as np
from solvent_gradients import C_MASS, H_MASS, projected_gradient, read_forces

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "protonation/c5/periodic"
IDS = [27, 26, 1]  # Cl, H, C5
INV_MASS = 1 / np.array([35.453, H_MASS, C_MASS])[:, None]


def geometry(lines):
    elements = [row.split()[0] for row in lines[2:]]
    positions = np.array([row.split()[1:] for row in lines[2:]], float)
    if positions.shape != (int(lines[0]), 3) or not np.isfinite(positions).all():
        raise ValueError("Invalid coordinates")
    return elements, positions


def xyz(folder):
    return geometry((folder / "geometry.xyz").read_text().splitlines())


def projected_force(folder, elements, direction):
    # The hydride analysis reports a gradient. Here the forward force is positive.
    forces = read_forces(folder, elements)
    return -projected_gradient(forces, IDS, direction)


def check_source(key, ref):
    scan, index, target, hcl, digest, source = next(
        row.split()
        for row in (DATA / "sources.txt").read_text().splitlines()
        if row.split()[0] == key
    )
    file = ROOT / source
    if hashlib.sha256(file.read_bytes()).hexdigest() != digest:
        raise ValueError(source)
    begin = (int(index) - 1) * 30
    el, x = geometry(file.read_text().splitlines()[begin : begin + 30])
    labels, pos = xyz(ref)
    if labels != el or [el[j] for j in IDS] != ["Cl", "H", "C"]:
        raise ValueError(scan)
    centered = x - (x.min(axis=0) + x.max(axis=0)) / 2 + 9.25
    np.testing.assert_allclose(pos, centered, rtol=0, atol=1.0e-5)
    cl, h, c = pos[IDS]
    a, b = cl - h, c - h
    r1, r2 = np.linalg.norm(a), np.linalg.norm(b)
    np.testing.assert_allclose(
        [r1, r2], [float(hcl), float(target)], rtol=0, atol=2.0e-5
    )
    # xi = r(H,Cl) - r(H,C5).
    grad = np.array([a / r1, b / r2 - a / r1, -b / r2])
    direction = INV_MASS * grad / np.sum(INV_MASS * grad**2)
    np.testing.assert_allclose(np.sum(direction * grad), 1, atol=1.0e-12)
    return pos, direction, projected_force(ref, el, direction)


def replica(folder, pos, direction, solvent):
    wet = folder / "dft"
    meta = json.loads((wet / "frame.json").read_text())
    if (
        meta["step"] != 2500
        or meta["max_fixed_shift_A"] != 0
        or hashlib.sha256((wet / "geometry.xyz").read_bytes()).hexdigest()
        != meta["sha256"]
    ):
        raise ValueError(wet)
    labels, x = xyz(wet)
    initial, start = xyz(folder)
    if (
        labels != initial
        or len(x) != {"chcl3": 243, "glycol": 648}[solvent]
        or len(x) != meta["atoms"]
    ):
        raise ValueError(folder)
    np.testing.assert_array_equal(x[:28], pos)
    np.testing.assert_array_equal(start[:28], pos)
    temps = np.loadtxt(folder / "temperature.csv", delimiter=",", skiprows=1)
    np.testing.assert_array_equal(temps[:, 0], np.arange(2001, 2501))
    np.testing.assert_allclose(temps[:, 1].mean(), meta["mean_last_500_K"])
    seeds = [
        int(re.search(r"(?im)^\s*seed\s+(\d+)", (folder / file).read_text())[1])
        for file in ("packmol.inp", "md.inp")
    ]
    return projected_force(wet, labels, direction), seeds, temps[:, 1].mean()


def main():
    records = []
    summary = []
    seen = set()
    for adduct, stage, solvent in itertools.product(
        ("inta1", "intc1"), ("encounter", "transfer"), ("chcl3", "glycol")
    ):
        key = f"{solvent}/{adduct}/{stage}"
        path = DATA / key
        pos, direction, ref = check_source(key, path / "reference")
        r = np.linalg.norm(pos[1] - pos[26])
        hcl = np.linalg.norm(pos[27] - pos[26])
        pair = []
        for box in ("r1", "r2"):
            full, seeds, temp = replica(path / box, pos, direction, solvent)
            if set(seeds) & seen:
                raise ValueError("Repeated seed")
            seen.update(seeds)
            pair.append(full - ref)
            records.append(
                [
                    solvent,
                    adduct,
                    stage,
                    box,
                    *seeds,
                    2500,
                    r,
                    hcl,
                    temp,
                    ref,
                    full,
                    full - ref,
                ]
            )
        summary.append(
            [
                adduct,
                f"{r:.2f}",
                solvent,
                *[f"{a:+.1f}" for a in (*pair, np.mean(pair))],
            ]
        )
    for file, header, rows in [
        (
            "c5-periodic-forces",
            "solvent adduct region replica packmol_seed md_seed step C5_H_A H_Cl_A mean_T_K reference_force_kcal_mol_A solvated_force_kcal_mol_A solvent_force_kcal_mol_A",
            records,
        ),
        (
            "table-s6",
            "adduct C5_H_A solvent box1_kcal_mol_A box2_kcal_mol_A mean_kcal_mol_A",
            summary,
        ),
    ]:
        with (ROOT / "results" / (file + ".csv")).open("w", newline="") as out:
            writer = csv.writer(out, lineterminator="\n")
            writer.writerow(header.split())
            writer.writerows(rows)


if __name__ == "__main__":
    main()
