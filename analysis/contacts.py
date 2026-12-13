"""Check the frozen C4 cluster against the archived frame and the two local surfaces."""

import csv
import hashlib
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
NCI = ROOT / "nci"
FRAME = ROOT / "forces/ethylene-glycol/c4/step-2500"


def main():
    meta = json.loads((FRAME / "snapshot.json").read_text())
    assert meta["packing_seed"] == 121100 and meta["md_step"] == 2500
    xyz = FRAME / "solvated/geometry.xyz"
    assert hashlib.sha256(xyz.read_bytes()).hexdigest() == meta["geometry_sha256"]
    rows = [line.split() for line in xyz.read_text().splitlines()[2:]]
    ids = np.r_[1:61, 571:581, 241:251]
    pos = np.array([rows[i - 1][1:4] for i in ids], float)
    cl = np.load(NCI / "c4-density.npz", allow_pickle=False)
    assert (
        cl["version"] == "2.15.1" and cl["basis"] == "def2-tzvp" and cl["xc"] == "PBE"
    )
    assert np.array_equal(cl["source_indices"], ids)
    assert np.array_equal(cl["labels"], [rows[i - 1][0] for i in ids])
    assert np.array_equal(pos, cl["atoms"]) and np.isfinite(cl["density"]).all()
    assert np.allclose(cl["density"], cl["density"].T)
    assert abs(float(cl["energy"]) + 2392.85380740035) < 1e-8
    results = []
    for name, i, j, k, d, angle in [
        ("CH-O", 4, 19, 63, 2.05, 149),
        ("OH-F", 73, 79, 42, 2.14, 147),
    ]:
        surface = np.load(NCI / (name + "-fine.npz"), allow_pickle=False)
        u, v = pos[i] - pos[j], pos[k] - pos[j]
        dist = np.linalg.norm(v)
        alpha = np.degrees(np.arccos(u @ v / (np.linalg.norm(u) * dist)))
        assert round(dist, 2) == d and round(alpha) == angle
        assert abs(float(surface["distance"]) - dist) < 1e-9 and surface["level"] == 0.4
        eig = surface["eigenvalues"]
        assert eig[0] < eig[1] < 0 < eig[2]
        assert len(surface["rdg"]) == len(surface["signed"]) and np.all(
            surface["rdg"] >= 0
        )
        assert surface["faces"].max() < len(surface["verts"]) == len(surface["colors"])
        results.append(
            [
                name,
                ids[i],
                ids[j],
                ids[k],
                dist,
                alpha,
                float(surface["rho"]),
                float(eig[1]),
            ]
        )
    with (ROOT / "results/contacts.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            [
                "contact",
                "donor_frame",
                "hydrogen_frame",
                "acceptor_frame",
                "distance_A",
                "angle_deg",
                "rho_au",
                "lambda2_au",
            ]
        )
        writer.writerows(results)
    print("Verified both contacts against the archived periodic geometry.")


if __name__ == "__main__":
    main()
