"""Reproduce the six saddle-point dipoles from the deposited ORCA property files."""

import csv
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEBYE_PER_AU = 2.541746


def dipole(path):
    lines = path.read_text().splitlines()

    def entry(label):
        (i,) = [
            k for k, s in enumerate(lines) if s.strip().startswith("&" + label + " ")
        ]
        return i

    mag = lines[entry("dipoleMagnitude")]
    assert "a.u." in mag
    start = entry("dipoleTotal") + 3
    vector = [float(line.split()[-1]) for line in lines[start : start + 3]]
    norm = math.hypot(*vector)
    assert len(vector) == 3 and abs(norm - float(mag.split()[-1])) < 1e-10
    return (*vector, float(mag.split()[-1]) * DEBYE_PER_AU)


def main():
    rows = []
    for src in sorted((ROOT / "orca").glob("ts_*/sp.property.txt")):
        _, site, sol, *_ = src.parent.name.split("_")
        x, y, z, d = dipole(src)
        rows.append((sol, "C" + site, x, y, z, d, src.relative_to(ROOT).as_posix()))
    assert {(s, k): round(d, 1) for s, k, _, _, _, d, _ in rows} == {
        ("chcl3", "C2"): 8.6,
        ("chcl3", "C4"): 13.6,
        ("chcl3", "C6"): 6.0,
        ("glycol", "C2"): 8.8,
        ("glycol", "C4"): 13.4,
        ("glycol", "C6"): 6.1,
    }
    with (ROOT / "results/dipoles.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            ["solvent", "site", "x_au", "y_au", "z_au", "dipole_D", "source"]
        )
        writer.writerows(sorted(rows))
    print("Reconstructed all six dipole moments.")


if __name__ == "__main__":
    main()
