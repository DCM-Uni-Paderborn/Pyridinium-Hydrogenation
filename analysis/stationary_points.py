"""Reproduce the geometric and vibrational checks in the computational supplement."""

import csv
import math
import re
from itertools import pairwise
from pathlib import Path

from protonation import read_xyz

ROOT = Path(__file__).resolve().parents[1]
P = ROOT / "protonation"
S = P / "stationary"


def frames(path):
    lines = path.read_text().splitlines()
    assert len(lines) % 32 == 0 and lines
    for start in range(0, len(lines), 32):
        block = lines[start : start + 32]
        atoms, x = read_xyz(block)
        assert atoms[:7] == ["C", "C", "C", "N", "C", "C", "F"]
        yield float(block[1].split()[-1]), x


def xyz(path):
    (point,) = frames(path)
    return point


def scan_seed(key, step):
    source = (P / key / "geometries.xyz").read_text().splitlines()
    assert (S / key / "start.xyz").read_text().splitlines() == source[
        (step - 1) * 32 : step * 32
    ]


def distances(x):
    def d(i, j):
        return math.dist(x[i], x[j])

    assert max(d(i, (i + 1) % 6) for i in range(6)) < 1.7
    assert d(5, 6) < 1.55 and d(3, 7) < 1.65 and d(1, 26) < 1.2
    assert min(d(i, 29) for i in range(6)) > 2.04
    return {
        k: d(i, j)
        for k, i, j in [
            ("C3_H", 5, 28),
            ("N_H", 3, 28),
            ("H_Cl", 28, 29),
            ("C2_C3", 4, 5),
            ("N_C2", 3, 4),
            ("C3_C4", 5, 0),
        ]
    }


def characterize_ts(folder, x):
    raw = (folder / "ts.hess").read_text()
    h = [l.split() for l in raw.split("$atoms")[1].strip().splitlines()[1:31]]
    for i in range(1, 30):
        for j in range(3):
            assert (
                abs(
                    (float(h[i][j + 2]) - float(h[0][j + 2])) * 0.529177211
                    - (x[i][j] - x[0][j])
                )
                < 1e-6
            )
    f = [
        float(l.split()[1])
        for l in raw.split("$vibrational_frequencies")[1].strip().splitlines()[1:91]
    ]
    assert len(f) == 90 and min(f[7:]) > 0 and f[6] < 0 and not any(f[:6])
    lines = raw.split("$normal_modes")[1].strip().splitlines()
    assert lines[92].split()[1] == "6"
    v = [float(l.split()[2]) for l in lines[93:183]]

    def project(i, j):
        return sum(
            (x[i][k] - x[j][k]) * (v[3 * i + k] - v[3 * j + k]) for k in range(3)
        ) / math.dist(x[i], x[j])

    assert project(5, 28) * project(28, 29) < 0
    return f[6]


def endpoint(folder):
    lines = (folder / "frequencies.txt").read_text()
    f = [float(v) for v in re.findall(r"^\s*\d+:\s+(-?\d+\.\d+) cm\*\*-1", lines, re.M)]
    assert len(f) == 90 and min(f[6:]) > 0 and not any(f[:6])
    _, x = xyz(folder / "opt.xyz")
    d = distances(x)
    return min(f[6:]), d


def record(key, which, freq, d, setting="", direction="", steps=""):
    return dict(
        profile=key,
        structure=which,
        initial_mEh=setting,
        direction=direction,
        branch_points=steps,
        lowest_frequency_cm_inverse=f"{freq:.2f}",
        **{k + "_A": f"{v:.5f}" for k, v in d.items()},
    )


def analyze():
    with (S / "paths.csv").open() as stream:
        paths = list(csv.DictReader(stream))
    failed = "glycol/inta3-b-c3-a"
    scan_seed(failed, 9)
    assert "MaxIter 120" in (S / failed / "ts.inp").read_text()
    expected = {p.relative_to(P).as_posix() for p in P.glob("*/inta3-*-c3-*")}
    assert len(expected) == 8 and failed in expected
    assert {row["profile"] for row in paths} == expected - {failed}
    assert (
        len(paths)
        == len({(row["profile"], row["branch_suffix"]) for row in paths})
        == 9
    )
    seen = set()
    for row in paths:
        key = row["profile"]
        seed = int(row["seed_step"])
        scan_seed(key, seed)
        folder = S / key
        et, x = xyz(folder / "ts.xyz")
        ts = distances(x)
        if key not in seen:
            seen.add(key)
            yield record(key, "saddle", characterize_ts(folder, x), ts)
        types = {}
        for side in ("b", "f"):
            branch = folder / (side + row["branch_suffix"])
            inp = ((branch if row["branch_suffix"] else folder) / "irc.inp").read_text()
            assert float(inp.split("DE_Init_Displ")[1].split()[0]) == float(
                row["displacement_mEh"]
            )
            track = list(frames(branch / "path.xyz"))
            assert all(b < a for a, b in pairwise([et] + [e for e, _ in track]))
            end, x = xyz(branch / "start.xyz")
            assert (
                abs(track[-1][0] - end) < 1e-8
                and max(math.dist(i, j) for i, j in zip(track[-1][1], x)) < 1e-6
            )
            irc = distances(x)
            f, d = endpoint(branch)
            if d["C3_H"] < 1.2:
                label = "INTa4 with chloride"
                assert d["H_Cl"] > 1.65 and d["N_C2"] < 1.36 and d["C2_C3"] > 1.42
                assert irc["C3_H"] < ts["C3_H"] and irc["H_Cl"] > ts["H_Cl"]
            else:
                label = "INTa3 with HCl"
                assert d["C3_H"] > 1.55 and d["H_Cl"] < 1.42 and d["C2_C3"] < 1.40
                assert irc["C3_H"] > ts["C3_H"] and irc["H_Cl"] < ts["H_Cl"]
            types[label] = d
            yield record(key, label, f, d, row["displacement_mEh"], side, len(track))
        assert len(types) == 2
        reactant, product = types["INTa3 with HCl"], types["INTa4 with chloride"]
        assert product["N_C2"] < reactant["N_C2"]
        assert product["C2_C3"] > reactant["C2_C3"]
    starts = sorted(S.glob("*/4b-*-n-lp"))
    assert len(starts) == 4 and {folder.relative_to(S) for folder in starts} == {
        folder.relative_to(P) for folder in P.glob("*/4b-*-n-lp")
    }
    for folder in starts:
        key = folder.relative_to(S).as_posix()
        scan_seed(key, 14)
        f, d = endpoint(folder)
        assert d["N_H"] < 1.18 and d["H_Cl"] > 1.6 and d["C3_C4"] < 1.38
        yield record(key, "N-protonated 4b with chloride", f, d)


if __name__ == "__main__":
    rows = list(analyze())
    out = ROOT / "results" / "stationary-points.csv"
    with out.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Checked {len(rows)} stationary-point records.")
