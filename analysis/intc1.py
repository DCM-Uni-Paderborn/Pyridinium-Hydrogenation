"""Reproduce the two tables for HCl protonation of INTc1 from archived ORCA data."""

import csv
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "protonation/intc1"
KCAL = 627.509474
T = 363.15
STANDARD = -0.00198720425864 * T * math.log(0.08205736608 * T)
SITE = {"c3": 5, "c5": 1}


def records(file):
    with file.open(newline="") as stream:
        return list(csv.DictReader(stream))


def write(name, rows):
    with (ROOT / "results" / f"intc1-{name}.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def geometries(file):
    data = file.read_text().splitlines()
    size = int(data[0]) + 2
    assert len(data) % size == 0
    for i in range(0, len(data), size):
        frame = [line.split() for line in data[i + 2 : i + size]]
        assert len(frame) == int(data[i]) == size - 2
        if size in (30, 40):
            assert [r[0] for r in frame[:7]] == list("CCCNCCF")
            assert [r[0] for r in frame[-2:]] == ["H", "Cl"]
        yield [tuple(map(float, r[1:4])) for r in frame]


def distances(x, site):
    def d(i, j):
        return math.dist(x[i], x[j])

    assert max(d(i, (i + 1) % 6) for i in range(6)) < 1.8
    assert d(5, 6) < 1.55 and d(4, 25) < 1.2
    assert min(d(i, -1) for i in range(6)) > 2.04
    return d(SITE[site], -2), d(-2, -1)


def profiles():
    pairs = {}
    for folder in sorted((DATA / "scans").glob("*/*")):
        site, face, env = folder.name.split("-")
        case = folder.parent.name, env, face
        rows = records(folder / "energies.csv")
        assert len(rows) == 14
        for i, (r, x) in enumerate(
            zip(rows, geometries(folder / "path.xyz"), strict=True)
        ):
            ch, _ = distances(x, site)
            assert abs(float(r["distance_A"]) - (2.4 - 0.1 * i)) < 1e-6
            assert abs(ch - float(r["distance_A"])) < 0.001
        e = [float(r["PW6B95_SMD_Eh"]) for r in rows]
        peaks = [i for i in range(1, len(e) - 1) if e[i] > max(e[i - 1], e[i + 1])]
        rise, j = max((e[i] - min(e[:i]), i) for i in peaks)
        k = e.index(min(e[:j]))
        pairs.setdefault(case, {})[site] = (rise * KCAL, 2.4 - 0.1 * k, 2.4 - 0.1 * j)
    assert len(pairs) == 8
    for (solvent, env, face), pair in sorted(pairs.items()):
        row = {"solvent": solvent, "model": env, "face": face}
        for site in SITE:
            value, start, peak = pair[site]
            row[site + "_rise_kcal_mol"] = f"{value:.2f}"
            row[site + "_start_A"] = f"{start:.2f}"
            row[site + "_peak_A"] = f"{peak:.2f}"
        yield row


def spectrum(path):
    raw = path.read_text().split("$vibrational_frequencies")[1].strip().splitlines()
    return [float(r.split()[1]) for r in raw[1 : 1 + int(raw[0])]]


def mode(path, x, site):
    freq = spectrum(path)
    n = 3 * len(x)
    assert len(freq) == n and freq[6] < 0 and min(freq[7:]) > 0 and not any(freq[:6])
    raw = path.read_text().split("$normal_modes")[1].strip().splitlines()
    assert raw[n + 2].split()[1] == "6"
    v = [float(r.split()[2]) for r in raw[n + 3 : 2 * n + 3]]

    def project(i, j):
        return sum(
            (x[i][k] - x[j][k]) * (v[3 * i + k] - v[3 * j + k]) for k in range(3)
        ) / math.dist(x[i], x[j])

    h = len(x) - 2
    return freq[6], project(SITE[site], h), project(h, h + 1)


def gibbs(folder):
    (r,) = records(folder / "energies.csv")
    return float(r["PW6B95_SMD_Eh"]) + float(r["G_minus_E_363.15K_1atm_Eh"])


def barriers():
    for path in sorted((DATA / "paths").glob("*/*")):
        solvent = path.parent.name
        site, face, env = path.name.split("-")
        (x,) = geometries(path / "ts.xyz")
        freq, p, q = mode(path / "ts.hess", x, site)
        assert p * q < 0 and min(abs(p), abs(q)) >= 0.1
        ts = distances(x, site)
        ends = []
        for branch in "fb":
            end = path / ("end-" + branch)
            assert min(spectrum(end / "opt.hess")) >= 0
            (geom,) = geometries(end / "opt.xyz")
            (start,) = geometries(end / "start.xyz")
            last = list(geometries(path / f"irc_IRC_{branch.upper()}_trj.xyz"))[-1]
            assert max(math.dist(i, j) for i, j in zip(start, last, strict=True)) < 2e-5
            ends.append(distances(geom, site))
        product, reactant = sorted(ends)
        assert product[0] < ts[0] < reactant[0] and product[1] > ts[1] > reactant[1]
        assert product[0] < 1.2 and reactant[1] < 1.5
        refs = DATA / "references" / solvent
        donor = "hcl" if env == "eg0p" else "hcl-" + env
        for ref in (refs / "intc1", refs / donor):
            assert min(spectrum(ref / "opt.hess")) >= 0
        dg = (
            KCAL * (gibbs(path) - gibbs(refs / "intc1") - gibbs(refs / donor))
            + STANDARD
        )
        yield {
            "solvent": solvent,
            "model": env,
            "face": face,
            "site": site,
            "mode_cm_inverse": f"{freq:.2f}",
            "delta_G_dagger_kcal_mol": f"{dg:.3f}",
            "reactant_HCl_A": f"{reactant[1]:.4f}",
            "product_CH_A": f"{product[0]:.4f}",
        }


def check_searches():
    searches = list((DATA / "c5-glycol-searches").iterdir())
    assert len(searches) == 14
    for folder in searches:
        if (folder / "ts.hess").exists():
            (x,) = geometries(folder / "ts.xyz")
            _, p, q = mode(folder / "ts.hess", x, "c5")
            assert min(abs(p), abs(q)) < 0.1
        else:
            assert "incomplete optimization" in (folder / "mode.txt").read_text()


if __name__ == "__main__":
    scans = list(profiles())
    paths = list(barriers())
    assert len(paths) == 5
    check_searches()
    write("profiles", scans)
    write("barriers", paths)
