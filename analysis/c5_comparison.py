"""Reproduce the INTa1/INTc1 C5 comparison in Table S5 and its accompanying text."""

import csv
import math

from intc1 import KCAL, ROOT, STANDARD, geometries, gibbs, mode, records, spectrum

DATA = ROOT / "protonation/c5"


def minimum(folder):
    (x,) = geometries(folder / "opt.xyz")
    freq = spectrum(folder / "opt.hess")
    assert len(freq) == 3 * len(x) and min(freq) >= 0
    return x


def reference(solvent, name):
    (folder,) = [
        p
        for family in ("c5", "intc1")
        if (p := DATA.parent / family / "references" / solvent / name).is_dir()
    ]
    x = minimum(folder)
    if name.startswith("hcl"):
        assert math.dist(x[-2], x[-1]) < 1.45
    else:
        assert len(x) == 26 and math.dist(x[0 if name == "inta1" else 4], x[25]) < 1.16
    return gibbs(folder)


def validate(x, branch, face, env):
    assert len(x) == 28 + 10 * int(env[2])

    def d(i, j):
        return math.dist(x[i], x[j])

    assert max(d(i, (i + 1) % 6) for i in range(6)) < 1.8
    assert d(5, 6) < 1.55 and d(0 if branch == "a" else 4, 25) < 1.16
    assert min(d(i, -1) for i in range(6)) > 2.04
    for i in range(26, len(x) - 2, 10):
        assert d(i, i + 4) < 1.15 and d(i + 3, i + 9) < 1.15
    a, b, c = [[p - q for p, q in zip(x[k], x[1])] for k in (0, 2, -2)]
    sign = sum(
        a[i] * (b[(i + 1) % 3] * c[(i + 2) % 3] - b[(i + 2) % 3] * c[(i + 1) % 3])
        for i in range(3)
    )
    assert sign * (1 if face == "a" else -1) > 0
    return d(1, -2), d(-2, -1)


def product(folder, branch, face, env):
    x = minimum(folder)
    ch, hcl = validate(x, branch, face, env)
    assert ch < 1.17 and hcl > 2.1
    assert math.dist(x[2], x[3]) < 1.37
    assert math.dist(x[5], x[4 if branch == "a" else 0]) < 1.38
    return gibbs(folder)


def rise(folder, branch, face, env):
    data = records(folder / "energies.csv")
    assert len(data) == 14
    energy = []
    contacts = []
    for i, (r, x) in enumerate(zip(data, geometries(folder / "path.xyz"), strict=True)):
        ch, hcl = validate(x, branch, face, env)
        assert abs(float(r["distance_A"]) - (2.4 - 0.1 * i)) < 1e-6
        assert abs(ch - float(r["distance_A"])) < 0.004
        if i == 0:
            assert hcl < 1.45
        if i == 13:
            assert hcl > 2.1
        if len(x) > 28:
            contacts.append(
                min(
                    math.dist(x[j], x[-1])
                    for k in range(26, len(x) - 2, 10)
                    for j in (k + 4, k + 9)
                )
            )
        energy.append(float(r["PW6B95_SMD_Eh"]))
    peaks = [
        i
        for i in range(1, len(energy) - 1)
        if energy[i] > max(energy[i - 1], energy[i + 1])
    ]
    value, end = max((energy[i] - min(energy[:i]), i) for i in peaks)
    return value * KCAL, energy.index(min(energy[:end])) + 1, end + 1, contacts


def compare():
    pairs = {}
    for group in ("products", "scans"):
        for folder in sorted((DATA / group).glob("*/*")):
            compound, face, env = folder.name.split("-")
            key = folder.parent.name, env, face
            pairs.setdefault(key, {}).setdefault(group, {})[compound[3]] = folder
    for (solvent, env, face), stages in sorted(pairs.items()):
        row = {"solvent": solvent, "model": env, "face": face}
        for group, label in [("products", "dG"), ("scans", "rise")]:
            vals = {}
            for branch in "ac":
                name = f"int{branch}1"
                key = f"{label}_{name}_kcal_mol"
                row[key] = ""
                if group == "scans":
                    row[name + "_start_point"] = row[name + "_peak_point"] = ""
                    row[name + "_min_OH_Cl_A"] = row[name + "_max_OH_Cl_A"] = ""
                if group not in stages:
                    continue
                folder = stages[group][branch]
                if group == "products":
                    acid = "hcl" if env == "eg0p" else "hcl-" + env
                    g = product(folder, branch, face, env)
                    vals[branch] = (
                        g - reference(solvent, name) - reference(solvent, acid)
                    ) * KCAL + STANDARD
                else:
                    value, start, peak, contacts = rise(folder, branch, face, env)
                    if contacts:
                        row[name + "_min_OH_Cl_A"] = f"{min(contacts):.4f}"
                        row[name + "_max_OH_Cl_A"] = f"{max(contacts):.4f}"
                    row[name + "_start_point"], row[name + "_peak_point"] = start, peak
                    vals[branch] = value
                row[key] = f"{vals[branch]:.4f}"
            row[label + "_c_minus_a_kcal_mol"] = (
                f"{vals['c'] - vals['a']:.4f}" if vals else ""
            )
        yield row


def glycol_saddle():
    folder = DATA / "inta1-glycol"
    (x,) = geometries(folder / "opt.xyz")
    freq, p, q = mode(folder / "opt.hess", x, "c5")
    assert p * q < 0 and min(abs(p), abs(q)) >= 0.1
    ts = validate(x, "a", "a", "eg0p")
    ends = []
    for branch in "fb":
        end = folder / ("end-" + branch)
        (start,) = geometries(end / "start.xyz")
        last = list(geometries(folder / "irc" / f"irc_IRC_{branch.upper()}_trj.xyz"))[
            -1
        ]
        assert max(math.dist(i, j) for i, j in zip(start, last, strict=True)) < 2e-5
        ends.append(validate(minimum(end), "a", "a", "eg0p"))
    product_end, reactant_end = sorted(ends)
    assert (
        product_end[0] < ts[0] < reactant_end[0]
        and product_end[1] > ts[1] > reactant_end[1]
    )
    assert product_end[0] < 1.17 and reactant_end[1] < 1.45
    barrier = (
        gibbs(folder) - reference("glycol", "inta1") - reference("glycol", "hcl")
    ) * KCAL + STANDARD
    return {
        "solvent": "glycol",
        "substrate": "INTa1",
        "site": "C5",
        "model": "eg0p",
        "face": "a",
        "mode_cm_inverse": f"{freq:.2f}",
        "delta_G_dagger_kcal_mol": f"{barrier:.4f}",
        "reactant_HCl_A": f"{reactant_end[1]:.4f}",
        "product_CH_A": f"{product_end[0]:.4f}",
    }


def write(name, rows):
    with (ROOT / "results" / f"c5-{name}.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    table = list(compare())
    assert sum(bool(row["dG_inta1_kcal_mol"]) for row in table) == 10
    assert sum(bool(row["rise_inta1_kcal_mol"]) for row in table) == 11
    saddle = glycol_saddle()
    write("comparison", table)
    write("inta1-barrier", [saddle])
