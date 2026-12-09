"""Reconstruct ORCA quasi-RRHO thermochemistry and initial hydride branching."""

import csv
import math
import re
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
T = 363.15
HARTREE_TO_KCAL = 627.509474
RT = 0.00198720425864 * T


def section(text, label):
    return (
        text.split("$" + label + "\n", 1)[1].split("$", 1)[0].strip().splitlines()[1:]
    )


def properties(folder):
    hess = (folder / "ts.hess").read_text()

    def section(key):
        return (
            hess.split("$" + key + "\n", 1)[1].split("$", 1)[0].strip().splitlines()[1:]
        )

    frequencies = np.array(
        [float(t.split()[1]) for t in section("vibrational_frequencies") if t.strip()]
    )
    atoms = [row.split() for row in section("atoms") if row.strip()]
    xyz = [row.split() for row in (folder / "ts.xyz").read_text().splitlines()[2:]]
    masses = np.array([float(a[1]) for a in atoms])
    pos = np.array([list(map(float, a[2:5])) for a in atoms]) * 0.529177210903
    delta = pos - np.average(pos, weights=masses, axis=0)
    inertia = np.eye(3) * np.sum(masses[:, None] * delta**2) - delta.T @ (
        masses[:, None] * delta
    )
    # Changing units in det(I) changes only the common additive constant.
    rot = -0.5 * RT * np.linalg.slogdet(inertia)[1]
    coordinates = np.array([list(map(float, a[1:4])) for a in xyz])
    d1 = np.linalg.norm(pos[:, None] - pos, axis=2)
    d2 = np.linalg.norm(coordinates[:, None] - coordinates, axis=2)
    assert np.max(np.abs(d1 - d2)) < 1e-5
    positive = frequencies[frequencies > 1e-5]
    negative = frequencies[frequencies < -1e-5]
    assert len(positive) == 3 * len(atoms) - 7 and len(negative) == 1
    data = (folder / "sp.property.txt").read_text()
    if not re.search(r"&Converged\s+\[[^]]+\]\s+true", data):
        raise ValueError(f"Unconverged single point in {folder}")
    coordinate_block = data.split("&CartesianCoordinates", 1)[1].splitlines()[
        1 : 1 + len(atoms)
    ]
    sp_atoms = [line.split() for line in coordinate_block]
    assert [a[0] for a in sp_atoms] == [a[0] for a in atoms] == [a[0] for a in xyz]
    sp_positions = np.array([a[1:4] for a in sp_atoms], dtype=float) * 0.529177210903
    sp_distances = np.linalg.norm(sp_positions[:, None] - sp_positions, axis=2)
    assert np.max(np.abs(sp_distances - d1)) < 1e-5
    energy = float(re.search(r"&FinalEnergy\s+\[[^]]+\]\s+([\d.+Ee-]+)", data)[1])
    modes = section("normal_modes")
    n = len(frequencies)
    mode_no = int(np.argmin(frequencies))
    vec = np.zeros(n)
    for start in range(0, len(modes), n + 1):
        block = modes[start : start + n + 1]
        ids = list(map(int, block[0].split()))
        if mode_no not in ids:
            continue
        poscol = ids.index(mode_no) + 1
        for line in block[1:]:
            fields = line.split()
            vec[int(fields[0])] = float(fields[poscol])
    vec = vec.reshape(-1, 3)
    site = int(folder.name.split("_")[1])
    carbon = {4: 0, 6: 2, 2: 4}[site]
    hyd = 25
    bor = 26

    def bond_gradient(atom):
        u = pos[atom] - pos[hyd]
        return u / np.linalg.norm(u)

    deriv_bh = bond_gradient(bor) @ (vec[bor] - vec[hyd])
    deriv_ch = bond_gradient(carbon) @ (vec[carbon] - vec[hyd])
    assert deriv_bh * deriv_ch < 0
    return energy, positive, rot, negative[0]


PLANCK = 6.62607015e-34
BOLTZMANN = 1.380649e-23
C_LIGHT = 299792458.0
HARTREE = 4.3597447222071e-18
BOHR_M = 5.29177210903e-11
AMU_KG = 1.66053906660e-27


def terms(nu, moments, mass, temp, reference_cm):
    """Return thermal terms in Hartree at 1 atm and rotational symmetry number one."""
    kt = BOLTZMANN * temp
    rt = kt / HARTREE
    frequency = C_LIGHT * 100 * nu
    x = PLANCK * frequency / kt
    occupation = x / np.expm1(x)
    entropy_ho = occupation - np.log(-np.expm1(-x))
    mu = PLANCK / (8 * np.pi**2 * frequency)
    bav = moments.mean()
    reduced = mu * bav / (mu + bav)
    entropy_rotor = 0.5 * (1 + np.log(8 * np.pi**3 * reduced * kt / PLANCK**2))
    weight = 1 / (1 + (reference_cm / nu) ** 4)
    vib_entropy = rt * np.sum(weight * entropy_ho + (1 - weight) * entropy_rotor)
    rot_partition = (
        np.sqrt(np.pi * np.prod(moments)) * (8 * np.pi**2 * kt / PLANCK**2) ** 1.5
    )
    trans_partition = (2 * np.pi * mass * kt / PLANCK**2) ** 1.5 * kt / 101325.0
    ret = {
        "Zero point energy": rt * np.sum(x) / 2,
        "Thermal vibrational correction": rt * np.sum(occupation),
        "Vibrational entropy": vib_entropy,
        "Rotational entropy": rt * (1.5 + np.log(rot_partition)),
        "Translational entropy": rt * (2.5 + np.log(trans_partition)),
    }
    # Nonlinear rotor and translations contribute 3 kT to U; pV adds kT to H.
    ret["G-E(el)"] = (
        ret["Zero point energy"]
        + ret["Thermal vibrational correction"]
        + 4 * rt
        - vib_entropy
        - ret["Rotational entropy"]
        - ret["Translational entropy"]
    )
    return ret


def calculate(folder):
    e, nu, _, _ = properties(folder)
    source = (folder / "qrrho-excerpt.txt").read_text()
    for pattern in (
        r"Quasi RRHO\s+\.\.\.\s+True",
        r"Cut-Off Frequency\s+\.\.\.\s+1\.00 cm\^-1",
        r"Symmetry Number:\s+1\b",
        r"Pressure\s+\.\.\.\s+1\.00 atm",
        r"THERMOCHEMISTRY AT 298\.15K",
    ):
        if not re.search(pattern, source):
            raise ValueError(f"Unmatched ORCA thermochemistry settings in {folder}")
    ref = float(re.search(r"reference frequency of (\S+) cm-1", source)[1])
    if ref != 100 or min(nu) <= 1:
        raise ValueError(f"Unexpected reference frequency or modes in {folder}")
    atoms = [row.split() for row in section((folder / "ts.hess").read_text(), "atoms")]
    masses = np.array([a[1] for a in atoms], float) * AMU_KG
    xyz = np.array([a[2:5] for a in atoms], float) * BOHR_M
    xyz -= np.average(xyz, weights=masses, axis=0)
    tensor = xyz.T @ (masses[:, None] * xyz)
    principal = np.linalg.eigvalsh(np.trace(tensor) * np.eye(3) - tensor)
    check = terms(nu, principal, masses.sum(), 298.15, ref)
    errors = {}
    for label, value in check.items():
        archive = float(
            re.search(
                r"^" + re.escape(label) + r"\s+\.\.\.\s+([-+.\deE]+) Eh",
                source,
                re.MULTILINE,
            )[1]
        )
        errors[label] = (value - archive) * HARTREE_TO_KCAL
        if abs(errors[label]) > 0.002:
            raise ValueError(f"Failed ORCA 298.15 K validation of {label} in {folder}")
    g298 = check["G-E(el)"]
    g363 = terms(nu, principal, masses.sum(), T, ref)["G-E(el)"]
    return e, g298, g363, errors


def analyze():
    rows = []
    for solvent in ("chcl3", "glycol"):
        data = {
            int(d.name.split("_")[1]): calculate(d)
            for d in (ROOT / "orca").glob(f"ts_*_{solvent}_*")
        }
        if set(data) != {2, 4, 6}:
            raise ValueError(f"Missing ORCA saddles in {solvent}")
        e4, g4_298, g4_363, err4 = data[4]
        for site in (4, 2, 6):
            e, g298, g363, err = data[site]
            rows.append(
                {
                    "solvent": solvent,
                    "site": site,
                    "qRRHO_reference_cm-1": 100,
                    "relative_G298_kcal_mol": ((e - e4) + (g298 - g4_298))
                    * HARTREE_TO_KCAL,
                    "relative_G363_kcal_mol": ((e - e4) + (g363 - g4_363))
                    * HARTREE_TO_KCAL,
                    "G_minus_E_298_Eh": g298,
                    "G_minus_E_363_Eh": g363,
                    "G_minus_E_298_minus_ORCA_kcal_mol": err["G-E(el)"],
                    "relative_G298_minus_ORCA_kcal_mol": err["G-E(el)"]
                    - err4["G-E(el)"],
                    "largest_298_term_error_kcal_mol": max(
                        abs(v) for v in err.values()
                    ),
                }
            )
    return rows


def write_table(name, rows):
    destination = ROOT / "results" / name
    with destination.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {k: f"{v:.10f}" if isinstance(v, float) else v for k, v in row.items()}
            )


def figure_two_shifts(thermochemistry):
    """Check the corrected 298 K worksheet against the Hessians and form solvent shifts."""
    with (ROOT / "results/figure-2-energies-298K.csv").open() as stream:
        records = list(csv.DictReader(stream))
    barriers = {}
    conversion = 627.50947  # Value used in the original worksheet.
    for solvent, code in (("chloroform", "chcl3"), ("ethylene_glycol", "glycol")):
        selected = [r for r in records if r["solvent"] == solvent]
        species = {r["species"]: r for r in selected}
        if len(selected) != 5 or set(species) != {
            "triarylborohydride",
            "3-fluoro-N-benzylpyridinium",
            "TS_C2",
            "TS_C4",
            "TS_C6",
        }:
            raise ValueError(f"Incomplete Figure 2 species set for {solvent}")
        gibbs = {}
        for name, row in species.items():
            gibbs[name] = float(row["electronic_energy_Eh"]) + float(
                row["thermal_correction_Eh"]
            )
            if abs(gibbs[name] - float(row["G298_Eh"])) > 1e-10:
                raise ValueError(f"Inconsistent Gibbs energy for {name} in {solvent}")
        reference = gibbs["triarylborohydride"] + gibbs["3-fluoro-N-benzylpyridinium"]
        for r in thermochemistry:
            if r["solvent"] != code:
                continue
            site = r["site"]
            saddle = gibbs[f"TS_C{site}"]
            barrier = (saddle - reference) * conversion
            if (
                abs(
                    barrier
                    - float(
                        species[f"TS_C{site}"]["delta_G_from_separate_ions_kcal_mol"]
                    )
                )
                > 1e-5
                or abs(
                    (saddle - gibbs["TS_C4"]) * conversion - r["relative_G298_kcal_mol"]
                )
                > 3e-5
            ):
                raise ValueError(
                    f"Worksheet or archived ORCA mismatch at C{site} in {solvent}"
                )
            barriers[solvent, site] = barrier
    return [
        {
            "site": site,
            "T_K": 298.15,
            "chloroform_kcal_mol": barriers["chloroform", site],
            "ethylene_glycol_kcal_mol": barriers["ethylene_glycol", site],
            "ethylene_glycol_minus_chloroform_kcal_mol": barriers[
                "ethylene_glycol", site
            ]
            - barriers["chloroform", site],
        }
        for site in (4, 2, 6)
    ]


if __name__ == "__main__":
    rows = analyze()
    write_table("transition-state-thermochemistry.csv", rows)
    with (ROOT / "results/table-1.csv").open() as stream:
        experiment = {r["Entry"]: r for r in csv.DictReader(stream)}
    branching = []
    for solvent, entry in (("chcl3", "1"), ("glycol", "9")):
        free = {
            r["site"]: r["relative_G363_kcal_mol"]
            for r in rows
            if r["solvent"] == solvent
        }
        ratio = 1 / sum(math.exp(-free[site] / RT) for site in (2, 6))
        branching.append(
            {
                "solvent": solvent,
                "T_K": T,
                "C4_over_C2_plus_C6": ratio,
                "upper_4b_yield_percent_if_irreversible": 100 / (1 + ratio),
                "Table_1_entry": entry,
                "measured_4b_percent": int(
                    experiment[entry]["Tetrahydropyridine yield (%)"]
                ),
                "reported_2b_over_4b": float(
                    experiment[entry]["Reported product ratio"]
                ),
            }
        )
    write_table("branching.csv", branching)
    write_table("figure-2-solvent-shifts.csv", figure_two_shifts(rows))
