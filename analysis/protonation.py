"""Reconstruct Figure S2 from relaxed geometries and ORCA single-point excerpts."""

import argparse
import csv
import math
import re
from collections import Counter, defaultdict
from itertools import pairwise
from pathlib import Path
from xml.sax.saxutils import escape

ROOT = Path(__file__).resolve().parents[1]
SCAN = ROOT / "protonation"
SOLVENT = {"chcl3": "chloroform", "glycol": "1,2-ethanediol"}
KCAL = 627.509474


def read_xyz(block):
    rows = [line.split() for line in block[2:]]
    atoms = [row[0] for row in rows]
    assert len(rows) == int(block[0]) == 30 and atoms[-2:] == ["H", "Cl"]
    xyz = [tuple(map(float, row[1:4])) for row in rows]
    return atoms, xyz


def first_event(atoms, xyz, site):
    def d(i, j):
        return math.dist(xyz[i], xyz[j])

    if site != "n" and d(3, 28) < 1.26:
        return "off-target-H"
    if (
        min(
            d(i, j)
            for i, a in enumerate(atoms)
            if a == "C"
            for j, b in enumerate(atoms)
            if b == "Cl"
        )
        < 2.04
    ):
        return "C-Cl"
    if d(4, 5) > 1.80:
        return "ring-opening"
    if d(1, 26) > 1.35:
        return "C5-H26-loss"
    return ""


def energy(block, solvent, stem):
    assert block.startswith(stem + ".out]\n")
    assert all(
        t in block
        for t in (
            "Program Version 6.0.0",
            "SCF CONVERGED AFTER",
            "ORCA TERMINATED NORMALLY",
            "PW6B95 D3BJ def2-QZVP",
            f'SMDsolvent "{solvent}"',
            f"0 1 {stem}.xyz",
        )
    )

    def number(pattern):
        (val,) = re.findall(pattern + r"\s+([-0-9.]+)", block)
        return float(val)

    total = number("FINAL SINGLE POINT ENERGY")
    assert (
        abs(
            total
            - number("Total Energy after SMD CDS correction =")
            - number("Dispersion correction")
        )
        < 2e-9
    )
    return total


def curves(export=None):
    data = defaultdict(list)
    exclusions = Counter()
    table = []
    with (SCAN / "scans.csv").open() as f:
        specs = list(csv.DictReader(f))
    assert len({r["profile"] for r in specs}) == len(specs) == 44
    for spec in specs:
        key = spec["profile"]
        sol, species, site = (spec[k] for k in ("solvent", "species", "site"))
        target = int(spec["target_atom_1based"]) - 1
        assert target == {"c3": 5, "c4": 0, "n": 3}[site]
        stop = 1.03 if site == "n" else 1.10
        folder = SCAN / key
        inp = (folder / "scan.inp").read_text()
        assert f"Scan B {target} 28 = 2.40, {stop:.2f}, 14 end" in inp
        assert (
            f"CPCM({SOLVENT[sol]})" in inp
            and "r2SCAN-3c" in inp
            and "xyzfile 0 1 start.xyz" in inp
        )
        labels, x = read_xyz((folder / "start.xyz").read_text().splitlines())
        # Match the double bonds in the structural drawings to the starting coordinates.
        short = [i for i in range(6) if math.dist(x[i], x[(i + 1) % 6]) < 1.37]
        assert short == {"inta3": [4], "intc2": [2, 5], "4b": [5]}[species]
        assert labels[6] == "F" and math.dist(x[5], x[6]) < 1.50
        assert labels.count("Cl") == (2 if species == "intc2" else 1)
        assert (
            abs(math.dist(x[28], x[29]) - 1.29) < 1e-6
            and abs(math.dist(x[28], x[target]) - 2.4) < 1e-6
        )
        blocks = (folder / "energies.txt").read_text().split("[")[1:]
        lines = (folder / "geometries.xyz").read_text().splitlines(keepends=True)
        assert len(blocks) == 14 and len(lines) == 14 * 32
        events = ""
        cut = ""
        coords = []
        for i, block in enumerate(blocks):
            step = i + 1
            stem = f"smd{step:03}"
            xyz = lines[32 * i : 32 * step]
            atoms, pos = read_xyz(xyz)
            assert atoms == labels
            r = math.dist(pos[target], pos[28])
            assert abs(r - (2.4 - i * (2.4 - stop) / 13)) < 0.004
            sp = folder.parent / "single-points" / (stem + ".inp")
            command = sp.read_text()
            assert (
                f"0 1 {stem}.xyz" in command
                and f'SMDsolvent "{SOLVENT[sol]}"' in command
            )
            assert "PW6B95 D3BJ def2-QZVP" in command
            if export:
                path = export / key
                path.mkdir(exist_ok=True, parents=True)
                (path / (stem + ".xyz")).write_text("".join(xyz))
                (path / sp.name).write_bytes(sp.read_bytes())
            e = energy(block, SOLVENT[sol], stem)
            if i == 0:
                reference = e
            rel = (e - reference) * KCAL
            if not events:
                events = first_event(atoms, pos, site)
                if events:
                    cut = step
                else:
                    coords.append((r, rel))
            table.append(
                {
                    "profile": key,
                    "step": step,
                    "XH_A": f"{r:.8f}",
                    "PW6B95_Eh": f"{e:.12f}",
                    "delta_E_kcal_mol": f"{rel:.8f}",
                    "displayed": int(not events),
                    "exclusion_from_step": cut,
                    "exclusion_reason": events,
                }
            )
        exclusions[events] += 1
        if not coords:
            assert key == "chcl3/4b-b-c4-a"
            continue
        energies = [e for _, e in coords]
        if site == "n":
            assert all(a > b for a, b in pairwise(energies))
        elif species == "inta3":
            assert energies[-1] < 0 < max(energies)
        else:
            assert all(a < b for a, b in pairwise(energies[5:]))
        data[sol, species, site].append(coords)
    assert exclusions == {
        "": 36,
        "C-Cl": 4,
        "off-target-H": 1,
        "ring-opening": 2,
        "C5-H26-loss": 1,
    }
    assert len(table) == 616 and sum(r["displayed"] for r in table) == 592
    for sol in SOLVENT:
        assert len(data[sol, "4b", "n"]) == 2
        a = [line[10][1] for line in data[sol, "inta3", "c3"]]
        b = [
            line[10][1]
            for spec in ("intc2", "4b")
            for site in ("c3", "c4")
            for line in data[sol, spec, site]
        ]
        assert max(a) < min(b)
    with (ROOT / "results/protonation.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=table[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(table)
    print("44 scans, 616 points. Plotted 592 points in 43 profiles.")
    return data


def figure(data):
    # All panels share the limits and the direction of the constrained coordinate.
    w, h = 476.22, 296
    ink = "#172F43"
    colors = {"c3": "#0868AB", "c4": "#C14C08", "n": "#007463"}
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="168mm" height="{h / w * 168:.5f}mm" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="white"/>',
    ]

    def text(x, y, t, size=8.5, bold=False, anchor="middle", rotate=0, style="normal"):
        svg.append(
            f'<text transform="translate({x:.3f} {y:.3f}) rotate({rotate})" text-anchor="{anchor}" font-family="Arial, Helvetica, sans-serif" font-size="{size}" font-style="{style}" font-weight="{700 if bold else 400}" fill="{ink}">{escape(t)}</text>'
        )

    def line(x1, y1, x2, y2, c, weight=0.5):
        svg.append(
            f'<line x1="{x1:.3f}" y1="{y1:.3f}" x2="{x2:.3f}" y2="{y2:.3f}" stroke="{c}" stroke-width="{weight}"/>'
        )

    def draw(pts, site, weight):
        style = {
            "c3": "",
            "c4": ' stroke-dasharray="3.1 2.0"',
            "n": ' stroke-dasharray="6.0 1.7 1.0 1.7"',
        }[site]
        xy = " ".join(f"{x:.3f},{y:.3f}" for x, y in pts)
        svg.append(
            f'<polyline points="{xy}" fill="none" stroke="{colors[site]}" stroke-width="{weight}" stroke-linejoin="round" stroke-linecap="round"{style}/>'
        )

    def structure(mid, species):
        # N is below C4, with C2 and C3 to the right, as drawn in Scheme 5.
        cx, cy = mid + 5, 43
        r = 15
        dx = r * math.sqrt(3) / 2
        ring = [
            (cx, cy - r),
            (cx - dx, cy - r / 2),
            (cx - dx, cy + r / 2),
            (cx, cy + r),
            (cx + dx, cy + r / 2),
            (cx + dx, cy - r / 2),
        ]
        for idx, (p, q) in enumerate(pairwise([*ring, ring[0]])):
            line(*p, *q, ink, 1.05)
            if (
                (idx == 4 and species == "inta3")
                or (idx == 5 and species != "inta3")
                or (idx == 2 and species == "intc2")
            ):
                inner = [
                    (cx + 0.79 * (x - cx), cy + 0.79 * (y - cy)) for x, y in (p, q)
                ]
                line(*inner[0], *inner[1], ink, 0.94)
        line(cx + dx, cy - r / 2, cx + dx + 9, cy - r / 2 - 5.2, ink, 1.0)
        text(cx + dx + 13, cy - r / 2 - 4.9, "F", 9.5)
        line(cx, cy + r, cx, cy + r + 8.3, ink, 1.0)
        text(cx, cy + r + 16, "Bn", 9.0)
        svg.append(f'<circle cx="{cx}" cy="{cy + r}" r="5.0" fill="white"/>')
        if species == "intc2":
            text(cx + 5.9, cy + r + 1, "+", 8.6, True)
            text(cx - 23, cy + r + 4, "Cl⁻", 9.1)
        if species == "4b":
            svg.append(
                f'<circle cx="{cx}" cy="{cy + r}" r="5.6" fill="#E0F4EF" stroke="{colors["n"]}" stroke-width="0.7"/>'
            )
            svg.append(
                f'<text x="{cx}" y="{cy + r + 3.1}" text-anchor="middle" fill="{colors["n"]}" font-family="Arial, Helvetica, sans-serif" font-size="9" font-weight="700">N</text>'
            )
        else:
            text(cx, cy + r + 3.0, "N", 9.2)
        for site, x, y, tx, ty in [
            ("c3", cx + dx, cy - r / 2, cx + dx + 15, cy - 0.8),
            ("c4", cx, cy - r, cx - 7, cy - r - 4),
        ]:
            if site == "c4" and species == "inta3":
                continue
            c = colors[site]
            svg.append(f'<circle cx="{x}" cy="{y}" r="2.45" fill="{c}"/>')
            svg.append(
                f'<text x="{tx}" y="{ty}" text-anchor="middle" font-family="Arial, Helvetica, sans-serif" font-size="8.5" font-weight="700" fill="{c}">{site.upper()}</text>'
            )
        if species == "4b":
            text(mid - 37, 46, "4b", 10.8, True)
        else:
            text(mid - 53, 46, "INT", 10.8, True, anchor="start")
            text(
                mid - 35.3,
                48.2,
                "a" if species == "inta3" else "c",
                7.9,
                True,
                anchor="start",
            )
            text(
                mid - 30.5,
                46,
                "3" if species == "inta3" else "2",
                10.8,
                True,
                anchor="start",
            )

    for x, s, t in [
        (101, "c3", "Protonation at C3"),
        (204, "c4", "Protonation at C4"),
        (307, "n", "Protonation at N"),
    ]:
        draw([(x, 7.5), (x + 18, 7.5)], s, 1.45)
        text(x + 23, 10.5, t, 9, anchor="start")
    for row, sol in enumerate(["chcl3", "glycol"]):
        ytop = 78 + row * 98
        height = 89
        text(
            9,
            ytop + height / 2,
            ["Chloroform", "Ethylene glycol"][row],
            9.2,
            True,
            rotate=-90,
        )
        text(20, ytop + height / 2, "ΔE (kcal mol⁻¹)", 8.65, rotate=-90)
        for col, species in enumerate(("inta3", "intc2", "4b")):
            x0 = 45 + col * 148
            width = 126
            mid = x0 + width / 2
            if row == 0:
                structure(mid, species)

            def yval(y, ytop=ytop, height=height):
                return ytop + height * (44 - y) / 68

            def xval(x, x0=x0, width=width):
                return x0 + width * (2.42 - x) / 1.44

            for y in range(-20, 41, 10):
                yy = yval(y)
                line(
                    x0,
                    yy,
                    x0 + width,
                    yy,
                    "#7F8F9D" if y == 0 else "#D6DFE4",
                    0.7 if y == 0 else 0.44,
                )
                if col == 0:
                    text(x0 - 4, yy + 2.6, str(y).replace("-", "−"), 7.8, anchor="end")
            line(x0, ytop, x0, ytop + height, "#738998")
            line(x0, ytop + height, x0 + width, ytop + height, "#738998")
            for x in [2.4, 2.1, 1.8, 1.5, 1.2, 1.0]:
                xx = xval(x)
                line(xx, ytop + height, xx, ytop + height + 2, "#738998")
                if row == 1:
                    text(xx, ytop + height + 10, f"{x:.1f}", 8.0)
            for s, color in colors.items():
                for coords in data[sol, species, s]:
                    pts = [(xval(r), yval(e)) for r, e in coords]
                    draw(pts, s, 1 if s == "c3" else 1.12)
                    x, y = pts[-1]
                    svg.append(
                        f'<circle cx="{x:.3f}" cy="{y:.3f}" r="1.25" fill="{color}"/>'
                    )
    text(256, 291, "C–H or N–H distance (Å)", 9.3)
    svg.append("</svg>")
    vector = ROOT / "figures/protonation.svg"
    vector.write_text("\n".join(svg))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--export",
        type=Path,
        help="Expand the 616 single-point input and geometry pairs into a new directory.",
    )
    args = parser.parse_args()
    if args.export:
        args.export.mkdir(parents=True, exist_ok=False)
    figure(curves(args.export))
