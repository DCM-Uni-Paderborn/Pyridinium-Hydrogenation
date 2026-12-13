"""Render the two panels for insertion in the supporting information."""

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from panels import angle, angles, keys, palette, span

dark = "#162a3d"
secondary = "#42586a"
rule = "#b4c3ce"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.labelcolor": dark,
        "axes.edgecolor": secondary,
        "axes.linewidth": 0.6,
        "text.color": dark,
        "xtick.color": secondary,
        "ytick.color": secondary,
        "pdf.fonttype": 42,
        "mathtext.default": "regular",
    }
)
fig = plt.figure(figsize=(8, 7.85), facecolor="white")


def text(x, y, s, fs=9, c=dark, **kw):
    fig.text(x, y, s, fontsize=fs, color=c, va="center", **kw)


for k, name in enumerate(keys):
    data = np.load(name + "-fine.npz")
    tag = ["a", "b"][k]
    title = ["Pyridinium ring", "Borohydride aryl group"][k]
    label = ["C–H···O", "O–H···F"][k]
    atom = ["H···O", "H···F"][k]
    center = 0.271 + 0.458 * k
    text(center - 0.219, 0.843, tag, 11.6, weight="bold")
    text(center, 0.843, title, 11, weight="bold", ha="center")
    text(
        center,
        0.806,
        f"{label}     {atom}  {data['distance']:.2f} Å     {angle(*angles[k]):.0f}°",
        9.6,
        secondary,
        ha="center",
    )
    mol = fig.add_axes([center - 0.217, 0.513, 0.434, 0.275])
    mol.imshow(plt.imread(name + ".png"))
    mol.axis("off")
    ax = fig.add_axes([center - 0.15, 0.294, 0.335, 0.19])
    s, x = data["rdg"], data["signed"]
    take = (s <= 1.5) & (x >= -0.04) & (x <= 0.04)
    ax.scatter(x[take], s[take], s=0.65, c="#1c5269", lw=0, alpha=0.34, rasterized=True)
    ax.axhline(float(data["level"]), color="#9f4827", ls=(0, (4, 2)), lw=0.83)
    ax.axvline(0, color=rule, ls=":", lw=0.69)
    ax.text(0.037, 0.45, "s = 0.40", fontsize=8.6, color="#9f4827", ha="right")
    ax.set_xlim(-0.04, 0.04)
    ax.set_ylim(0, 1.5)
    ax.set_xticks(
        np.arange(-0.04, 0.041, 0.02), ["−0.04", "−0.02", "0", "0.02", "0.04"]
    )
    ax.set_yticks([0, 0.5, 1, 1.5], ["0", "0.5", "1.0", "1.5"])
    ax.tick_params(labelsize=8.8, length=3, width=0.55)
    ax.spines["right"].set_visible(False)
    ax.spines["top"].set_visible(False)
    ax.set_ylabel("Reduced density gradient, $s$", fontsize=9.0, labelpad=4)
    ax.set_xlabel(r"sign($\lambda_2$)$\rho$  (a.u.)", fontsize=9, labelpad=3)
cax = fig.add_axes([0.395, 0.18, 0.436, 0.017])
cax.imshow(
    np.linspace(0, 1, 500)[None, :],
    aspect="auto",
    extent=[-span, span, 0, 1],
    cmap=palette,
)
cax.set_yticks([])
cax.set_xticks([-span, 0, span], ["−0.03", "0", "+0.03"])
cax.tick_params(length=2, labelsize=8.8, width=0.4, pad=2)
for spine in cax.spines.values():
    spine.set_visible(False)
text(
    0.362,
    0.187,
    r"Surface color   sign($\lambda_2$)$\rho$  (a.u.)",
    8.6,
    secondary,
    ha="right",
)

for extension in ("png", "pdf"):
    fig.savefig(
        "contacts-1b." + extension,
        dpi=500,
        bbox_inches=Bbox.from_extents(0.305, 1.135, 7.665, 6.795),
        facecolor="white",
        metadata={
            "Title": "Ethylene glycol contacts for 1b",
            "Author": "Thomas D. Kühne",
        },
    )
