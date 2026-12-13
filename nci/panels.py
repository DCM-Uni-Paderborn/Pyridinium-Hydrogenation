"""Plot local contact regions of the fixed DFT cluster, without changing its geometry."""

import numpy as np
from matplotlib.colors import LinearSegmentedColormap

cluster = np.load("c4-density.npz")
pos = cluster["atoms"]
elements = cluster["labels"]
palette = LinearSegmentedColormap.from_list(
    "nci", ["#2b43b9", "#00a5df", "#46c36e", "#f8cf43", "#ce3729"]
)
span = 0.03
keys = ["CH-O", "OH-F"]
selection = [
    [0, 1, 2, 3, 4, 5, 6, 7, 16, 17, 18, 19, 20, 21, *range(60, 70)],
    [*range(35, 43), 54, 55, 56, *range(70, 80)],
]
contacts = [(19, 63), (42, 79)]
angles = [(4, 19, 63), (73, 79, 42)]


def unit(v):
    return v / np.linalg.norm(v)


def angle(a, b, c):
    return np.degrees(np.arccos(unit(pos[a] - pos[b]) @ unit(pos[c] - pos[b])))


def view(k):
    ids = selection[k]
    i, j = contacts[k]
    e = unit(pos[j] - pos[i])
    ring = pos[ids[:6]]
    _, _, vt = np.linalg.svd(ring - ring.mean(axis=0))
    n = vt[-1]
    across = unit(np.cross(n, e))
    other = np.cross(e, across)
    tri = np.triu_indices(len(ids), 1)

    def score(theta, phi):
        y = np.cos(theta) * across + np.sin(theta) * other
        z0 = np.cross(e, y)
        x = e * np.cos(phi) + z0 * np.sin(phi)
        z = np.cross(x, y)
        d = pos[ids] @ np.array([x, y]).T
        r = np.linalg.norm(d[:, None] - d[None, :], axis=2)[tri]
        sep = np.minimum(r - 0.73, 0)
        gap = np.linalg.norm(
            d - (pos[[i, j]].mean(axis=0) @ np.array([x, y]).T), axis=1
        ).min()
        value = 2.4 * abs(z @ n) - np.sum(sep**2) * 8 + min(gap, 0.87) * 3
        return value, x, y, z

    _, x, y, z = max(
        (
            score(t, np.radians(a))
            for t in np.arange(0, 2 * np.pi, np.pi / 180)
            for a in [29, 33, 37]
        ),
        key=lambda tup: tup[0],
    )
    if (pos[ids[0]] - pos[i]) @ y > 0:
        y = -y
        z = -z
    transform = np.column_stack([x, y, z])
    q = pos @ transform
    ctr = (q[ids].max(axis=0) + q[ids].min(axis=0)) / 2
    return transform, ctr


def render(k):
    import pyvista as pv

    ids = selection[k]
    i, j = contacts[k]
    contact = np.load(keys[k] + "-fine.npz")
    rot, ctr = view(k)
    q = pos @ rot - ctr
    v = contact["verts"] @ rot - ctr
    r = {"C": 0.25, "H": 0.173, "F": 0.248, "O": 0.254, "N": 0.251}
    color = {
        "C": "#4a5562",
        "H": "#e6e9ed",
        "F": "#82d395",
        "O": "#df3a3b",
        "N": "#3257c6",
    }
    width = 1660
    height = 1030
    plot = pv.Plotter(off_screen=True, window_size=(width, height))
    plot.set_background("white")
    plot.enable_parallel_projection()

    def tube(start, end, c, radius=0.076):
        plot.add_mesh(
            pv.Line(start, end).tube(radius=radius, n_sides=36),
            color=c,
            ambient=0.25,
            diffuse=0.71,
            specular=0.17,
            specular_power=32,
            smooth_shading=True,
        )

    for it, a in enumerate(ids):
        el = elements[a]
        plot.add_mesh(
            pv.Sphere(
                radius=r[el], center=q[a], theta_resolution=56, phi_resolution=54
            ),
            color=color[el],
            ambient=0.23,
            diffuse=0.74,
            specular=0.25,
            specular_power=25,
            smooth_shading=True,
        )
        for b in ids[:it]:
            dist = np.linalg.norm(q[b] - q[a])
            if dist > (1.24 if "H" in [el, elements[b]] else 1.65):
                continue
            mid = (q[a] + q[b]) / 2
            tube(q[a], mid, color[el])
            tube(q[b], mid, color[elements[b]])
    for t in np.arange(0.16, 0.88, 0.097):
        tube(
            q[i] + t * (q[j] - q[i]),
            q[i] + (t + 0.042) * (q[j] - q[i]),
            "#707988",
            0.016,
        )
    f = contact["faces"]
    mesh = pv.PolyData(v, np.column_stack([np.full(len(f), 3), f]).ravel())
    mesh = mesh.compute_normals(
        auto_orient_normals=True, consistent_normals=True, split_vertices=False
    )
    mesh["rgb"] = (palette(0.5 + contact["colors"] / (2 * span))[:, :3] * 255).astype(
        np.uint8
    )
    plot.add_mesh(
        mesh,
        scalars="rgb",
        rgb=True,
        smooth_shading=True,
        ambient=0.56,
        diffuse=0.46,
        specular=0.14,
        specular_power=22,
        show_scalar_bar=False,
    )
    plot.camera_position = [(0, 0, 24), (0, 0, 0), (0, 1, 0)]
    plot.camera.parallel_scale = max(
        (abs(q[ids, 0]).max() + 0.41) * height / width, abs(q[ids, 1]).max() + 0.38
    )
    plot.screenshot(keys[k] + ".png")
    plot.close()
    print(
        keys[k],
        "angle",
        angle(*angles[k]),
        "s",
        contact["level"],
        "s < 1.5 signed density percentiles",
        np.percentile(
            contact["signed"][contact["rdg"] < 1.5], [0, 0.1, 1, 50, 99, 99.9, 100]
        ),
    )


if __name__ == "__main__":
    for panel in range(2):
        render(panel)
