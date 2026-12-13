"""Reduced density gradients and analytical Hessians in local contact regions."""

import numpy as np
from density import build, pos
from pyscf.dft import numint
from pyscf.lib import param
from scipy.optimize import root
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from skimage.measure import marching_cubes

mol = build()
dm = np.load("c4-density.npz")["density"]
assert abs((dm * mol.intor("int1e_ovlp")).sum() - mol.nelectron) < 1.0e-6


def dot(x, y):
    return np.einsum("pi,pi->p", x, y)


def density_at(points):
    """Return rho, spatial gradient and Hessian in atomic units; input in Å."""
    ao = numint.eval_ao(mol, np.asarray(points) / param.BOHR, deriv=2)
    active = np.abs(ao).max(axis=(0, 1)) > 1.0e-13
    sub = dm[np.ix_(active, active)]
    vals = np.ascontiguousarray(ao[:, :, active])
    n = len(points)
    weighted = (vals[:4].reshape(4 * n, -1) @ sub).reshape(4, n, -1)
    rho = dot(vals[0], weighted[0])
    grad = 2 * np.stack([dot(vals[k], weighted[0]) for k in range(1, 4)], axis=1)
    hess = np.empty((n, 3, 3))
    for k, (i, j) in enumerate([(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]):
        hess[:, i, j] = hess[:, j, i] = 2 * (
            dot(vals[k + 4], weighted[0]) + dot(vals[i + 1], weighted[j + 1])
        )
    return rho, grad, hess


def reduced(points):
    vals = []
    for start in range(0, len(points), 1536):
        rho, grad, hess = density_at(points[start : start + 1536])
        assert np.all(rho > 0)
        rdg = np.linalg.norm(grad, axis=1) / (
            2 * (3 * np.pi**2) ** (1 / 3) * rho ** (4 / 3)
        )
        signed = rho * np.sign(np.linalg.eigvalsh(hess)[:, 1])
        vals.append(np.column_stack([rdg, signed]))
    return np.vstack(vals).T


def surface(label, i, j):
    center = (pos[i] + pos[j]) / 2
    distance = np.linalg.norm(pos[j] - pos[i])

    def fun(r):
        _, grad, hess = density_at(r[None, :])
        return grad[0], hess[0] / param.BOHR

    sol = root(fun, center, jac=True)
    rho, grad, hess = density_at(sol.x[None, :])
    eig = np.linalg.eigvalsh(hess)[0]
    print(
        "Stationary point",
        label,
        sol.success,
        sol.x,
        "rho",
        rho,
        "grad",
        grad,
        "principal curvatures",
        eig,
        flush=True,
    )
    assert sol.success and np.linalg.norm(grad) < 1e-7 and eig[1] < 0 < eig[2]
    assert np.linalg.norm(sol.x - center) < 0.55
    # Finite differences of all three gradient components check the Hessian.
    eps = 1e-4
    _, gtest, _ = density_at(sol.x + np.vstack([np.eye(3), -np.eye(3)]) * eps)
    assert np.allclose(
        (gtest[:3] - gtest[3:]) * param.BOHR / (2 * eps), hess[0], atol=1.0e-7
    )
    size = 34
    step = 0.025
    shape = (2 * size + 1,) * 3
    grid = np.moveaxis(np.indices(shape), 0, -1).reshape(-1, 3)
    rel = (grid - size) * step
    use = np.linalg.norm(rel, axis=1) <= 0.835
    pts = sol.x + rel[use]
    rdg, signed = reduced(pts)
    field = np.full(len(rel), 10.0)
    field[use] = rdg
    level = 0.40
    v, f, _, _ = marching_cubes(field.reshape(shape), level=level, spacing=(step,) * 3)
    v += sol.x - size * step
    adj = coo_matrix(
        (np.ones(f.size), (f.ravel(), np.roll(f, 1, axis=1).ravel())),
        shape=(len(v), len(v)),
    )
    _, lab = connected_components(adj, directed=False)
    keep = lab == lab[np.argmin(np.linalg.norm(v - sol.x, axis=1))]
    old = np.flatnonzero(keep)
    faces = np.searchsorted(old, f[keep[f].all(axis=1)])
    verts = v[keep]
    svert, sigvert = reduced(verts)
    print(
        label,
        "grid points",
        len(pts),
        "mesh",
        len(verts),
        "max extent",
        np.max(np.linalg.norm(verts - sol.x, axis=1)),
        "signed density",
        np.percentile(sigvert, [0, 50, 100]),
        "RDG",
        np.percentile(svert, [0, 50, 100]),
        flush=True,
    )
    assert np.max(np.linalg.norm(verts - sol.x, axis=1)) < 0.81
    assert np.max(np.abs(svert - level)) < 0.035
    assert np.all(
        np.unique(
            np.sort(
                np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]]),
                axis=1,
            ),
            axis=0,
            return_counts=True,
        )[1]
        == 2
    )
    zone = np.linalg.norm(pts - sol.x, axis=1) <= 0.80
    np.savez_compressed(
        label + "-fine.npz",
        verts=verts,
        faces=faces,
        colors=sigvert,
        rdg=rdg[zone],
        signed=signed[zone],
        level=level,
        critical=sol.x,
        rho=rho[0],
        eigenvalues=eig,
        distance=distance,
    )


for label, i, j in [("CH-O", 19, 63), ("OH-F", 79, 42)]:
    surface(label, i, j)
