"""Precomputes the vibration modes of each molecule. Usage: make_molecules.py <pdb folder> <output folder>
Atoms are reordered along the slowest vibration, so position 0..1 runs from one end of the molecule to the other."""
import numpy as np, sys
from scipy.sparse.csgraph import connected_components
D, OUT = sys.argv[1] + "/", sys.argv[2] + "/"

def face(X):
    """Turns the molecule so its widest side faces the viewer. Never mirrors it: helicene and proteins are handed."""
    X = X - X.mean(0); R = np.linalg.svd(X, full_matrices=False)[2]
    if np.linalg.det(R) < 0: R[2] *= -1
    X = X @ R.T; return X * [1, -1, 1]  # the screen's y points down and z towards the viewer, so this displays unmirrored
def from_pdb(name):
    pos, E = {}, []
    for l in open(D + name + ".pdb"):
        if l[:6] in ("ATOM  ", "HETATM"): pos[len(pos)] = [float(l[p:p+8]) for p in (30, 38, 46)]
        if l.startswith("CONECT"): E.append([int(x) - 1 for x in l.split()[1:]])
    N = len(pos); A = np.zeros((N, N))
    for t in E:
        for j in t[1:]: A[t[0], j] = A[j, t[0]] = 1
    return A, np.array([pos[i] for i in range(N)])
def path(n):
    A = np.zeros((n, n)); i = np.arange(n - 1); A[i, i+1] = A[i+1, i] = 1; return A
def chain(n):
    i = np.arange(n); return path(n), np.c_[i, .9 * (i % 2), 0 * i].astype(float)
def lysozyme():
    L = open(D + "1gwd.pdb").readlines(); idx, xyz, sg = {}, [], {}
    for l in L:
        if l[:4] != "ATOM" or l[16] not in " A": continue
        r, a = (l[21], l[22:27]), l[12:16].strip()
        if a in ("N", "CA", "C") and (r, a) not in idx:
            idx[r, a] = len(idx); xyz.append([float(l[p:p+8]) for p in (30, 38, 46)])
        if l[17:20] == "CYS" and a == "SG": sg[int(l[6:11])] = r
    A = path(len(idx))
    for l in L:
        if l.startswith("CONECT"):
            t = [int(l[p:p+5]) for p in range(6, 31, 5) if l[p:p+5].strip()]
            for b in t[1:]:
                if t[0] in sg and b in sg:
                    i, j = idx[sg[t[0]], "CA"], idx[sg[b], "CA"]; A[i, j] = A[j, i] = 1
    return A, np.array(xyz)

for name, (A, X) in dict(graphene=from_pdb("graphene_with_bonds"), buckyball=from_pdb("buckyball"), nanotube=from_pdb("nanotube"),
                         helicene=from_pdb("helicene"), chain=chain(60), lysozyme=lysozyme()).items():
    _, lab = connected_components(A); k = np.flatnonzero(lab == np.bincount(lab).argmax()); A, X = A[np.ix_(k, k)], X[k]
    v = np.linalg.eigh(np.diag(A.sum(1)) - A)[1][:, 1]; o = np.argsort(v, kind="stable"); A, X = A[np.ix_(o, o)], X[o]
    N, deg = len(A), A.sum(1)
    lam, V = np.linalg.eigh(np.diag(deg) - A)
    nu, W = np.linalg.eigh(A / np.sqrt(np.outer(deg, deg))); nu, W = nu[::-1], W[:, ::-1]
    xyz = face(X); xyz = xyz / abs(xyz).max()
    src, dst = np.nonzero(A)
    with open(OUT + name + ".mol", "wb") as f:
        np.array([N, len(src)], "<i4").tofile(f)
        for a in (src, dst): a.astype("<i4").tofile(f)
        for a in (xyz, lam[1:], V[:, 1:], np.arccos(np.clip(nu[1:], -1, 1)), W[:, 1:]): np.ascontiguousarray(a).astype("<f4").tofile(f)
    print(f"{name:10s} atoms={N:4d} bonds={len(src)//2:4d} mode ratios {np.round(np.sqrt(lam[1:6]/lam[1]),2)} top {np.sqrt(lam[-1]/lam[1]):.0f}x waveguide angle {np.arccos(nu[1]):.4f}")
