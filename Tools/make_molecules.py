"""Precomputes the vibration modes of each molecule. Usage: make_molecules.py <pdb folder> <output folder>
Atoms are reordered along the slowest vibration, so position 0..1 runs from one end of the molecule to the other."""
import numpy as np, sys
from scipy.sparse.csgraph import connected_components
D, OUT = sys.argv[1] + "/", sys.argv[2] + "/"

ELEMENTS = ["C", "H", "N", "O", "S", "P"]
MASS = dict(C=12.011, H=1.008, N=14.007, O=15.999, S=32.06, P=30.974)
# Bond stretching strengths, kcal/mol/A^2, from the AMBER ff99SB force field.
AROMATIC, SINGLE = 469, 310
STRENGTH = {"CH": 367, "CN": 337, "CS": 227, "SS": 166}

def face(X):
    """Turns the molecule so its widest side faces the viewer. Never mirrors it: helicene and proteins are handed."""
    X = X - X.mean(0); R = np.linalg.svd(X, full_matrices=False)[2]
    if np.linalg.det(R) < 0: R[2] *= -1
    X = X @ R.T; return X * [1, -1, 1]  # the screen's y points down and z towards the viewer, so this displays unmirrored
def strength(a, b, carbon): return carbon if a == b == "C" else STRENGTH["".join(sorted(a + b))]
# Each molecule is (bond strengths as a matrix, positions, elements)
def from_pdb(name):  # these are all aromatic carbon
    pos, el, E = [], [], []
    for l in open(D + name + ".pdb"):
        if l[:6] in ("ATOM  ", "HETATM"): pos.append([float(l[p:p+8]) for p in (30, 38, 46)]); el.append(l[76:78].strip())
        if l.startswith("CONECT"): E.append([int(x) - 1 for x in l.split()[1:]])
    K = np.zeros((len(pos),) * 2)
    for t in E:
        for j in t[1:]: K[t[0], j] = K[j, t[0]] = strength(el[t[0]], el[j], AROMATIC)
    return K, np.array(pos), el
def chain(n):
    i = np.arange(n); K = np.zeros((n, n)); K[i[1:], i[:-1]] = K[i[:-1], i[1:]] = SINGLE
    return K, np.c_[i, .9 * (i % 2), 0 * i].astype(float), ["C"] * n
def lysozyme():
    """1GWD: the N-CA-C backbone, plus its sulphur bridges (CA-CB-SG-SG-CB-CA)."""
    idx, xyz, el, bonds, serial, prev = {}, [], [], [], {}, None
    L = open(D + "1gwd.pdb").readlines()
    for l in L:
        if l[:4] != "ATOM" or l[16] not in " A": continue
        r, a = (l[21], l[22:27]), l[12:16].strip(); side = l[17:20] == "CYS" and a in ("CB", "SG")
        if (a in ("N", "CA", "C") or side) and (r, a) not in idx:
            i = idx[r, a] = len(idx); xyz.append([float(l[p:p+8]) for p in (30, 38, 46)]); el.append(a[0]); serial[int(l[6:11])] = i
            if a == "N" and prev is not None: bonds.append((prev, i, 490))
            if a == "CA": bonds.append((idx[r, "N"], i, 337))
            if a == "C": bonds.append((idx[r, "CA"], i, 317)); prev = i
            if a == "CB": bonds.append((idx[r, "CA"], i, SINGLE))
            if a == "SG": bonds.append((idx[r, "CB"], i, 227))
    for l in L:
        if l.startswith("CONECT"):
            t = [int(l[p:p+5]) for p in range(6, 31, 5) if l[p:p+5].strip()]
            bonds += [(serial[t[0]], serial[b], 166) for b in t[1:] if t[0] in serial and b in serial and el[serial[t[0]]] == el[serial[b]] == "S"]
    K = np.zeros((len(idx),) * 2)
    for a, b, k in bonds: K[a, b] = K[b, a] = k
    return K, np.array(xyz), el

def modes(K, mass):
    """Vibrations of K u = w^2 M u, with u scaled so that sum(mass * u^2) = 1."""
    s = 1 / np.sqrt(mass); lam, U = np.linalg.eigh((np.diag(K.sum(1)) - K) * np.outer(s, s)); return lam, U * s[:, None]

for name, (K, X, el) in dict(graphene=from_pdb("graphene_with_bonds"), buckyball=from_pdb("buckyball"), nanotube=from_pdb("nanotube"),
                             helicene=from_pdb("helicene"), chain=chain(60), lysozyme=lysozyme()).items():
    _, lab = connected_components(K); k = np.flatnonzero(lab == np.bincount(lab).argmax()); K, X, el = K[np.ix_(k, k)], X[k], np.array(el)[k]
    N = len(K); mass = np.array([MASS[e] for e in el]) / MASS["C"]; K = K / K.max()
    o = np.argsort(modes(K, mass)[1][:, 1], kind="stable"); K, X, el, mass = K[np.ix_(o, o)], X[o], el[o], mass[o]
    xyz = face(X); xyz = xyz / abs(xyz).max(); src, dst = np.nonzero(K); report = []
    with open(OUT + name + ".mol", "wb") as f:
        np.array([N, len(src)], "<i4").tofile(f)
        for a in (src, dst, [ELEMENTS.index(e) for e in el]): np.asarray(a).astype("<i4").tofile(f)
        xyz.astype("<f4").tofile(f)
        for M, G in ((np.ones(N), (K > 0) * 1.0), (mass, K)):  # first shape only, then real atoms
            lam, V = modes(G, M); assert lam[1] > 1e-9
            for a in (M, G[src, dst], lam[1:], V[:, 1:]): np.ascontiguousarray(a).astype("<f4").tofile(f)
            report.append(str(np.round(np.sqrt(lam[1:7] / lam[1]), 2)))
    print(f"{name:10s} atoms={N:4d} bonds={len(src)//2:4d} shape only {report[0]}  real atoms {report[1]}")
