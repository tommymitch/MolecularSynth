"""Precomputes the vibration modes of each molecule. Usage: make_molecules.py <pdb folder> <output folder>
Atoms are reordered along the slowest vibration, so position 0..1 runs from one end of the molecule to the other."""
import numpy as np, os, sys
from scipy.sparse.csgraph import connected_components
D, OUT = sys.argv[1] + "/", sys.argv[2] + "/"

ELEMENTS = ["C", "H", "N", "O", "S", "P"]
MASS = dict(C=12.011, H=1.008, N=14.007, O=15.999, S=32.06, P=30.974)
# Bond stretching strengths, kcal/mol/A^2, from the AMBER ff99SB force field.
AROMATIC, SINGLE = 469, 310
HBOND = 10  # hydrogen bonds: a rough estimate, about 1/30 to 1/50 of an ordinary bond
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

def diamond():
    """A block of diamond, 3 x 3 x 3 unit cells, without the loose atoms on its surface."""
    cells = np.stack(np.meshgrid(*[range(3)] * 3, indexing="ij"), -1).reshape(-1, 3) * 4
    X = (cells[:, None, None] + np.array([[0, 0, 0], [0, 2, 2], [2, 0, 2], [2, 2, 0]])[:, None] + np.array([[0], [1]])).reshape(-1, 3).astype(float)
    K = (abs(((X[:, None] - X[None]) ** 2).sum(-1) - 3) < .1) * float(SINGLE)
    k = (K > 0).sum(1) > 1; return K[np.ix_(k, k)], X[k], ["C"] * k.sum()
def dendrimer(generations=3):
    """Poly(propylene imine): every nitrogen branches into two three-carbon arms. Positions are only a tidy layout."""
    el, E = [], []
    def add(e, parent=None):
        el.append(e)
        if parent is not None: E.append((len(el) - 1, parent))
        return len(el) - 1
    core = [add("C")]
    for _ in range(3): core.append(add("C", core[-1]))
    tips = [add("N", core[0]), add("N", core[-1])]
    for _ in range(generations):
        new = []
        for t in tips:
            for _ in range(2):
                a = t
                for _ in range(3): a = add("C", a)
                new.append(add("N", a))
        tips = new
    n = len(el); K = np.zeros((n, n))
    for a, b in E: K[a, b] = K[b, a] = strength(el[a], el[b], SINGLE)
    X = np.random.default_rng(4).normal(size=(n, 3)) * 5; a, b = np.array(E).T   # spring layout: bonds pull, atoms repel
    for step in range(3000):
        d = X[:, None] - X[None]; r2 = (d ** 2).sum(-1) + .1; F = (d * (6 / r2 ** 1.5)[..., None]).sum(1)
        v = X[a] - X[b]; L = np.linalg.norm(v, axis=1, keepdims=True); f = -4 * (L - 1) * v / L
        np.add.at(F, a, f); np.add.at(F, b, -f); X += np.clip(.05 * F, -.3, .3)
    return K, X, el
def dna():
    """1BNA: the classic 12-pair double helix, every atom except hydrogen. Bonds come from the distances between atoms."""
    L = [l for l in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "pdb", "1bna.pdb")) if l[:4] == "ATOM" and l[16] in " A"]
    X = np.array([[float(l[p:p+8]) for p in (30, 38, 46)] for l in L]); el = [l[76:78].strip() for l in L]
    at = {(l[21], int(l[22:26]), l[12:16].strip()): i for i, l in enumerate(L)}; base = {(l[21], int(l[22:26])): l[17:20].strip()[-1] for l in L}
    n = len(L); K = np.zeros((n, n)); d = np.linalg.norm(X[:, None] - X[None], axis=2)
    for i in range(n):
        for j in range(i):
            pair = "".join(sorted(el[i] + el[j]))
            if d[i, j] < (1.95 if "P" in pair else 1.7):  # shorter bonds are double or aromatic, so stronger
                K[i, j] = K[j, i] = {"CC": 310 if d[i, j] > 1.46 else 469, "CN": 337 if d[i, j] > 1.43 else 450, "CO": 320 if d[i, j] > 1.3 else 570, "OP": 230 if d[i, j] > 1.54 else 525}[pair]
    for (chain_, r), b in base.items():
        for p, q in {"G": [("O6", "N4"), ("N1", "N3"), ("N2", "O2")], "A": [("N6", "O4"), ("N1", "N3")]}.get(b, []):
            i, j = at[chain_, r, p], at["B" if chain_ == "A" else "A", 25 - r, q]; K[i, j] = K[j, i] = HBOND
    return K, X, el

def modes(K, mass):
    """Vibrations of K u = w^2 M u, with u scaled so that sum(mass * u^2) = 1."""
    s = 1 / np.sqrt(mass); lam, U = np.linalg.eigh((np.diag(K.sum(1)) - K) * np.outer(s, s)); return lam, U * s[:, None]

for name, (K, X, el) in dict(graphene=from_pdb("graphene_with_bonds"), buckyball=from_pdb("buckyball"), nanotube=from_pdb("nanotube"),
                             helicene=from_pdb("helicene"), chain=chain(60), lysozyme=lysozyme(),
                             dendrimer=dendrimer(), diamond=diamond(), dna=dna()).items():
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
