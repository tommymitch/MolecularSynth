"""Boils the HIV capsid (PDB entry 3J3Q, 1,356 proteins) down to one line per ring of five or six proteins: x y z proteins neighbours...
Usage: capsid_centres.py <3J3Q.cif.gz> <out.txt>   (needs numpy; get the file from https://files.rcsb.org/download/3J3Q.cif.gz)"""
import gzip, sys
import numpy as np
cols, chains = [], {}
with gzip.open(sys.argv[1], "rt") as f:
    for l in f:
        if l.startswith("_atom_site."): cols.append(l.split(".")[1].strip()); continue
        if not l.startswith("ATOM") or " CA " not in l: continue
        t = l.split(); at = lambda n: t[cols.index(n)]
        if at("label_atom_id") == "CA" and int(at("label_seq_id")) <= 145:  # the half that forms the rings
            chains.setdefault(at("auth_asym_id"), []).append([float(at("Cartn_" + c)) for c in "xyz"])
N = np.array([np.mean(c, 0) for c in chains.values()]); D = np.linalg.norm(N[:, None] - N[None], axis=2)
root = list(range(len(N)))
def find(i):
    while root[i] != i: i = root[i]
    return i
for i, j in zip(*np.where((D < 35) & (D > 0))): root[find(i)] = find(j)
rings = {}
for i in range(len(N)): rings.setdefault(find(i), []).append(i)
R = list(rings.values()); assert sorted({len(r) for r in R}) == [5, 6], {len(r) for r in R}
near = [[b for b in range(len(R)) if b != a and D[np.ix_(R[a], R[b])].min() < 90] for a in range(len(R))]
near = [sorted(v, key=lambda b: D[np.ix_(R[a], R[b])].min())[:len(R[a])] for a, v in enumerate(near)]
one = sum(a not in near[b] for a in range(len(R)) for b in near[a])
print(len(R), "rings,", sum(len(r) == 5 for r in R), "of five; links that are not mutual:", one, "; fewest and most neighbours", min(map(len, near)), max(map(len, near)))
open(sys.argv[2], "w").write("".join("%.1f %.1f %.1f %d %s\n" % (*N[r].mean(0), len(r), " ".join(map(str, near[a]))) for a, r in enumerate(R)))
