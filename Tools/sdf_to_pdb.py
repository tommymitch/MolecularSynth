"""Turns a PubChem 3D SDF file into a PDB file. Usage: sdf_to_pdb.py <in.sdf> <out.pdb> <name> <expected formula, e.g. C17H20N4S> [source]"""
import collections, re, sys
L = open(sys.argv[1]).read().split("\n"); n, b = int(L[3][:3]), int(L[3][3:6])
A = [(float(l[:10]), float(l[10:20]), float(l[20:30]), l[31:34].strip().upper()) for l in L[4:4 + n]]
have = collections.Counter(a[3] for a in A); want = {e.upper(): int(k or 1) for e, k in re.findall(r"([A-Z][a-z]?)(\d*)", sys.argv[4])}
assert have == want, (have, want)
near = collections.defaultdict(list)
for l in L[4 + n:4 + n + b]: i, j = int(l[:3]), int(l[3:6]); near[i].append(j); near[j].append(i)
o = [f"HEADER    {sys.argv[3].upper()}, 3D STRUCTURE FROM {sys.argv[5] if len(sys.argv) > 5 else 'PUBCHEM CID ' + L[0].strip()}"]
for i, (x, y, z, e) in enumerate(A, 1): o.append(f"HETATM{i:5d} {(e + str(i) if len(e + str(i)) > 3 else " " + e + str(i)):<4s} MOL A   1    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {e:>2s}")
for i in sorted(near): o.append(f"CONECT{i:5d}" + "".join(f"{j:5d}" for j in sorted(near[i])))
open(sys.argv[2], "w").write("\n".join(o + ["END", ""])); print(sys.argv[3], dict(have), "rings", b - n + 1)
