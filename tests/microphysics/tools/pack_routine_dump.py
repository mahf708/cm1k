"""Packs the arrays of a Morrison dump that the tests read into one file per directory.

pack_routine_dump.py <step dir> <out dir>    reads <step dir>/{in,out}, writes <out dir>/{in,out}/{index.txt,scalars.txt,data.bin}"""
import os, sys

STATE = "t3d qv qc qr qi qs qg nni ns nr ng rainnc prate".split()
KEEP = {"in": STATE + "p rho ddz".split(), "out": STATE + "vtc vtr vti vts vtg effc effi effs effr effg effis".split()}
for d, names in KEEP.items():
    src, dst = f"{sys.argv[1]}/{d}", f"{sys.argv[2]}/{d}"
    os.makedirs(dst, exist_ok=True)
    with open(f"{dst}/index.txt", "w") as ix, open(f"{dst}/data.bin", "wb") as data:
        for l in open(f"{src}/index.txt"):
            if l[0] == "#" or l.split()[0] in names: ix.write(" ".join(l.split()) + "\n")
            if l[0] != "#" and l.split()[0] in names: data.write(open(f"{src}/{l.split()[0]}.bin", "rb").read())
    s = f"{src}/scalars.txt"
    with open(f"{dst}/scalars.txt", "w") as f: f.write(open(s).read() if os.path.exists(s) else "")
