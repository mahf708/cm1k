#!/opt/cray/pe/python/3.11.7/bin/python3
"""Print name and checksum attribute of every variable, and of the header, in a cm1k restart file (CDF-5 header parse)."""
import struct,sys
f=open(sys.argv[1],"rb"); assert f.read(4)==b"CDF\x05"
I=lambda:struct.unpack(">q",f.read(8))[0]; T=lambda:struct.unpack(">i",f.read(4))[0]
def name():
    n=I(); s=f.read(n).decode(); f.read(-n%4); return s
SZ={1:1,2:1,3:2,4:4,5:4,6:8,7:1,8:2,9:4,10:8,11:8}
def atts():
    T(); r={}
    for _ in range(I()):
        k=name(); t=T(); n=I(); b=f.read(n*SZ[t]); f.read(-(n*SZ[t])%4); r[k]=b
    return r
I(); T()
for _ in range(I()): name(); I()
g=atts(); T()
for k in sorted(g):
    if "checksum" in k: print("global",k,g[k])
for _ in range(I()):
    n=name(); [I() for _ in range(I())]; a=atts(); T(); I(); I()
    print(n,a.get("checksum"))
