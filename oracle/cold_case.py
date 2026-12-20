# cold_case.py <case dir> <step> <out dir>: copy the .s3 stage with a colder theta and added ice, so that calcnm meets all phases
import sys,os,shutil,numpy as np
c,st,o=sys.argv[1],int(sys.argv[2]),sys.argv[3]
D=f"step_{st:06d}"; os.makedirs(o+"/dump",exist_ok=True); shutil.copy(c+"/namelist.input",o)
for d in ("step_000000",D): shutil.copytree(f"{c}/dump/{d}",f"{o}/dump/{d}",dirs_exist_ok=True)
shutil.copytree(f"{c}/dump/{D}.s3",f"{o}/dump/{D}.s3",dirs_exist_ok=True)
d=f"{o}/dump/{D}.s3"
ix={l.split()[0]:l.split() for l in open(d+"/index.txt") if not l.startswith('#')}
def rd(n):
    t=ix[n]; b=list(map(int,t[3:])); return np.fromfile(f"{d}/{n}.bin",f"<f{t[1]}").reshape([b[i+1]-b[i]+1 for i in range(0,len(b),2)],order='F')
def wr(n,a): a.ravel(order='F').tofile(f"{d}/{n}.bin")
th=rd("th3d"); nk=th.shape[2]; k=np.arange(nk)
th-= (90*k/(nk-1)).astype(th.dtype); wr("th3d",th)      # 299 K at the surface, below 233 K at the top
rng=np.random.default_rng(1); n=th.shape
pat=np.zeros(n); pat[3:-3,3:-3,:]=rng.random((n[0]-6,n[1]-6,n[2]))
pat[:3]=pat[-6:-3]; pat[-3:]=pat[3:6]; pat[:,:3]=pat[:,-6:-3]; pat[:,-3:]=pat[:,3:6]
for q,m in (("q3d_qi",2e-4),("q3d_qs",1e-4),("q3d_qg",5e-5)):
    a=(m*np.where(pat>0.5,pat,0)).astype(th.dtype); wr(q,a)
qv=rd("q3d_qv"); wr("q3d_qv",(qv*np.where(pat>0.2,0.15,0.005)).astype(qv.dtype))
