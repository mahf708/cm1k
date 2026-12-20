"""cmpnc.py A B: compare every variable of netCDF files (or the cm1out*/cm1rst* files of two directories) bit for bit; also lists differing attributes. Exit status 1 if anything but attributes differs"""
import sys,os,glob,numpy as np,netCDF4 as n
def cmp(a,b):
    A,B=n.Dataset(a),n.Dataset(b)
    for D in(A,B): D.set_auto_mask(False)
    va,vb=set(A.variables),set(B.variables); bad=[]
    for v in sorted(va&vb):
        x,y=A[v][...],B[v][...]
        if x.shape!=y.shape: bad.append((v,x.shape,y.shape)); continue
        if x.tobytes()!=y.tobytes(): bad.append((v,int((x!=y).sum()),x.size,float(np.nanmax(np.abs(x.astype('f8')-y.astype('f8'))))))
    at=[k for k in A.ncattrs() if k not in B.ncattrs() or np.any(A.getncattr(k)!=B.getncattr(k))]
    print(os.path.basename(a),len(va&vb),'variables,',len(bad),'differ; only in one:',sorted(va^vb),'attributes:',at,bad[:6]); return len(bad)+len(va^vb)
a,b=sys.argv[1:3]; t=0
if os.path.isdir(a):
    fa={os.path.basename(f) for f in glob.glob(a+'/cm1out*.nc')+glob.glob(a+'/cm1rst*.nc')}; fb={os.path.basename(f) for f in glob.glob(b+'/cm1out*.nc')+glob.glob(b+'/cm1rst*.nc')}
    print('files only in one:',sorted(fa^fb))
    for f in sorted(fa&fb): t+=cmp(a+'/'+f,b+'/'+f)
    t+=len(fa^fb)
else: t=cmp(a,b)
print('IDENTICAL' if t==0 else f'{t} DIFFERENCES'); sys.exit(t!=0)
