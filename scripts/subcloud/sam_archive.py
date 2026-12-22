#!/usr/bin/env python3
"""The numbers of report 15 for the SAM fields of Koren et al. (2026): sam_archive.py <dir with Wcorrected.mat and LWPcorrected.mat>

Direction shares, autocorrelation widths, left-over drift, memory (displacement free, and through koren2026.one_window) and moments.
Rows of the arrays are taken as the wind direction. The files have no labels. The archive's first paper (2025,
doi 10.1038/s41612-025-00924-1) says 50 m, 1 minute and w averaged over the lowest 400 m: compare with the same mean of a model, not a slice.
"""
import sys, scipy.io
import numpy as np, koren2026 as K
from multiprocessing import Pool
n=512; dx=50.
def get(v): return scipy.io.loadmat(f'{sys.argv[1]}/{v}.mat')[v].astype(np.float32).transpose(2,0,1)
w,l=get('Wcorrected'),get('LWPcorrected')   # read before the workers fork, so they share it
def cross(p,lv):
    j=np.flatnonzero(p<lv)[0]; return (j-1+(p[j-1]-lv)/(p[j-1]-p[j]))*dx
def one(t):
    x=np.array(w[t]); F=np.abs(np.fft.fft2(K.anomaly(x)))**2; kk=np.fft.fftfreq(n); th=np.degrees(np.arctan2(abs(kk[:,None]),abs(kk[None,:])))
    sh=[F[(th>=a)&(th<b)].sum()/F.sum() for a,b in((0,30),(30,60),(60,90.1))]
    # second-moment orientation: angle-resolved
    ang=np.degrees(np.arctan2(kk[:,None],kk[None,:]))%180
    o=[F[(ang>=a)&(ang<a+30)].sum()/F.sum() for a in range(0,180,30)]
    c=K.xcorr(x,x)[n//2:,n//2:]; X=[cross(c[0],q) for q in(.5,.37,.2,.1)]; Y=[cross(c[:,0],q) for q in(.5,.37,.2,.1)]
    return t,np.round(sh,3),np.round(o,3),np.round(X),np.round(Y),(round(float(c[0,:40].min()),3),int(c[0,:40].argmin()*dx)),(round(float(c[:40,0].min()),3),int(c[:40,0].argmin()*dx))
def pair(t): 
    a,b=np.array(w[t]),np.array(w[t+1]); return K.peak(K.xcorr(a,b))
def lpair(t): return K.peak(K.xcorr(np.array(l[t]),np.array(l[t+1])))
def edge(t):  # seam test: difference across the periodic edge against interior
    x=np.array(w[t]); return [np.std(x[0]-x[-1])/np.std(np.diff(x,axis=0)),np.std(x[:,0]-x[:,-1])/np.std(np.diff(x,axis=1))]
def memory(a):
    t0,lag,s=a; x,y=[K.smooth(np.array(w[t]),s/dx) for t in(t0,t0+lag)]; return K.peak(K.xcorr(x,y))[2]
if __name__=='__main__':
    with Pool(4) as p:
        for s in (250.,500.):
            for g in (5,10,20,30,45,60,90,120): print('memory, free displacement, sigma',s,'lag',g,'min:',np.round(np.mean(p.map(memory,[(t,g,s) for t in (0,50,100,150)])),2))
        for r in p.map(one,(0,60,120,170,230,300,339)): print(*r)
        q=np.array(p.map(pair,range(339))); r=np.array(p.map(lpair,range(0,339,5)))
        print('pair corr min/mean',q[:,2].min(),q[:,2].mean(),'residual drift dy,dx mean m/step',(q[:,:2].mean(0)*dx),'cum',(np.cumsum(q[:,:2],0)*dx)[[50,100,200,338]].round())
        print('lwp pair corr',r[:,2].mean(),r[:,:2].mean(0)*dx); print('edge',p.map(edge,(0,170,339)))
    _,_,sp=K.spectrum(np.array(w[100:201:5]),dx); print(sp)
    for a in (0,120,239):
        r,_=K.one_window(np.arange(101)*60.,np.array(w[a:a+101]),np.array(l[a:a+101]),dx); print(a,{k:r[k] for k in ('w240','spectrum240','drift','memory240','memory240_smoothed','memory1200_smoothed')}); print({k:{q:round(v[q],3) for q in('peak','at_zero','shift_x_m','shift_y_m','noise','highest_far')} for k,v in r['coupling'].items()}); print(r['cells'])
