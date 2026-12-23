import numpy as np
from numba import njit
@njit(cache=True)
def ls(t,y,w,fr):
    P=np.empty(len(fr)); W=w.sum()
    for k in range(len(fr)):
        o=2*np.pi*fr[k]; C=S=CC=SS=CS=YC=YS=0.
        for i in range(len(t)):
            c,s=np.cos(o*t[i]),np.sin(o*t[i]); C+=w[i]*c; S+=w[i]*s; CC+=w[i]*c*c; SS+=w[i]*s*s; CS+=w[i]*c*s; YC+=w[i]*y[i]*c; YS+=w[i]*y[i]*s
        CC-=C*C/W; SS-=S*S/W; CS-=C*S/W; D=CC*SS-CS*CS; P[k]=(YC*YC*SS-2*YC*YS*CS+YS*YS*CC)/D
    return P
def clean(L):
    t,F,N,B,V=(L[k] for k in('t','F','N','B','V')); g=np.isfinite(F)&np.isfinite(N); y=F*10**(.4*(V-np.nanmedian(V))); m=np.nanmedian(y[g])
    sc=1.4826*np.nanmedian(abs(y[g]-m)); g&=(N<4*np.nanmedian(N[g]))&(abs(y-m)<6*sc); 
    t,y,N,B=t[g],y[g],N[g],B[g]
    if len(t)<150: return t[:0],y[:0],y[:0],np.nan
    o=np.argsort(t); t,y,N,B=t[o],y[o],N[o],B[o]
    # slow drift out (running median over half a day), noise by star brightness under the asteroid
    d=np.array([np.median(y[(t>u-.25)&(t<u+.25)]) for u in np.arange(t[0],t[-1]+.05,.05)]); y=y-np.interp(t,np.arange(t[0],t[-1]+.05,.05),d)
    q=np.argsort(np.argsort(B))*8//len(B); w=np.empty(len(y))
    for k in range(8): w[q==k]=1/(1.4826*np.median(abs(y[q==k])))**2
    k=abs(y)*np.sqrt(w)<4.5; return t[k],(y/m)[k],(w*m*m)[k],m
def scan(t,y,w,f0=2,f1=200,os=4):
    f1=min(f1,.5/np.median(np.diff(t))); y=y-(w*y).sum()/w.sum(); fr=np.arange(f0,f1,1/(t[-1]-t[0])/os); return fr,ls(t,y,w,fr)
