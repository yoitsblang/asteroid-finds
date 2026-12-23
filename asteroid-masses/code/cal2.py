"""Grade of every telescope and year (and star catalogue label): years the stars lag, air term, constant, scatter of a night, and the part of the error that stays the same for one asteroid over a year (does not average out). Writes cal.pkl"""
from lag3 import *
S=load(); CAL={}; print('station cat year | nights | lag, air, const RA, Dec | night scatter RA, Dec | lasting error RA, Dec (mas)')
for st in sorted(S):
    if st=='X05': continue
    v0=S[st]; y0=2000+(v0[:,1]-2451545)/365.25
    for c in np.unique(v0[:,8]):
        for a in range(2016,2027):
            v=v0[(y0>=a)&(y0<a+1)&(v0[:,8]==c)]
            if len(v)<300: continue
            E,P,Z,ast,y=nightly(v,PMB,st); n=len(ast)
            if n<80: continue
            O=np.ones(n);N=np.zeros(n); W=[1/np.percentile(abs(e-np.median(e)),68) for e in E]; X=np.r_[np.c_[-P[0],Z[0],O,N]*W[0],np.c_[-P[1],Z[1],N,O]*W[1]]; Y=np.r_[E[0]*W[0],E[1]*W[1]]; pr=np.diag([1/20.,1/60.,1/300.,1/300.]); q=np.linalg.lstsq(np.r_[X,pr],np.r_[Y,np.zeros(4)],rcond=None)[0]; r=[E[0]+q[0]*P[0]-q[1]*Z[0]-q[2],E[1]+q[0]*P[1]-q[1]*Z[1]-q[3]]; out=[*q]; u,ix=np.unique(ast,return_inverse=True); k=np.bincount(ix)
            for e in r:
                h=np.percentile(abs(e),68); e=np.clip(e,-4*h,4*h); m=np.bincount(ix,e)/k; g=k>=3; d=e-m[ix]; w=g[ix]; si=np.sqrt((d[w]**2).sum()/max((k[g]-1).sum(),1)) if w.sum()>30 else h; t2=max(np.mean(m[g]**2-si**2/k[g]) if g.sum()>20 else (h/2)**2,4.); out+=[si,np.sqrt(t2)]
            CAL[(st,int(c),a)]=[out[0],out[1],out[2],out[3],out[4],out[6],out[5],out[7]]
            if a in(2020,2021,2025): print(st,int(c),a,'| %5d | %5.1f %+4.0f %+4.0f %+4.0f | %3.0f %3.0f | %3.0f %3.0f'%(n,*out[:4],out[4],out[6],out[5],out[7]))
pickle.dump(CAL,open('cal.pkl','wb')); print(len(CAL),'grades')
