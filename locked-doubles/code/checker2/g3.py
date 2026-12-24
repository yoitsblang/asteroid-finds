"""Goffin: own cleaning, folds, two-dip fits"""
import sys; sys.path.insert(0,'F:/Lopside/referee2'); import numpy as np,pickle; from scipy.optimize import least_squares
P0=29.087; WW={'46_2':[(-444.45,-435.45),(-431.25,-425.3)],'46_3':[(-422.68,-421.55)],'45_3':[(-472.3,-469.7)],'32_4':[(-825.75,-825.12),(-824.85,-819.98),(-819.78,-815.45)]}
def raw(tags,ap=2,sub=1):
    """per frame points, reduced mag offsets removed; returns t, flux relative (reduced to unit distance), err, piece id"""
    out=[]; pid=0
    for tg in tags:
        o=pickle.load(open(f'F:/Lopside/referee2/lc_1722_{tg}.pkl','rb')); F=o['A'][:,ap]; T=o['t']-2460000; sk=o['SK'][:,1]
        for a,b in WW[tg]:
            k=np.isfinite(F)&(T>a)&(T<b)&(sk<3*np.nanmedian(sk)); f=F[k]*10**(.4*o['red'][k]); f=f/np.median(f); d=np.nanmedian(abs(np.diff(F[k])))/.6745/2**.5/np.median(F[k]); out.append(np.column_stack([T[k],f,np.full(k.sum(),d),np.full(k.sum(),pid)])); pid+=1
    return np.vstack(out)
def lin(D,P,nh,deg,extra=None):
    T,f,e,g=D.T; ph=2*np.pi*T*24/P; C=[]
    for u in np.unique(g):
        k=g==u; x=np.where(k,(T-T[k].mean())/max(np.ptp(T[k]),.1)*2,0); C+=[np.where(k,x**i,0) for i in range(deg+1)]
    H=[fn(j*ph) for j in range(1,nh+1) for fn in(np.cos,np.sin)]; return np.column_stack(C),np.column_stack(H)
def clean(D,P=P0,nh=14,deg=2,clip=4,it=15):
    """log flux = poly(t) per piece + Fourier; returns flat flux, kept mask"""
    T,f,e,g=D.T; ok=f>.05; y=np.log(np.clip(f,.05,None)); C,H=lin(D,P,nh,deg); A=np.hstack([C,H]); w=f.clip(.1)/e; k=ok.copy()
    for _ in range(it):
        c=np.linalg.lstsq(A[k]*w[k,None],y[k]*w[k],rcond=None)[0]; r=(y-A@c)*w; s=1.4826*np.median(abs(r[k])); k=ok&(abs(r)<clip*s)
    return f/np.exp(C@c[:C.shape[1]]),k,s
def med(p,f,nb,lo=0,hi=1):
    b=((p-lo)/(hi-lo)*nb).astype(int); o=[]
    for i in range(nb):
        q=f[(b==i)&(p>=lo)&(p<hi)]
        if len(q)>4: o.append((lo+(i+.5)*(hi-lo)/nb,np.median(q),1.4826*np.median(abs(q-np.median(q)))/len(q)**.5*1.25,len(q)))
    return np.array(o)
if __name__=='__main__':
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; fig,ax=plt.subplots(5,1,figsize=(17,30))
    for a,(lab,tags,ap,nb) in zip(ax,(('46 r=2',('46_2','46_3'),2,100),('46 r=1',('46_2','46_3'),0,100),('46 r=3',('46_2','46_3'),4,100),('45',('45_3',),1,50),('32',('32_4',),2,100))):
        D=raw(tags,ap); f,k,s=clean(D,deg=1 if lab=='45' else 2,nh=8 if lab=='45' else 14); p=(D[:,0]*24/P0)%1; h=D[:,0]<np.median(D[:,0]); a.plot(p[k],f[k],'.',c='.8',ms=3)
        for q,c in ((k&h,'b'),(k&~h,'r'),(k,'k')): M=med(p[q],f[q],nb); a.errorbar(M[:,0],M[:,1],M[:,2],fmt='o-',c=c,ms=3,lw=.7)
        a.set_title(f'{lab} n {k.sum()} kept {k.mean():.3f} noise per frame {np.median(D[:,2]):.3f} scale {s:.2f}'); a.set_ylim(np.percentile(f[k],.2)-.05,np.percentile(f[k],99.8)+.05); a.set_xticks(np.arange(0,1.01,.025)); a.grid(alpha=.4); a.tick_params(labelsize=7); print(a.get_title())
    plt.tight_layout(); plt.savefig('F:/Lopside/referee2/p9.png',dpi=55)
