"""Score the whole-picture run by the rules. wscore.py [minimum error units for the list]"""
import glob,pickle,numpy as np,csv,sys
from fast import load
EX=load(); R=pickle.load(open('F:/AsteroidPairs/data/orb.pkl','rb')); W={}
for f in glob.glob('meas/whole/w?.pkl')+glob.glob('meas/themis/w?.pkl')+glob.glob('meas/third/w?.pkl'):
    try: W.update(pickle.load(open(f,'rb')))
    except Exception as x: print('skip',f,x)
rows=[]; full=[len(v) for v in W.values()]; print(len(W),'pictures',sum(full),'asteroid pictures; empty pictures',sum(x==0 for x in full))
for e,v in W.items():
    xt=float(EX[e]['exptime'])
    for a,d in v.items():
        if d.get('s_n',0)<8 or d['magerr_aper8']>.08 or d['off']>.9 or d['mag_aper8']<14.5 or any(g<6 and m<3.5 for g,m in d['nb']): continue
        q=(d['s_ah']-d['s_al'])/2; s=np.sqrt(d['magerr_aper8']**2+d['magerr_aper4']**2+q*q/d['s_n']+.007**2); rows.append((e,a,d['mag_aper4']-d['mag_aper8']-d['s_am'],s,d['J'][8]*xt/3600,d['s_fm'],d['mag_aper4'],d['flags'],d['ra'],d['dec'],d['mag_aper2']-d['mag_aper4']-d['s_bm'],d['J'][5],d['fwhm']-d['s_fm']))
T=np.array(rows); T=T[np.isfinite(T).all(1)]; x,s,tr,w=T[:,2],T[:,3],T[:,4],T[:,5]; X=np.c_[np.ones(len(x)),tr**2,tr**2*w,w-1]; u=np.ones(len(x),bool)
for _ in range(10): c=np.linalg.lstsq(X[u]/s[u,None],x[u]/s[u],rcond=None)[0]; r=x-X@c; z=r/s; sc=1.4826*np.median(abs(z[u]-np.median(z[u]))); u=abs(z)<3*sc
# scatter seen, by brightness
b=np.digitize(T[:,6],[16.5,17.5,18.5,19.5,20.5]); k=np.array([1.4826*np.median(abs(z[(b==i)&(abs(z)<5)]-np.median(z[(b==i)]))) if (b==i).sum()>30 else sc for i in range(6)]); se=np.hypot(s*k[b],.005); z=r/se
print(len(x),'usable,',len(np.unique(T[:,1])),'asteroids; motion fit',np.round(c,4),'scatter/stated by brightness',np.round(k,2)); print('typical error',np.round([np.median(se[b==i]) if (b==i).any() else 0 for i in range(6)],3)); print('above +4/5/7:',[(z>t).sum() for t in(4,5,7)],' below -4/5/7:',[(z<-t).sum() for t in(4,5,7)])
np.savez('meas/wscore.npz',T=T,r=r,z=z,se=se)
