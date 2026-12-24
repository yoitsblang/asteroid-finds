import sys; sys.argv=['x']
import json,pickle,glob,os,numpy as np
from ecl import prep
C=[]
for f in sorted(glob.glob('lc/6364_*.pkl')):
    L=pickle.load(open(f,'rb')); 
    if L is None: continue
    N,B=np.array(L['N'],float),np.array(L['B'],float); bad=(N>1.5*np.nanmedian(N))|(B>3*np.nanmedian(B)); L=dict(L); F=np.array(L['F'],float); F[bad]=np.nan; L['F']=F; q=prep(L)
    if q is None: print(f,'none'); continue
    t,y,w=q; K=np.arange(t[0],t[-1]+1.5,1.5); S=np.maximum(0,1-abs(t[:,None]-K)/1.5); g=np.ones(len(t),bool)
    for _ in range(4): W=np.sqrt(w)*g; x=np.linalg.lstsq(S*W[:,None],y*W,rcond=1e-8)[0]; e=y-S@x; g=abs(e)*np.sqrt(w)<4
    t,e,w=t[g],e[g],w[g]; T=np.ptp(t); fr=np.arange(24/40,24/2/2*2,1/T/8); Z=np.exp(-2j*np.pi*t[:,None]*fr[None,:]) if len(t)*len(fr)<3e7 else None
    if Z is None: continue
    wm=w/w.sum(); p=2*abs((wm*e)@Z); s=np.sqrt(4/w.sum()/2)*1.25; o=np.argsort(-p); seen=[]
    for j in o:
        if all(abs(fr[j]-u)>1.5/T for u in seen): seen.append(fr[j])
        if len(seen)>=6: break
    print(os.path.basename(f),'span %.1f d frames %d V %.1f noise per frame %.3f; strongest waves (hours, half-amplitude %%, sigma):'%(T,len(t),np.nanmedian(L['V']),np.median(1/np.sqrt(w))),' '.join('%.3f:%.1f:%.1f'%(24/u,100*p[abs(fr-u).argmin()],p[abs(fr-u).argmin()]/s) for u in seen)); C.append((os.path.basename(f),t,e,w))
pickle.dump(C,open('c6364.pkl','wb'))
