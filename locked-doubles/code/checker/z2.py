"""strength of the predicted losses, pair as fitted to TESS + Gaia by me; edge-on season only; leave one out; false turns"""
from zt import *
rng=np.random.default_rng(5)
def reg(y,E,f,al,sg,fl=.05,rob=True):
    C=np.c_[f==1,f==2,al-.25,E].astype(float); w=1/np.hypot(sg,fl); q=np.ones(len(y))
    for _ in range(20 if rob else 1): x=np.linalg.lstsq(C*(w*q)[:,None],y*w*q,rcond=None)[0]; r=y-C@x; q=1/np.sqrt(1+(r*w/3)**2) if rob else q
    c=np.linalg.pinv((C*(w*q)[:,None]).T@(C*(w*q)[:,None])); dof=len(y)-4; e=np.sqrt(c[3,3]*max(1,((r*w*q)**2).sum()/dof)); C0=C[:,:3]; r0=y.copy(); q0=np.ones(len(y))
    for _ in range(20 if rob else 1): x0=np.linalg.lstsq(C0*(w*q0)[:,None],y*w*q0,rcond=None)[0]; r0=y-C0@x0; q0=1/np.sqrt(1+(r0*w/3)**2) if rob else q0
    return x[3],e,r,((r*w)**2).sum(),np.log1p((r*w/3)**2).sum()*9,r0
for n in (16941,6916):
    m=MOD[n][0]; sp,z=zload(n,m); p=free(n); q0=0 if n==16941 else 2; w=z['sea']==q0; d={k:v[w] for k,v in z.items()}; L,L0,_,_=lights(p,d); E=-2.5*np.log10(L/L0); y=d['red']+2.5*np.log10(L0); s,e,r,c2,rc,r0=reg(y,E,d['fid'],d['al'],d['sigmapsf']); print('\n',n,'season',q0,'n',len(y),'strength %.2f +- %.2f'%(s,e),'plain least squares %.2f +- %.2f'%reg(y,E,d['fid'],d['al'],d['sigmapsf'],rob=False)[:2],'scatter %.3f'%(1.4826*np.median(abs(r-np.median(r)))))
    nl=sorted(set(d['ngt'][E>.05])); v=[reg(y[g],E[g],d['fid'][g],d['al'][g],d['sigmapsf'][g])[:2] for g in (d['ngt']!=k for k in nl)]; print('  leave one loss night out: strength %.2f..%.2f, least s/err %.1f'%(min(a[0] for a in v),max(a[0] for a in v),min(a[0]/a[1] for a in v)))
    from itertools import combinations
    v=[reg(y[g],E[g],d['fid'][g],d['al'][g],d['sigmapsf'][g])[:2] for g in (~np.isin(d['ngt'],k) for k in combinations(nl,3))]; print('  leave three out: strength %.2f..%.2f, least s/err %.1f'%(min(a[0] for a in v),max(a[0] for a in v),min(a[0]/a[1] for a in v)))
    for nm,g in (('g',d['fid']==1),('r',d['fid']==2)):
        a=reg(y[g],E[g],d['fid'][g],d['al'][g],d['sigmapsf'][g]) if g.sum()>6 else None; print('  filter',nm,g.sum(),'points, in loss',(E[g]>.1).sum(),'strength %.2f +- %.2f'%a[:2])
    F=[]
    for t in range(200):
        dd=dict(d); dd['ph']=d['ph']+rng.uniform(.06,.44)*2*np.pi+np.pi*rng.integers(2); a,b,_,_=lights(p,dd,20); ee=-2.5*np.log10(a/b); F.append(reg(d['red']+2.5*np.log10(b),ee,d['fid'],d['al'],d['sigmapsf'])[:5:1])
    print('  false turns better (robust cost) %d of 200, s/err max %.1f, true %.1f; false with 0.5<s<1.5 and s/err>3: %d'%(sum(f[4]<rc for f in F),max(f[0]/f[1] for f in F),s/e,sum(.5<f[0]<1.5 and f[0]/f[1]>3 for f in F)))
    print('   night   fid  mag   sig  E    left(no cover) left(pair)  psi  distnr magnr  ssdist chipsf classtar rb   lim-mag loS loE'); off=r-r
    base=r0*0+ (y-(y-r)) 
    x_=r+s*E   # brightness left over after uncovered pair, zero point from the full fit
    for i in np.where(E>.05)[0]: print('  %d  %d  %.2f %.3f %.2f   %+.2f        %+.2f      %.3f  %4.1f  %5.1f  %4.1f  %5.1f  %.2f %.2f  %.2f  %.0f %.0f'%(d['ngt'][i],d['fid'][i],d['magpsf'][i],d['sigmapsf'][i],E[i],x_[i],x_[i]-E[i],(d['ph'][i]/2/np.pi)%1,d['distnr'][i],d['magnr'][i],d['ssdistnr'][i],d['chipsf'][i],d['classtar'][i],d['rb'][i],d['diffmaglim'][i]-d['magpsf'][i],d['ls'][i],d['lo'][i]))
    o=(E<.02); print('  faintest points outside losses (left over, mag):',np.round(np.sort(x_[o])[::-1][:6],2),'brightest',np.round(np.sort(x_[o])[:4],2),'n',o.sum(),'rms %.3f'%x_[o].std())
    np.savez(f'z2_{n}.npz',E=E,x=x_,ph=d['ph'],jd=d['jd'],r=r)
