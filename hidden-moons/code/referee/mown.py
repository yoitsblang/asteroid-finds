"""own version of TEST M: star/noisy frames out, with and without a half-orbit sine taken out at every trial period; pseudo-own periods as a check of fairness"""
from three import *
import time,collections
t0=time.time(); C=json.load(open('F:/Moons/tess/tilt.json')); rng=np.random.default_rng(8); out={}
def stat(t,e,s,P,dur,T,wave):
    best=-9
    for u in (-.12,-.04,.04,.12):
        p=P*(1+u*P/T); x=e
        if wave: c,sn=np.cos(4*np.pi*t/p),np.sin(4*np.pi*t/p); A=np.c_[np.ones(len(t)),c,sn]; x=e-A@np.linalg.solve(A.T@A,A.T@e)
        m=max(6,int(np.ceil(3*p/dur))); m+=m%2; b=np.minimum(((t/p)%1*m).astype(int),m-1); S=np.bincount(b,x,m); n=np.bincount(b,minlength=m).astype(float); S=S+np.roll(S,1)+np.roll(S,-1); n=n+np.roll(n,1)+np.roll(n,-1); S2,n2=S+np.roll(S,m//2),n+np.roll(n,m//2); ok=(n>0)&(np.roll(n,m//2)>0)
        if ok.any(): best=max(best,(-S2[ok]/np.sqrt(n2[ok])).max()/s)
    return best
for k in sorted(C):
    n=int(k.split('_')[0])
    if n not in F or F[n]['cls']!='A' or not os.path.exists('F:/Moons/tess/lc/'+k+'.pkl'): continue
    if time.time()-t0>92: print('stopped at',k); break
    z=F[n]
    try: _,t,y,N,B,L,e,s,h=load(k)
    except Exception as x: print(k,repr(x)[:60]); continue
    dt=np.median(np.diff(t)); q=max(1,int(round(1/144/dt)))
    bad=(N>1.5*np.median(N))|(B>3*np.median(B)); lim_=5*s; g0=(N<2.5*np.median(N))&(abs(e)<8*s); g1=~bad&(abs(e)<5*s)
    (s0,s1),(e0,e1)=C[k]; kk=z['k1'] if z['k1'] and np.isfinite(z['k1']) else .4; D1=z['D']/np.sqrt(1+kk*kk); lim=np.degrees(np.arcsin(min(1,.5*D1*(1+kk)*1.1/z['a']))); m_=lambda a,b:0. if a*b<0 else min(abs(a),abs(b)); ti=min(m_(s0,s1),m_(e0,e1)); cl='MUST' if ti<.5*lim else 'cannot' if ti>lim+2*z['dpole'] else 'maybe'; P=z['P']; dur=z['D']/(2*np.pi*z['a']/P); T=np.ptp(t); r={}
    PR=[p for p in P*rng.uniform(.6,1.6,260) if abs(1/p-1/P)>1.5/T][:90]
    if len(PR)<40: continue
    for nm,g,wv in (('plain',g0,False),('no stars',g1,False),('no stars, no wave',g1,True)):
        tt,ee=t[g],e[g]
        if q>1: kq=np.arange(len(tt))//q; c=np.bincount(kq); tt,ee=np.bincount(kq,tt)/c,np.bincount(kq,ee)/c
        if len(tt)<200: r[nm]=(np.nan,)*4; continue
        ss=1.4826*np.median(abs(ee-np.median(ee))); own=stat(tt,ee,ss,P,dur,T,wv); R=np.array([stat(tt,ee,ss,p,dur,T,wv) for p in PR]); x=np.array(PR)/P; near=(x>.85)&(x<1.18); r[nm]=((1+(R>=own).sum())/(1+len(R)),own,np.mean([(R>=v).mean() for v in R[near]]) if near.any() else np.nan,R.max())
    out[k]=dict(n=n,cl=cl,ti=ti,lim=lim,T=T,P=P,r=r)
json.dump(out,open('mown.json','w')); print(len(out),'curves %.0f s'%(time.time()-t0))
for cl in ('MUST','maybe','cannot'):
    K=[k for k in out if out[k]['cl']==cl]
    for nm in ('plain','no stars','no stars, no wave'):
        by=collections.defaultdict(list); [by[out[k]['n']].append(out[k]['r'][nm][0]) for k in K if np.isfinite(out[k]['r'][nm][0])]; a=np.concatenate([v for v in by.values()]); ast=np.array([np.exp(np.mean(np.log(v))) for v in by.values()]); print('%-6s %-18s curves %d asteroids %d: mean share %.2f, under .05: %d (expected %.1f) | asteroids: median of the geometric mean %.2f | periods close to the own one (0.85-1.18) as a check: mean share %.2f'%(cl,nm,len(a),len(by),a.mean(),(a<.05).sum(),.05*len(a),np.median(ast),np.nanmean([out[k]['r'][nm][2] for k in K])))
for k in sorted(out,key=lambda k:(out[k]['cl']!='MUST',out[k]['cl']!='maybe',out[k]['r']['no stars, no wave'][0])):
    v=out[k]; print('%-6s %-14s tilt %4.1f/%4.1f orbits %.1f | plain share %.2f (%.1f, max %.1f) | no stars %.2f (%.1f, %.1f) | and no wave %.2f (%.1f, %.1f)'%(v['cl'],k,v['ti'],v['lim'],v['T']/v['P'],*[v['r'][q][i] for q in v['r'] for i in (0,1,3)]))
