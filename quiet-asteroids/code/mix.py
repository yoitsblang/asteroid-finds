"""mix.py pilot|final : share of asteroids with a tail of strength F, from the lopsidedness of the uncovered wedge difference; weights from stars. Pilot shows only controls and fake tails."""
import sys,numpy as np; from tailscore import *; from scipy.optimize import minimize_scalar
mode=sys.argv[1] if len(sys.argv)>1 else 'pilot'; F=(1,2,3,5,10,20); GR=np.linspace(-60,60,4801); rng=np.random.default_rng(7)
def dens(u):
    """symmetric density of scaled values: finer kernel in the middle, wide in the wings"""
    a=np.sort(np.abs(u)); n=len(a); h=lambda x:np.maximum(.25,.18*np.abs(x)); H=np.histogram(np.r_[a,-a],bins=np.linspace(-60.0125,60.0125,4802))[0]/(2*n*.025); out=np.zeros_like(GR); 
    idx=np.nonzero(H)[0]
    for i in idx: w=h(GR[i]); k=np.exp(-.5*((GR-GR[i])/w)**2); out+=H[i]*k/k.sum()
    out=.995*out/(out.sum()*.025)+.005*np.exp(-np.abs(GR)/15)/30; return (out+out[::-1])/2
def prep(A,S,tA,tS):
    y,s=(lambda X,e:(X,e))(*stat(A,tA,False)); ys,es=stat(S,tS,False); f=.4; return y,np.hypot(s[:,0],f),ys,np.hypot(es[:,0],f)
class Mix:
    def __init__(s,sg,ys,es,nq=4):
        s.q=np.quantile(sg,np.linspace(0,1,nq+1)); s.q[0]=0; s.q[-1]=9e9; s.D=[]
        for a,b in zip(s.q,s.q[1:]):
            k=(es>=a)&(es<b); u=np.r_[ys[k,0]/es[k],ys[k,1]/es[k]]; s.D.append(np.log(dens(np.clip(u,-59,59))))
    def g(s,y,sg,f,e0=.05):
        """weight for lopsidedness: positive where a tail of strength f makes the tail side likelier; g(-y)=-g(y)"""
        c=np.searchsorted(s.q,sg,side='right')-1; p=lambda v:np.exp(np.array([np.interp(np.clip(v[i],-59,59),GR,s.D[c[i]]) for i in range(len(v))])); a,b,m=p((y-f)/sg),p((y+f)/sg),p(y/sg); return (a-b)/(2*(1-e0)*m+e0*(a+b))
def run(y,sg,pic,mx,n=400):
    """share E = mean of g over what g would give if every one had the tail (own mirrored values moved by f); cannot be biased by a wrong P0, only made less sharp"""
    u,k=np.unique(pic,return_inverse=True); I=rng.integers(0,len(u),(n,len(u))); o=[]
    for f in F: G=mx.g(y,sg,f); N=(mx.g(y+f,sg,f)+mx.g(f-y,sg,f))/2; a,b=np.bincount(k,G),np.bincount(k,N); e=a.sum()/b.sum(); B=a[I].sum(1)/b[I].sum(1); o.append((e,B.std(),np.quantile(B,.95)))
    return o
show=lambda nm,o:print('%-44s'%nm,' | '.join('F%d%%: %+.1f +- %.1f (<%.1f)'%(f,100*a,100*b,100*max(a+1.645*b,c)) for f,(a,b,c) in zip(F,o)),flush=True)
if __name__=='__main__':
    A,S,bad=load(); use=lambda L:[q for q in L if q['pk']<100]; A,S=use(A),use(S); P=lambda L:np.array([q['pic'] for q in L]); an=lambda q:0; bA=lambda q:(q['behind']-q['anti'])%360; bS=lambda q:q['off2']; pA,pS=P(A),P(S)
    y,sg,ys,es=prep(A,S,an,an); mx=Mix(sg,ys,es); print(len(set(pA)),'pictures',len(A),'asteroids',len(S),'stars. Share of asteroids with a tail, in percent, with 1 error (and 95% limit):')
    show('CONTROL asteroids, at right angles',run(y[:,1],sg,pA,mx)); k=rng.permutation(len(S))[:len(A)]; show('CONTROL stars instead, away from the Sun',run(ys[k,0],es[k],pS[k],mx)); 
    for f in (2,3,5,10):
        O=[]
        for _ in range(12): yy=y[:,1]*np.where(rng.random(len(y))<.5,1,-1); t=rng.random(len(y))<.05; yy=yy+t*f*.93*np.exp(.4*rng.normal(size=len(y))-.08); O.append(run(yy,sg,pA,mx,60))
        show('CHECK 5%% given a tail near %d%%, mean of 12 draws'%f,np.mean(O,0))
    if mode=='final':
        import json; y2,sg2,ys2,es2=prep(A,S,bA,bS); m2=Mix(sg2,ys2,es2); RS=run(y[:,0],sg,pA,mx,2000); RB=run(y2[:,0],sg2,pA,m2,2000); show('RESULT away from the Sun',RS); show('RESULT behind on the orbit',RB); show('stars, all, away from the Sun',run(ys[:,0],es,pS,mx,2000)); show('stars, all, behind on the orbit',run(ys2[:,0],es2,pS,m2,2000)); show('asteroids, at right angles',run(y[:,1],sg,pA,mx,2000))
        EXP=[]
        for j,f in enumerate(F):
            O=[]
            for _ in range(30): yy=y[:,1]*np.where(rng.random(len(y))<.5,1,-1); t=rng.random(len(y))<.05; O.append(run(yy+t*f*.93*np.exp(.4*rng.normal(size=len(y))-.08),sg,pA,mx,40)[j])
            O=np.array(O); EXP.append((O[:,0].mean(),O[:,0].std(),0)); a,b,_=RS[j]; a2,b2,_=RB[j]; print('tails around %2d%% of the light: 5%% of asteroids would give %+.1f, measured away from the Sun %+.1f +- %.1f, 95%% limit %.1f, so a true share under %.1f%%  %s | behind on the orbit limit %.1f, true share under %.1f%%'%(f,100*EXP[j][0],100*a,100*b,100*(a+1.645*b),5*(a+1.645*b)/EXP[j][0],'5% CONTRADICTED' if a+1.645*b<EXP[j][0] else ('SUPPORTED' if a>4*b else 'open'),100*(a2+1.645*b2),5*(a2+1.645*b2)/EXP[j][0]),flush=True)
        json.dump(dict(result=RS,behind=RB,expected=EXP,pictures=len(set(pA)),asteroids=len(A),stars=len(S),title='%s asteroids: do 5%% of them have faint tails?'%format(len(A),',')),open('meas/mix_final.json','w'))
        for lab,g in (('H under 15',lambda q:q['H']<15),('H 15 to 16.5',lambda q:15<=q['H']<16.5),('H over 16.5',lambda q:q['H']>=16.5),('phase over 6',lambda q:q['phase']>6),('nearer than 2.5 AU',lambda q:q['r']<2.5),('beyond 2.9 AU',lambda q:q['r']>2.9)):
            k=np.array([g(q) for q in A]); show('  '+lab+' (%d)'%k.sum(),run(y[k,0],sg[k],pA[k],mx,400))
