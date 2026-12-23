"""Fake pushes put into real positions of real asteroids (ground and Gaia), then the whole way: reading, night means, combination, flag, careful fit, rules of test C. inject.py COUNT PART"""
import sys; AR=sys.argv[:]; sys.argv=['x']; import clean,g1b,full; from clean import *; from comb import ground,sol,X05,T0G
P_=float; INJ=[0.]; r0=g1b.resid
def resid_i(X,P,O,S,ra,de,m,r,h): r0(X,P,O,S,ra,de,m,r,h); r+=h[:,:,6]*INJ[0]
for m in (g1b,full,clean): m.resid=resid_i
res0=Test.residuals
def residuals_i(z,kp=.5): res0(z,kp); z.o=z.o+z.h[:,6]*INJ[0]
Test.residuals=residuals_i
def way(n,A):
    INJ[0]=0.; q=dict(find(n)); R=q['R'].copy(); R[:,9]+=R[:,6]*A; q['R']=R; INJ[0]=A; c,i,e=IXg[n]; a=np.array(np.load(GF[c],mmap_mode='r')[i:e]); a,tt,O,b,nt=prep(a,CO); o,share=g1b.one(n,q,None,a,tt,O,b,nt); k=q['k']
    sc=np.abs(R[:,:6]).max(0); d=np.linalg.lstsq(R[:,:6]/sc,R[:,9]+R[:,6]*q['A2'],rcond=None)[0]/sc; G=R.copy(); G[:,9]=R[:,9]+R[:,6]*q['A2']-R[:,:6]@d; st=[0,1,2,3,4,5]; Z=np.zeros(9); row=np.full(27,np.nan); row[:6]=[n,q['a'],q['g'],q['D'],q['f'],q['n']]; x,s,_=sol([G],st+[6]); row[6:8]=x*k,s*k
    if o is not None:
        E=[ground(o,Z,lambda o:(o[:,0]<T0G)),ground(o,Z,lambda o:(o[:,0]>=T0G)&(o[:,1]!=X05)),None]
        for L,j in (([0],8),([1],10),([0,1],12)):
            use=[G]+[E[i][0] for i in L if E[i]]
            if len(use)>1: x,s,_=sol(use,st+[6]); row[j:j+2]=x*k,s*k
        row[25:27]=[E[0][4] if E[0] else np.nan,E[1][4] if E[1] else np.nan]
    fl=bool(clean.flagged(row[None])[0]); v=row; note=''
    if fl:
        find0=full.find; clean.find=lambda m:q
        try: v=np.array(clean.cleanfit(n),float)
        except Exception as x_: note=repr(x_)[:60]
        clean.find=find0
    z=lambda j:v[j]/v[j+1]; ok=abs(z(12))>5 and abs(z(8))>2.5 and abs(z(10))>2.5 and z(8)*z(10)>0 and abs(v[12])>2*6e-4/v[3]
    return fl,ok,v[12]/k,v[13]/k,(v[27] if len(v)>27 else 0),share,note
if __name__=='__main__':
    T=np.load('combm.npy'); N=np.load('normal.npy'); m=dict(zip(N[:,0],N[:,4])); w=(T[:,1]>2)&(T[:,1]<3.5)&(abs(T[:,12]/T[:,13])<2)&np.isfinite(T[:,8]+T[:,10]); w&=np.array([m.get(n,0)>1.67 for n in T[:,0]]); rng=np.random.default_rng(5); L=rng.choice(T[w,0],int(AR[1]),replace=False).astype(int); S={int(r[0]):r for r in T[w]}; k=lambda a:2/a**2/(0.01720209895/a**1.5)*365.25e6
    for A in (3e-13,1e-12,5e-12,3e-11):
        got=0; exp=0; rec=[]; bad=[]
        for n in L:
            sg=rng.choice([-1,1]); r=S[n]; s=r[13]/k(r[1]); exp+= (A/s>5)&(A/(r[9]/k(r[1]))>2.5)&(A/(r[11]/k(r[1]))>2.5)&(A*k(r[1])>2*6e-4/r[3])
            try: fl,ok,v,e,dr,sh,nt_=way(n,sg*A)
            except Exception as x_: bad.append((n,repr(x_)[:60])); continue
            got+=ok; 
            if ok: rec.append((v*sg-A)/np.hypot(e,0))
            elif A>8e-13: bad.append((n,'a %.2f'%r[1],'flag %d'%fl,'%.1e+-%.1e'%(v*sg,e),'dropped %d'%dr,'share %.2f'%sh,nt_))
        print('A2 %.0e: found %d of %d, expected %d; recovered minus true, in errors: median %+.2f'%(A,got,len(L),exp,np.median(rec) if rec else np.nan),bad[:6],flush=True)
