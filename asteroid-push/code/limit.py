"""How rare must dark comets be? For a push A2 of a given strength: chance that each asteroid would have passed the rules of test C, summed; no find -> share under 3.0/sum (95%)."""
import numpy as np; exec(open('dark.py',encoding='utf8').read().split("print(belt.sum()")[0]); rng=np.random.default_rng(1)
b=belt&np.isfinite(T[:,8]+T[:,10]+T[:,12]); so,sn,sg=[T[b,j]/k[b] for j in (9,11,13)]; A_lim=lim[b]/k[b]; zone=np.digitize(a[b],[2.5,2.82]); print(b.sum(),'asteroids with old and new data'); G_=T[b,2]
wo,wn=1/so**2,1/sn**2
def eff(A,m=100):
    p=np.zeros(b.sum())
    for _ in range(m): eo,en=rng.normal(size=(2,b.sum())); zo,zn=A/so+eo,A/sn+en; tot=(wo*A+wn*A+eo/so+en/sn)/(wo+wn); zt=A/sg+(tot-A)*np.sqrt(wo+wn); p+=(zt>5)&(zo>2.5)&(zn>2.5)&(tot>A_lim)
    return p/m
for A in (5e-14,1e-13,2e-13,3e-13,5e-13,1e-12,2e-12,5e-12,1e-11):
    p=eff(A); print('A2 %.0e AU/d2: %6.0f asteroids would have shown it (%.0f%%) -> share under 1 in %s | inner %.0f middle %.0f outer %.0f'%(A,p.sum(),100*p.mean(),format(int(p.sum()/3),','),*[p[zone==j].sum() for j in range(3)]))
