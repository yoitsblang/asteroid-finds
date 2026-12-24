import numpy as np
G=6.674e-11
for nm,P,W,dW,dl,B,dep in (('Henyey s71 2nd half',31.4655,.0445,.0008,6.7,1.5,(.404,.441)),('Henyey s71 1st half',31.4655,.0508,.0011,10.7,1.5,(.456,.446)),('Henyey s71, pole 2',31.4655,.0475,.0008,6.,3,(.416,.435)),('Cezanne s91',36.565,.0550,.0027,11.5,2.5,(.353,.519)),('49938 s68',25.105,.0517,.0042,3.5,6.5,(.448,.497))):
    w=W*360-dl/2; s=np.sqrt(np.sin(np.radians(w))**2*np.cos(np.radians(B))**2+np.sin(np.radians(B))**2); K=3*np.pi/(G*(P*3600)**2); f=min(dep); r=(f/(1-f))**.5; f2=max(dep); r2=(f2/(1-f2))**.5
    out=[]
    for q in (1.,max(r,.5)):
        r1=s/(1+q); V=r1**3*(1+q**3); out.append((q,1/r1,K/V,K/V/1.35/.9))
    print(f'{nm}: half width corrected {w:.1f} deg -> (r1+r2)/d {s:.3f}, gap for round bodies {1-s:.2f} d; min brightness ratio from depth {f:.3f}: {f/(1-f):.2f} -> size ratio >= {r:.2f} | ',' ; '.join('q %.2f d/r1 %.1f density round %.0f, long 1.35 & flat .9: %.0f'%o for o in out))
D=10.89; 
