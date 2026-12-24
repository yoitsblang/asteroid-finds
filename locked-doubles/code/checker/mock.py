"""TEST Z on made-up ZTF data from ONE convex body (fitted to TESS+Gaia, no eclipses), real times and errors"""
import re; from gn import *; src=open('z2.py').read(); exec(src[src.index('def reg'):src.index('for n in (16941')])
rng=np.random.default_rng(11)
for n,m in ((6916,19667),(16941,23621)):
    sp,h,D,Z,ed=setup(n,m); d={k:v[ed] for k,v in Z['z'].items()}; q=np.load(f'gn_{n}_{m}_TESS3.npz'); mag1=-2.5*np.log10(mat(dict(O=d['O'],S=d['S'],ph=d['ph']),q['G'])@q['x']); p=free(n); L,L0,_,_=lights(p,d); E=-2.5*np.log10(L/L0); U=-2.5*np.log10(L0); out=[]; w=0
    for t in range(300):
        y=mag1+rng.normal(size=len(E))*np.hypot(.65*d['sigmapsf'],.025); s,e=reg(y-U,E,d['fid'],d['al'],d['sigmapsf'])[:2]; out.append((s,e)); w+=(.5<=s<=1.5) and s/e>3
    o=np.array(out); s,e=reg(d['red']-U,E,d['fid'],d['al'],d['sigmapsf'])[:2]; print(n,'real data strength %.2f +- %.2f | one-body mocks: median %.2f, 5..95 %% %.2f..%.2f, s/err median %.1f, pass the 0.5-1.5 and >3 errors rule %d of 300, as strong as the real one %d'%(s,e,np.median(o[:,0]),*np.percentile(o[:,0],[5,95]),np.median(o[:,0]/o[:,1]),w,(o[:,0]>=s).sum()))
