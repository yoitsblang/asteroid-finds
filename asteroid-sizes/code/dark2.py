"""are the darkest asteroids really dark? q with other published sizes; selection by source A, test with source B"""
import sys,json,collections
sys.argv=['x']
from group import *
K={int(k):v for k,v in json.load(open('cloud.json')).items()}; P=[p for p in pre() if p[3]<3.6]; N=[p[0] for p in P]; D={p[0]:p[1] for p in P}; al={p[0]:p[4] for p in P}; H={n:S0[n][0] for n in N}
fam=lambda b:'WISE' if b.startswith(('Masiero','Nugent','Mainzer','Pravec','Hung')) else 'AKARI' if b.startswith(('Usui','Ali','Alí','Hasegawa')) else 'IRAS' if b.startswith(('Tedesco','Ryan')) else None
S=collections.defaultdict(dict)
for n,v in K.items():
    if n not in D: continue
    t=collections.defaultdict(list)
    for d,e,m,b,a in v:
        if not d: continue
        g='DIRECT' if m in ('OCC','LC+OCC','LC+Occ','IM','LC+IM','ADAM','SPACE','KOALA','TE-IM','LCI+OCC') else fam(b)
        if g: t[g].append(d)
    for g,x in t.items(): S[g][n]=float(np.median(x))
f=lambda sel,DD=None:'%.3f+-%.3f (%d)'%q(P,sel,DD)
print({g:len(x) for g,x in S.items()})
for lo,hi in ((0,.03),(.03,.035),(.035,.04)):
    dk=np.array([lo<=al[n]<hi and n in K for n in N]); print('table albedo %.3f-%.3f, fetched'%(lo,hi),dk.sum(),'q table',f(dk))
    for g,x in S.items():
        w=[bool(a) and n in x for a,n in zip(dk,N)]
        if sum(w)>=8: print('    %-7s q with its size'%g,f(w,x),'| same with table size',f(w),'| median size/table %.3f'%np.median([x[n]/D[n] for n,g_ in zip(N,w) if g_]))
print('picked as dark (albedo under .037) by A, size from B')
alb=lambda n,d:(1329/d)**2*10**(-.4*H[n])
for A in ('WISE','AKARI','IRAS'):
    for B in ('WISE','AKARI','IRAS'):
        if A==B: continue
        for lo,hi in ((0,.037),(.045,.07)):
            w=[n in S[A] and n in S[B] and H[n] is not None and lo<=alb(n,S[A][n])<hi for n in N]
            if sum(w)>=10: print('  A %-5s B %-5s albedo by A %.3f-%.3f: q with A %s, with B %s, median B/A %.3f'%(A,B,lo,hi,f(w,S[A]),f(w,S[B]),np.median([S[B][n]/S[A][n] for n,g in zip(N,w) if g])))
