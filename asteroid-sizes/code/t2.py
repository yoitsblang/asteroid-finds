"""Test T2: fall of q for slow spinners, list by list"""
import sys,json,collections,csv; sys.argv=['x']
from group import *
P=[p for p in pre(TH=60.) if p[3]<3.6]; h={p[0]:1/(1+(p[6]/110)**2) for p in P}; D={p[0]:p[1] for p in P}; al={p[0]:p[4] for p in P}; K={int(k):v for k,v in json.load(open('cloud.json')).items()}; R={int(r[0]):abs(float(r[1] or 0)) for r in list(csv.reader(open('F:/Yark/dr4spin.csv')))[1:]}
T=collections.defaultdict(dict)
for n,v in K.items():
    if n not in D or not R.get(n): continue
    t=collections.defaultdict(list)
    for d,e,m,b,a in v:
        if d: t['OCC' if m=='OCC' else b if m in ('NEATM','STM','TPM') else 'x'].append(d)
    for k,x in t.items(): T[k][n]=float(np.median(x))
C=lambda n:n in K and n in D and R.get(n)
sl=[p[0] for p in P if C(p[0]) and R[p[0]]>50]; no=[p[0] for p in P if C(p[0]) and 5<R[p[0]]<20]; print('slow fetched',len(sl),'normal',len(no)); S=set(sl); N=set(no)
f=lambda X,x:q(P,[p[0] in X and p[0] in x and .4<x[p[0]]/D[p[0]]<2.5 for p in P],{n:x[n]*h[n] for n in x if n in h})
tab={n:D[n] for n in D}; a,b=f(S,tab),f(N,tab); print('table size              slow %.3f+-%.3f (%d) normal %.3f+-%.3f (%d) ratio %.3f+-%.3f'%(*a,*b,a[0]/b[0],a[0]/b[0]*np.hypot(a[1]/a[0],b[1]/b[0])))
for k,x in sorted(T.items(),key=lambda z:-len(z[1])):
    a,b=f(S,x),f(N,x)
    if a[2]<40: continue
    a2,b2=f(S&set(x),tab),f(N&set(x),tab); r=lambda a,b:(a[0]/b[0],a[0]/b[0]*np.hypot(a[1]/a[0],b[1]/b[0])); print('%-22s slow %.3f+-%.3f (%d) normal %.3f+-%.3f (%d) ratio %.3f+-%.3f | table sizes, same ones: ratio %.3f+-%.3f'%(k,*a,*b,*r(a,b),*r(a2,b2)))
