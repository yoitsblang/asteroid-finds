"""the complete dark set (table albedo < .040, belt, D>12): q with each kind of size, and the same for occultation; discs up to 60 mas with the width law"""
import sys,json,collections
sys.argv=['x']
from group import *
import group
K={int(k):v for k,v in json.load(open('cloud.json')).items()}; P=[p for p in pre(TH=60.) if p[3]<3.6]; O=np.load('order.npy'); dark=set(O[:944].tolist()); h={p[0]:1/(1+(p[6]/110)**2) for p in P}; al={p[0]:p[4] for p in P}; D={p[0]:p[1] for p in P}
def src(n):
    t=collections.defaultdict(list)
    for d,e,m,b,a in K[n]:
        if d: t['OCC' if m=='OCC' else 'other direct' if m not in ('NEATM','STM','TPM') else b].append(d)
    return {k:float(np.median(v)) for k,v in t.items()}
T={n:src(n) for n in K if n in D}
if __name__=='__main__':
    f=lambda w,x:'%.3f+-%.3f (%d)'%q(P,w,x); tab={n:D[n]*h[n] for n in D}; c=collections.Counter(k for n in T if n in dark for k in T[n])
    print('dark fetched',sum(n in T for n in dark if n in D),'of',sum(n in D for n in dark))
    for lo,hi in ((0,.03),(.03,.035),(.035,.04)):
        print('table albedo %.3f-%.3f'%(lo,hi),'table:',f([p[0] in T and lo<=al[p[0]]<hi and p[0] in dark for p in P],tab))
        for k,m in c.most_common(18):
            w=[p[0] in T and p[0] in dark and lo<=al[p[0]]<hi and k in T[p[0]] and .4<T[p[0]][k]/D[p[0]]<2.5 for p in P]
            if sum(w)>=12: print('    %-20s with its size %s | table, same ones %s | size/table median %.3f'%(k,f(w,{n:T[n][k]*h[n] for n in T if k in T[n]}),f(w,tab),np.median([T[p[0]][k]/D[p[0]] for p,g in zip(P,w) if g])))
