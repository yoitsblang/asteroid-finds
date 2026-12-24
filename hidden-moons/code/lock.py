import json,csv,numpy as np,glob
from lc import LC
sp={int(r[0]):r for r in list(csv.reader(open('F:/Yark/dr4spin.csv')))[1:]}; d={}
for f in ['ps1_0.json','ps2_0.json','ps2_1.json']:
    try: d.update(json.load(open(f)))
    except Exception as e: print(f,e)
def spins(k):
    o=[]
    if k in sp: o.append(('DR4',abs(float(sp[k][1]))))
    try: o.append(('database',float(LC[k]['P'])))
    except Exception: pass
    return o
K=[int(k) for k in d]; T=1900.
def match(k,ks):
    m=[]
    for src,h in spins(ks):
        if h<8: continue
        for i,z in enumerate(d[str(k)]['L'][:6]):
            for mult in (1,2):
                tol=1.2/T if src=='DR4' else max(1.2/T,.002/z[1])
                if abs(1/z[1]-24/(h*mult))<tol: m.append((i,z[1],src,h,mult,z[0]))
    return m
c=0
for k in K:
    m=match(k,k)
    if m: v=d[str(k)]; L=v['L']; left=(v['c0']-L[0][0])/(v['N']-12); c+=1; print(k,'D %.1f G %.1f jitter %.1f gap %.0f left %.2f'%(v['D'],v['G'],v['c0']/(v['N']-7),(L[0][0]-L[1][0])/max(left,1) if len(L)>1 else -1,left),[('place %d'%(x[0]+1),'orbit %.3f h'%(24*x[1]),x[2],x[3],'x%d'%x[4]) for x in m])
rng=np.random.default_rng(1); q=[]
for _ in range(100): p=rng.permutation(K); q.append(sum(bool(match(a,int(b))) for a,b in zip(K,p)))
print(len(K),'asteroids;',c,'with a match; swapped: mean %.2f, greatest %d'%(np.mean(q),max(q)))
def first(k,ks):
    v=d[str(k)]['L']
    if not v: return False
    return any(8<=h<300 and abs(1/v[0][1]-24/h)<1.2/T for s,h in spins(ks))
a=[k for k in K if first(k,k)]; q=[sum(first(x,int(b)) for x,b in zip(K,rng.permutation(K))) for _ in range(300)]; print('BEST period = spin period (8-300 h): %d; swapped: mean %.2f, greatest %d'%(len(a),np.mean(q),max(q)))
J=json.load(open('johnston.json'))
for k in a:
    v=d[str(k)]; z=v['L'][0]; s=dict(spins(k)); print('%d%s D %.1f: orbit %.4f h, spin %.4f h (diff %.0e), R %.2f+-%.2f km = %.3f D, jitter %.1f -> %.2f'%(k,'*' if str(k) in J else '',v['D'],24*z[1],s.get('DR4',0),24*z[1]/s.get('DR4',s.get('database'))-1,z[2],z[2]*z[3],z[2]/v['D'],v['c0']/(v['N']-7),(v['c0']-z[0])/(v['N']-12)))
