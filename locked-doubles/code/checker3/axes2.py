import pickle,glob,sys,numpy as np,csv,time; sys.path.insert(0,'F:/Lopside/referee2'); from geom import pole,ang
S=[1313,9607,15321,27483,34873,35618,11511]
A={int(r['id']):int(r['number']) for r in csv.DictReader(open('F:/Lopside/lit/asteroids.csv',encoding='utf-8-sig')) if r['number']}; Q={u:{} for u in S}
import os
for src in ('raw1101','raw1001','raw1','raw'):
    if not os.path.exists(f'F:/Lopside/{src}.pkl'): continue
    Z=pickle.load(open(f'F:/Lopside/{src}.pkl','rb')); 
    for (a,m),s in Z[0].items():
        if A.get(a) in S: Q[A[a]][m]=(src,s.split('\n')[0])
    del Z
Z=pickle.load(open('F:/Lopside/bigsh.pkl','rb')); print(type(Z),[ (type(v),len(v)) for v in Z] if isinstance(Z,(tuple,list)) else ''); S1=Z[0]; k=next(iter(S1)); print('key',k,repr(S1[k])[:200])
for k,s in S1.items():
    a=k[0] if isinstance(k,tuple) else k; u=A.get(a)
    if u in S: Q[u][k[1] if isinstance(k,tuple) else k]=('bigsh',(s.split('\n')[0] if isinstance(s,str) else str(s)[:80]))
for u in S: print(u,Q[u])
pickle.dump(Q,open('axes.pkl','wb'))
