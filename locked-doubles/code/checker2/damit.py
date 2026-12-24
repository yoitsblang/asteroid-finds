import pickle,numpy as np,csv
A={int(r['id']):int(r['number']) for r in csv.DictReader(open('F:/Lopside/lit/asteroids.csv',encoding='utf-8-sig')) if r['number']}
out={}
for src in('raw1101','raw1001','raw1','raw'):
    S,H,T=pickle.load(open(f'F:/Lopside/{src}.pkl','rb'))
    for (a,m),s in S.items():
        if A.get(a) in(1365,49938): print(src,a,m,A[a],repr(s),(a,m) in H); out[(A[a],m,src)]=(s,H.get((a,m)),T.get((a,m)) if isinstance(T,dict) else None)
    del S,H,T
pickle.dump(out,open('damit.pkl','wb'))
