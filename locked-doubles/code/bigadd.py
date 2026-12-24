"""hits of the big search into the lists that the follow-up tools read: wide/zbig.pkl"""
import sys,pickle,glob,os; sys.path.insert(0,'F:/Lopside'); from build import spin,facets,A; import numpy as np
S1,H1,V=pickle.load(open('F:/Lopside/bigsh.pkl','rb')); R={}
for f in glob.glob('F:/Lopside/ztf/farm_big*.pkl'):
    try: R.update({k:v for k,v in pickle.load(open(f,'rb')).items() if isinstance(v,dict)})
    except Exception: pass
F='F:/Lopside/wide/zbig.pkl'; L=pickle.load(open(F,'rb')) if os.path.exists(F) else []; have={l['u'] for l in L}; n=0
for u,v in R.items():
    if u in have or v['gain']<35: continue
    k=v['am']; s=spin(S1[k]); L.append(dict(u=u,model=k[1],src='bigsh',P=s['P'],lam=s['lam'],bet=s['bet'],ax=(1.3,1.,.8),c2=1.,ph=np.full(24,.1),la=0.,D=np.nan,x=0.,y=0.,cov=(1,0,1),ang=0.)); n+=1
pickle.dump(L,open(F+'.t','wb')); os.replace(F+'.t',F); print('added',n,'total',len(L))
