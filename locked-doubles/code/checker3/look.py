import json,pickle,os,numpy as np
C={c['u']:c for c in json.load(open('F:/Lopside/cat.json'))}; S=[1313,9607,15321,27483,34873,35618]; SZ=json.load(open('F:/Rulers/sizes.json'))['d']
for u in S: print(json.dumps(C[u])[:700],'| H,D,-,+,alb',SZ.get(str(u)),'| ztf',os.path.exists(f'F:/Lopside/ztf/all/{u}.npy'))
z=pickle.load(open('F:/Lopside/wide/zbig.pkl','rb')); print(type(z),len(z)); 
it=z.items() if isinstance(z,dict) else enumerate(z)
n=0
for k,v in it:
    if n<1: print('first',k,str(v)[:500])
    n+=1
