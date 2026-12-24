import sys; sys.path.insert(0,'F:/Lopside/referee2'); import numpy as np
from datetime import datetime,timedelta
for n in (1365,49938,6674,9670):
    q=np.load(f'd_{n}.npy'); print(n,q.shape,q[0].round(3).tolist()[:4])
    g=q[:,-1] if len(np.unique(q[:,-1]))<8 else None
    for c in range(q.shape[1]):
        u=np.unique(q[:,c])
        if len(u)<8: 
            for v in u:
                t=q[q[:,c]==v,0]; f=lambda x:(datetime(2000,1,1,12)+timedelta(days=x-2451545)).strftime('%Y-%m-%d %H:%M'); print('  sector',v,f(t.min()),f(t.max()),len(t))
