import numpy as np,time,sys,concurrent.futures as cf; from mpc import get
import json; N=json.load(open(sys.argv[2])); N=N[:int(sys.argv[3])] if len(sys.argv)>3 else N; t=time.time(); k=0; bad=0; lim=float(sys.argv[1])
def one(n):
    global bad
    try: get(int(n))
    except Exception as e: bad+=1; print(n,repr(e)[:90],flush=True)
for a in range(0,len(N),60):
    with cf.ThreadPoolExecutor(3) as p: list(p.map(one,N[a:a+60]))
    if a%600==0: print(a+60,'%.0f s'%(time.time()-t),'errors',bad,flush=True)
    if time.time()-t>lim: break
print('DONE',a+60)
