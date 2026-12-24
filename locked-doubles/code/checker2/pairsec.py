import sys; sys.path.insert(0,'F:/Lopside/referee2'); from obj import *
n=int(sys.argv[1]); secs=[int(v) for v in sys.argv[2].split(',')]; P,poles,fl=CFG[n]; d=Data(n,floor=fl,ztf=False,secs=secs); lo,hi=bounds(P); x=pickle.load(open(f'obj_{n}.pkl','rb'))['two'][0][1]; r=run(d,two,np.clip(x,lo+1e-6,hi-1e-6),lo,hi,nfev=25); s,rr=report(d,r.x,two); print(n,secs,'PAIR',s,r.x.round(3).tolist())
