"""Henyey, same 1053 points and loss for every body: touching/overlapping ellipsoids from many starts, and any convex body"""
import sys; sys.path.insert(0,'F:/Lopside/referee2'); from obj import *; from sfit import thin; import time
P,poles,fl=CFG[1365]; d=thin(Data(1365,floor=fl)); lo,hi=bounds(P); t0=time.time(); T3=pickle.load(open('t3.pkl','rb')); B=(1e9,)
for G in (1.,1.15):
    st=[]
    for i in (0,1): x=T3[(i,1.)][1]; f=x[5]; st.append(np.r_[x[:5],f,x[6],x[7],1-f,x[8],x[9],x[10],x[11]])
    for l,b in poles:
        for e in ([.5,.1,.1,.5,.1,.1,0,0],[.5,.3,.2,.5,.3,.2,0,0]): st.append(scan(d,l,b,P,Gsh(G),e,12))
    for x in st:
        if time.time()-t0>75: break
        r=run(d,Gsh(G),x,lo,hi,nfev=16)
        if r.cost<B[0]: B=(r.cost,r.x,G); s,rr=report(d,r.x,Gsh(G)); print('TOUCHING G',G,'robust %.0f'%rob(d,rr),' '.join(s.split()[4:]),r.x.round(3).tolist(),'%.0f s'%(time.time()-t0),flush=True)
