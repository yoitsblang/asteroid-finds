"""calibration: what trapezoid half width does a pair of known (b1+b2)/d give, in the real geometry"""
import sys; sys.path.insert(0,'F:/Lopside/referee2'); from obj import *; from drops import go
for n,s,P0,key,x0 in ((1365,71,31.4655,.9,(.316,.816)),(6674,91,36.565,.8,(.343,.846)),(49938,68,25.105,None,(.34,.844))):
    d=Data(n,floor=CFG[n][2],ztf=False,secs=[s]); 
    if key: o=pickle.load(open(f'prof_{n}.pkl','rb')); k=min((k for k in o if k[3]==key),key=lambda k:o[k][0]); x=o[k][1]
    else: x=pickle.load(open('k2.pkl','rb'))[0][1]
    f=10**(-.4*mags(d,*two(x),*x[:4],x[4],disc(3000))); f/=np.median(f); p=((d.t-2460000)*24/P0)%1; q,dq,sc=go(p,f,f*.012,4,x0); ob=10**(-.4*(d.m-np.median(d.m))); q2,_,_=go(p,ob,ob*d.e*.92,4,x0); C,A,R=two(x); w=np.sqrt((A[:,0]*np.sin(R))**2+(A[:,1]*np.cos(R))**2); print(n,s,'model (w1+w2)/d %.3f = %.1f deg'%(w.sum(),np.degrees(np.arcsin(w.sum()))),'trapezoid half width model %.4f %.4f depth %.3f %.3f'%(q[1],q[5],q[3],q[7]),'data %.4f %.4f depth %.3f %.3f'%(q2[1],q2[5],q2[3],q2[7]))
