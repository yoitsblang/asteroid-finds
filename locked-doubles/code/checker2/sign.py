import sys,re; sys.path.insert(0,'F:/Lopside/referee2'); import numpy as np,pickle; from ren import pole; from fit import T0
def damit_dir(lam,bet,P,jd0,x,y,t):
    a=2*np.pi*(t-jd0)*24/P; v=np.array([x*np.cos(a)-y*np.sin(a),x*np.sin(a)+y*np.cos(a),0.]); th=np.radians(90-bet); v=np.array([np.cos(th)*v[0]+np.sin(th)*v[2],v[1],-np.sin(th)*v[0]+np.cos(th)*v[2]]); l=np.radians(lam); return np.array([np.cos(l)*v[0]-np.sin(l)*v[1],np.sin(l)*v[0]+np.cos(l)*v[1],v[2]])
def mine(X,t):
    p=pole(X[0],X[1]); x=np.cross([0,0,1.],p); x/=np.linalg.norm(x); y=np.cross(p,x); a=np.radians(X[3])+2*np.pi*(t-T0)*24/X[2]; return np.cos(a)*x+np.sin(a)*y
o=pickle.load(open('F:/Lopside/referee2/prof_6674.pkl','rb')); 
for t in (2457000,2457900,2458800,2460000):
    g=damit_dir(126,-74,36.565,2456985,.441,.111,t); G=g/np.linalg.norm(g)
    print(t,[(k[2],k[3],round(v[0]),'P %.4f'%v[1][2],'angle to body 2: %.0f'%np.degrees(np.arccos(np.clip(mine(v[1],t)@G,-1,1)))) for k,v in sorted(o.items(),key=lambda q:q[1][0])[:5]])
# all q<1 solutions: predicted offset projected on the Gaia direction, at 2457900
g=damit_dir(126,-74,36.565,2456985,.441,.111,2457900); G=g/np.linalg.norm(g)
for k,v in sorted(o.items(),key=lambda q:q[1][0]): print(k,round(v[0]),'predicted offset along the Gaia direction %+.1f %%'%(100*v[2]*(mine(v[1],2457900)@G)))
