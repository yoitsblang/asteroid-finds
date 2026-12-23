"""Where would dust be? Grains released at t0 with radiation pressure beta; position angle and distance from the asteroid. usage: syn.py N"""
import sys,numpy as np,urllib.request,urllib.parse
def vec(cmd,ts,c='500@10'):
    q={'format':'text','COMMAND':f"'{cmd}'",'OBJ_DATA':'NO','MAKE_EPHEM':'YES','EPHEM_TYPE':'VECTORS','CENTER':f"'{c}'",'TLIST':' '.join("'%.5f'"%t for t in ts),'REF_PLANE':'FRAME','OUT_UNITS':'AU-D','CSV_FORMAT':'YES','VEC_TABLE':'2'}
    s=urllib.request.urlopen('https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode(q),timeout=90).read().decode(); return np.array([[float(x) for x in l.split(',')[2:8]] for l in s.split('$$SOE')[1].split('$$EOE')[0].strip().split('\n')])
K=0.01720209895**2
def prop(x,v,mu,dt,n=400):
    h=dt/n; a=lambda x:-mu*x/np.linalg.norm(x)**3
    for _ in range(n): k1=v; l1=a(x); k2=v+h/2*l1; l2=a(x+h/2*k1); k3=v+h/2*l2; l3=a(x+h/2*k2); k4=v+h*l3; l4=a(x+h*k3); x=x+h/6*(k1+2*k2+2*k3+k4); v=v+h/6*(l1+2*l2+2*l3+l4)
    return x,v
def sky(d): d=d/np.linalg.norm(d); return np.arctan2(d[1],d[0]),np.arcsin(d[2])
if __name__=='__main__':
    n=sys.argv[1]; J=lambda s:float((np.datetime64(s)-np.datetime64('1858-11-17'))/np.timedelta64(1,'D'))+2400000.5
    N=['2024-09-03','2024-09-11','2024-09-24','2024-10-06','2024-11-01','2024-11-30','2024-12-13']; R=['2024-06-25','2024-07-15','2024-08-01','2024-08-12','2024-08-25']; ast=vec(n+';',[J(d)+.3 for d in N]); ea=vec('399',[J(d)+.3 for d in N]); s0=vec(n+';',[J(d) for d in R])
    for i,d in enumerate(N):
        a0,d0=sky(ast[i,:3]-ea[i,:3]); L=[]
        for r,s in zip(R,s0):
            dt=J(d)+.3-J(r)
            if dt<=0: continue
            o=[]
            for b in (.003,.01,.03,.1):
                x0,_=prop(s[:3],s[3:],K,dt); x,_=prop(s[:3],s[3:],K*(1-b),dt); a,dd=sky(x-x0+ast[i,:3]-ea[i,:3]); u=(a-a0)*np.cos(d0)*206265; w=(dd-d0)*206265; o.append('%3.0f/%4.1f"'%(np.degrees(np.arctan2(u,w))%360,np.hypot(u,w)))
            L.append(r[5:]+': '+' '.join(o))
        print(d,'| '.join(L))
