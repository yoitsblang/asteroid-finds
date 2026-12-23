"""JPL planet positions (DE440s, type 2 Chebyshev) as plain arrays for numba. pos(jd_tdb) -> barycentric ICRF position and velocity in AU, AU/day of Sun, 8 planets (Earth and Moon apart), Pluto."""
import struct,numpy as np,numba as nb
AU=149597870.7; F='F:/Masses/de440s.bsp'; b=open(F,'rb').read(); ND,NI=struct.unpack('<ii',b[8:16]); FWD=struct.unpack('<i',b[76:80])[0]; seg={}; r=FWD; SS=ND+(NI+1)//2
while r:
    o=(r-1)*1024; nx,pv,ns=struct.unpack('<ddd',b[o:o+24]); 
    for k in range(int(ns)): q=o+24+k*SS*8; d=struct.unpack('<dd',b[q:q+16]); i=struct.unpack('<6i',b[q+16:q+40]); seg[i[0],i[1]]=(i,d)
    r=int(nx)
def arr(t,c):
    i,d=seg[t,c]; a=np.frombuffer(b,dtype='<f8',count=i[5]-i[4]+1,offset=(i[4]-1)*8); init,ilen,rs,n=a[-4:]; n,rs=int(n),int(rs); return init,ilen,a[:n*rs].reshape(n,rs)
T1,T2=2448000.5,2461600.5 # 1990 to mid 2027
BOD=[(10,0),(1,0),(2,0),(3,0),(4,0),(5,0),(6,0),(7,0),(8,0),(9,0),(301,3),(399,3)]; C=[]; INIT=[]; LEN=[]; DEG=[]
for t,c in BOD:
    i,l,a=arr(t,c); k0=int(((T1-2451545)*86400-i)//l); k1=int(((T2-2451545)*86400-i)//l)+1; a=a[k0:k1]; nc=(a.shape[1]-2)//3; C.append(a[:,2:].reshape(len(a),3,nc).copy()); INIT.append(i+k0*l); LEN.append(l); DEG.append(nc)
mx=max(c.shape[0] for c in C); mn=max(DEG); CC=np.zeros((len(C),mx,3,mn)); 
for j,c in enumerate(C): CC[j,:c.shape[0],:,:c.shape[2]]=c
INIT=np.array(INIT); LEN=np.array(LEN); DEG=np.array(DEG)
@nb.njit(cache=True)
def cheb(j,t,CC,INIT,LEN,DEG,p,v):
    s=(t-2451545.0)*86400-INIT[j]; k=int(s//LEN[j]); x=2*(s-k*LEN[j])/LEN[j]-1; n=DEG[j]
    for a in range(3):
        b0=b1=0.; T0=1.; T1=x; D0=0.; D1=1.; P=CC[j,k,a,0]+CC[j,k,a,1]*x; Q=CC[j,k,a,1]
        for m in range(2,n): T2=2*x*T1-T0; D2=2*T1+2*x*D1-D0; P+=CC[j,k,a,m]*T2; Q+=CC[j,k,a,m]*D2; T0=T1; T1=T2; D0=D1; D1=D2
        p[a]=P/149597870.7; v[a]=Q*2/LEN[j]*86400/149597870.7
@nb.njit(cache=True)
def planets(t,CC,INIT,LEN,DEG,P,V):
    """0 Sun,1 Mercury,2 Venus,3 Earth,4 Mars,5 Jupiter,6 Saturn,7 Uranus,8 Neptune,9 Pluto,10 Moon"""
    p=np.zeros(3); v=np.zeros(3); e=np.zeros(3); f=np.zeros(3)
    for j in range(10):
        cheb(j,t,CC,INIT,LEN,DEG,p,v); 
        for a in range(3): P[j,a]=p[a]; V[j,a]=v[a]
    cheb(10,t,CC,INIT,LEN,DEG,p,v); cheb(11,t,CC,INIT,LEN,DEG,e,f)
    for a in range(3): P[10,a]=P[3,a]+p[a]; V[10,a]=V[3,a]+v[a]; P[3,a]+=e[a]; V[3,a]+=f[a]
def pl(t): P=np.zeros((11,3)); V=np.zeros((11,3)); planets(t,CC,INIT,LEN,DEG,P,V); return P,V
# GM in km3/s2 from DE440 (Sun..Pluto system, Earth and Moon apart); turned into AU3/day2
import re
G={int(k):float(v.replace('D','E')) for k,v in re.findall(r'BODY(\d+)_GM\s*=\s*\(\s*([-\d.DE+]+)',open('F:/Masses/gm_de440.tpc').read())}
KM=86400**2/AU**3; GMP=np.array([G[10],G[1],G[2],G[399],G[4],G[5],G[6],G[7],G[8],G[9],G[301]])*KM
if __name__=='__main__':
    P,V=pl(2458000.5); print(np.round(P[3],12),V[3],GMP[0],'k^2',0.01720209895**2)
