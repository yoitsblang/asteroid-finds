"""Directions on the sky for asteroid (elements) at time mjd: away from the Sun, behind on the orbit, motion on the sky. Two-body orbit, low-precision Earth; checked against JPL Horizons."""
import numpy as np
G=0.01720209895; eps=np.radians(23.4392911); RE=np.array([[1,0,0],[0,np.cos(eps),-np.sin(eps)],[0,np.sin(eps),np.cos(eps)]])
def earth(jd):
    n=jd-2451545.0; L=np.radians(280.460+0.9856474*n); g=np.radians(357.528+0.9856003*n); lam=L+np.radians(1.915*np.sin(g)+0.020*np.sin(2*g)); r=1.00014-0.01671*np.cos(g)-0.00014*np.cos(2*g); lam-=np.radians(3.82394e-5*n); return RE@np.array([-r*np.cos(lam),-r*np.sin(lam),0.])
def ast(el,jd):
    """el: epoch(jd),M,w,node,i (deg),e,a"""
    ep,M,w,O,i,e,a=el; M=np.radians(M)+G/a**1.5*(jd-ep); E=M
    for _ in range(40): E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    w,O,i=np.radians([w,O,i]); P=np.array([np.cos(w)*np.cos(O)-np.sin(w)*np.sin(O)*np.cos(i),np.cos(w)*np.sin(O)+np.sin(w)*np.cos(O)*np.cos(i),np.sin(w)*np.sin(i)]); Q=np.array([-np.sin(w)*np.cos(O)-np.cos(w)*np.sin(O)*np.cos(i),-np.sin(w)*np.sin(O)+np.cos(w)*np.cos(O)*np.cos(i),np.cos(w)*np.sin(i)])
    x=a*(np.cos(E)-e)*P+a*np.sqrt(1-e*e)*np.sin(E)*Q; v=G*np.sqrt(a)/(a*(1-e*np.cos(E)))*(-np.sin(E)*P+np.sqrt(1-e*e)*np.cos(E)*Q); return RE@x,RE@v
def pa(D,u):
    """position angle, degrees east of north, of 3-vector u seen along D"""
    d=D/np.linalg.norm(D); e=np.array([-d[1],d[0],0]); e/=np.linalg.norm(e); n=np.cross(d,e); return np.degrees(np.arctan2(u@e,u@n))%360
def epoch(p):
    """MPC packed date"""
    c=lambda x:int(x) if x.isdigit() else ord(x)-55; y=c(p[0])*100+int(p[1:3]); m=c(p[3]); d=c(p[4]); a=(14-m)//12; Y=y+4800-a; Mn=m+12*a-3; return d+(153*Mn+2)//5+365*Y+Y//4-Y//100+Y//400-32045-.5
def directions(rec,mjd,ra=None,dec=None,dist=None):
    """with the observed place (degrees) and distance the direction away from the Sun is exact and the rest good to a few degrees"""
    jd=mjd+2400000.5; el=(epoch(rec[2]),rec[3],rec[4],rec[5],rec[6],rec[7],rec[8]); X,V=ast(el,jd); E=earth(jd); D=X-E
    if ra is not None: a_,b_=np.radians(ra),np.radians(dec); D=np.array([np.cos(b_)*np.cos(a_),np.cos(b_)*np.sin(a_),np.sin(b_)])*(dist or np.linalg.norm(D)); X=E+D
    D2=X+.02*V-earth(jd+.02); r,d=np.linalg.norm(X),np.linalg.norm(D)
    return dict(anti=pa(D,X),behind=pa(D,-V),move=pa(D,D2/np.linalg.norm(D2)-D/d),phase=np.degrees(np.arccos((X@D)/(r*d))),r=r,d=d,ra=np.degrees(np.arctan2(D[1],D[0]))%360,dec=np.degrees(np.arcsin(D[2]/d)))
if __name__=='__main__':
    import json,pickle; R=pickle.load(open('F:/AsteroidPairs/data/orb.pkl','rb')); C=json.load(open('img/pa.json')); ix={}
    for i,q in enumerate(R):
        s=q[0]; ix[s[1:s.index(')')] if s[0]=='(' else s]=i
        if s[0]=='(': ix[s[s.index(')')+1:].strip()]=i
    w=[]
    for k,h in C.items():
        n,m=k.split('|')
        if n not in ix: continue
        o=directions(R[ix[n]],float(m),float(h[3]),float(h[4]),float(h[11])); f=lambda a,b:(a-b+180)%360-180; w.append((f(o['anti'],float(h[13])),f(o['behind'],float(h[14])),o['ra']-float(h[3]),o['dec']-float(h[4]),f(o['move'],np.degrees(np.arctan2(float(h[5]),float(h[6])))),o['phase'])); print('%-10s anti %+.2f behind %+.2f  ra %+.4f dec %+.4f move %+.2f phase %.1f'%(n,*w[-1]))
