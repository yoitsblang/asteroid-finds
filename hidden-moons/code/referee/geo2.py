import numpy as np,csv,json
GMS=0.01720209895**2; eps=np.radians(23.4392911)
def sv(n):
    for r in csv.DictReader(open('F:/GaiaDR4/data/sso/sso_source.csv',encoding='utf8')):
        try:
            if int(r['number_mp'])==n: return float(r['epoch_state_vector']),np.array([float(x) for x in r['h_state_vector'].strip('()').split(',')])
        except Exception: pass
def kepler(x,v,dt):
    r=np.linalg.norm(x); a=1/(2/r-v@v/GMS); h=np.cross(x,v); ev=np.cross(v,h)/GMS-x/r; e=np.linalg.norm(ev); n=np.sqrt(GMS/a**3); P=ev/e; Q=np.cross(h/np.linalg.norm(h),P); E0=np.arctan2(x@Q/(a*np.sqrt(1-e*e)),x@P/a+e); M=E0-e*np.sin(E0)+n*dt; E=M.copy()
    for _ in range(50): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return a*((np.cos(E)-e)[:,None]*P+np.sqrt(1-e*e)*np.sin(E)[:,None]*Q)
def earth(jd):  # heliocentric Earth, equatorial J2000, low precision (Astronomical Almanac), about 0.01 deg
    d=np.asarray(jd)-2451545.; g=np.radians(357.528+.9856003*d); L=280.460+.9856474*d-(50.29/3600*d/365.25); lam=np.radians(L+1.915*np.sin(g)+.020*np.sin(2*g)); R=1.00014-.01671*np.cos(g)-.00014*np.cos(2*g); s=np.stack([R*np.cos(lam),R*np.sin(lam)*np.cos(eps),R*np.sin(lam)*np.sin(eps)],-1); return -s
def geom(n,jd,frame='eq'):
    t0,s=sv(n); 
    if t0<1e6: t0+=2455197.5
    x,v=s[:3],s[3:6]; M=np.array([[1,0,0],[0,np.cos(eps),-np.sin(eps)],[0,np.sin(eps),np.cos(eps)]])
    if frame=='ecl': x,v=M@x,M@v
    return kepler(x,v,np.asarray(jd)-t0),earth(jd)
if __name__=='__main__':
    d={x['n']:x for x in json.load(open('F:/Moons/ps1_cv.json'))}[2786]; print(sv(2786)); jd=2459600+np.arange(5,42,.25)
    for fr in ('eq','ecl'):
        A,E=geom(2786,jd,fr); D=A-E; ra=np.degrees(np.arctan2(D[:,1],D[:,0]))%360; de=np.degrees(np.arcsin(D[:,2]/np.linalg.norm(D,axis=1))); ph=np.degrees(np.arccos((A*D).sum(1)/np.linalg.norm(A,axis=1)/np.linalg.norm(D,axis=1))); print(fr,'ra/dec',ra[[0,60,-1]].round(2),de[[0,60,-1]].round(2),'phase',ph[[0,20,40,60,100,-1]].round(2),'delta',np.linalg.norm(D,axis=1)[60].round(3),'r',np.linalg.norm(A,axis=1)[60].round(3),'speed arcsec/d',(np.hypot(np.diff(ra)*np.cos(np.radians(de[1:])),np.diff(de))*3600*4)[60].round(1))
