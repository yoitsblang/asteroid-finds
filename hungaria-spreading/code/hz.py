"""Orbit program against JPL Horizons: start at Horizons' own position, carry to 1990 and 2026, compare. Turned into a false push (1e-4 AU/Myr) by the along-track difference."""
import sys,os; sys.argv=['x']; import re,time,urllib.request,urllib.parse,numpy as np
import g1b; from g1b import *
from lspk import pl,GMP
T=np.load('combm.npy'); rng=np.random.default_rng(3)
def hz(n,ts):
    q={'format':'text','COMMAND':"'%d;'"%n,'OBJ_DATA':'YES','EPHEM_TYPE':'VECTORS','CENTER':"'@0'",'REF_PLANE':'FRAME','REF_SYSTEM':'ICRF','OUT_UNITS':'AU-D','VEC_TABLE':'2','CSV_FORMAT':'YES','TLIST':"'"+' '.join('%.1f'%(t+2451545) for t in ts)+"'",'TLIST_TYPE':'JD','TIME_TYPE':'TDB'}
    s=urllib.request.urlopen('https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode(q),timeout=60).read().decode(); b=s[s.index('$$SOE')+5:s.index('$$EOE')].strip().splitlines(); a2=re.search(r'A2\s*=\s*([-+.\dEe]+)',s)
    return np.array([[float(x) for x in l.split(',')[2:8]] for l in b]),a2 and a2[1],re.search(r'Small perturbers[^\n]*|SB441[^\n]*',s)
ts=[-2400.,-1200.,0.,1800.,3650.,5400.,7300.,9400.]; t0=5400.; rows=[]
for lo,hi in ((1.88,1.92),(1.92,1.96),(1.96,2.05),(2.35,2.4),(3.0,3.1)):
    w=T[(T[:,1]>=lo)&(T[:,1]<hi)&(T[:,23]>60),0].astype(int)
    for n in rng.choice(w,3,replace=False):
        V,a2,_=hz(int(n),ts); time.sleep(1); out=[]
        for hm in (8.,2.):
            z=Test.__new__(Test); z.n=int(n); z.t0=t0+2451545; i0=ts.index(t0); z.x=V[i0,:3].copy(); z.v=V[i0,3:].copy(); z.A2=0.; z.T=np.array(ts)+2451545; z.rT=np.zeros(0); z.D=3.; z.integrate(GMT,JM,tol=1e-9,hmax=hm); X,_,_=z.at(np.array(ts)+2451545); r=V[:,:3]; v=V[:,3:]; dx=X-r; al=(dx*v).sum(1)/np.linalg.norm(v,axis=1); out.append(al*AU)
        a=T[T[:,0]==n][0,1]; nn=.01720209895/a**1.5
        f=[(-out[0][k]/AU)/(.75*nn*(ts[k]-t0)*abs(ts[k]-t0)*np.sign(ts[k]-t0))*365.25e6*1e4 for k in (0,7)]
        print(n,'a %.3f'%a,'JPL A2',a2,'| km along the path 1993,96,00,05,10,15,20,25: 8-day steps',np.round(out[0],1),'2-day',np.round(out[1],1),'| as push %+.3f %+.3f'%tuple(f),flush=True)
