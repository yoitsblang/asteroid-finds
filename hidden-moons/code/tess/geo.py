"""predict eclipse times and whether they can happen, from the Gaia orbit alone. geo.py: function pred(n, jd0, jd1)"""
import sys; sys.path[:0]=['F:/AsteroidPairs/tess','F:/Moons']
import os; os.chdir('F:/Moons')
from circ import *
import urllib.parse,json
from tessast import get
os.chdir('F:/Moons/tess')
d={}
for q in ('ps1_cv.json','ps2_cv.json'): d.update({x['n']:x for x in json.load(open('F:/Moons/'+q))})
AU=149597870.7; CL=299792.458
def vec(n,cen,j0,j1,step='6h'):
    q={'format':'text','COMMAND':f"'{n};'",'CENTER':f"'{cen}'",'EPHEM_TYPE':'VECTORS','REF_PLANE':"'FRAME'",'START_TIME':f"'JD{j0:.4f}'",'STOP_TIME':f"'JD{j1:.4f}'",'STEP_SIZE':f"'{step}'",'VEC_TABLE':"'1'",'CSV_FORMAT':'YES','OUT_UNITS':"'KM-S'"}
    t=get('https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode(q)).decode(); b=t[t.find('$$SOE')+5:t.find('$$EOE')].strip().split('\n'); return np.array([[float(x) for x in (l.split(',')[0:1]+l.split(',')[2:5])] for l in b])
def rowsof(n):
    for f in sorted(glob.glob('F:/Moons/rows/*.npy')):
        X=np.load(f,mmap_mode='r'); k=np.nonzero(X[:,0]==n)[0]
        if len(k): return np.array(X[k])
def ddir(n):
    """distance asteroid-Gaia per passage from mas per km"""
def orbit(n,P=None):
    r=rowsof(n); x=d.get(n); D=x['D']; Q,y,V,s=base(r,D); dist=206264806.247/r[:,4]; tt=r[:,1]-dist/CL/86400; tm=tt.mean(); t=tt-tm; f0=1/(P or x['P']); drop,f,pole,rad,er,res=cfit(t,Q,y,V,f0,np.array(x['pole'])); h=np.array([0,0,1.]) if abs(pole[2])<.9 else np.array([1.,0,0]); a=np.cross(h,pole); a/=np.linalg.norm(a); b=np.cross(pole,a); w=2*np.pi*f; c,ss=np.cos(w*t),np.sin(w*t); X=np.c_[V@a*c+V@b*ss,V@b*c-V@a*ss]; X=X-Q@(Q.T@X); z,_,_,_=np.linalg.lstsq(X,y,rcond=None); return dict(n=n,D=D,f=f,P=1/f,tm=tm,pole=pole,a=a,b=b,z=z,rad=rad,rows=r,base=(Q,y,V,s),t=t)
def phase0(o):
    """angle of the light centre (in a,b axes) at tm; at time t the angle is this + w t (light centre = z0(a cos+b sin)+z1(b cos - a sin))"""
    return np.arctan2(o['z'][1],o['z'][0])
def pred(o,j0,j1):
    S=vec(o['n'],'500@10',j0,j1); E=vec(o['n'],'500@-95',j0,j1); T=S[:,0]; out=[]
    for nm,W in (('shadow',-S[:,1:]),('line of sight',-E[:,1:])):
        U=W/np.linalg.norm(W,axis=1)[:,None]; lat=np.degrees(np.arcsin(U@o['pole'])); lon=np.unwrap(np.arctan2(U@o['b'],U@o['a'])); lt=np.linalg.norm(E[:,1:],axis=1)/CL/86400
        for side,add in (('moon in front',0),('moon behind',np.pi)):
            ph=phase0(o)+2*np.pi*o['f']*(T-lt-o['tm'])-lon-add; k0,k1=np.ceil(ph.min()/2/np.pi),np.floor(ph.max()/2/np.pi)
            for k in np.arange(k0,k1+1): tt=np.interp(2*np.pi*k,ph,T); out.append((tt,nm,side,np.interp(tt,T,lat)))
    return sorted(out)
if __name__=='__main__':
    n=int(sys.argv[1]); o=orbit(n); g=greatest(o['D'],o['P'])/.0898; print(n,'P %.5f D %.1f distance of the two about %.0f km; touching needs latitude under about %.0f deg'%(o['P'],o['D'],g,np.degrees(np.arcsin(min(1,1.3*o['D']*.5*1.5/g)))),'Gaia from %.1f to %.1f'%(o['rows'][:,1].min(),o['rows'][:,1].max()))
    for x in pred(o,float(sys.argv[2]),float(sys.argv[3])): print('  %.3f %-14s %-14s latitude %+.1f'%x)
