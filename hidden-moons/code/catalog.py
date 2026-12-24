from circ import *
import csv
from lc import LC
S={};d={};J=json.load(open('johnston.json')); sp={int(r[0]):r for r in list(csv.reader(open('F:/Yark/dr4spin.csv')))[1:]}; GL={int(r['number_mp']) for r in csv.DictReader(open('lit/dr4phys.csv'))}; NAME={}
for q in ('ps1','ps2'): S.update(json.load(open(q+'_strict.json'))); d.update({x['n']:x for x in json.load(open(q+'_cv.json'))})
W=[]
for k,(same,a,b,Ps) in S.items():
    x=d[int(k)]; good=same>=4 and b<.6*a and x['gap']>12 and x['left']<2 and x['P']<150 and x['rel']<1.2
    if good: W.append(int(k))
R={}
for f in sorted(glob.glob('rows/*.npy')):
    X=np.load(f); n=X[:,0].astype(int)
    for k in set(W)&set(np.unique(n).tolist()): R.setdefault(k,X[n==k])
eps=np.radians(23.4392911); M=np.array([[1,0,0],[0,np.cos(eps),-np.sin(eps)],[0,np.sin(eps),np.cos(eps)]]); kk=np.linspace(.01,1,2000); fk=kk**2/(1+kk**2)-kk**3/(1+kk**3); jm=fk.argmax(); out=[]
for k in W:
    r=R[k]; x=d[k]; D=x['D']; Q,y,V,s=base(r,D); t=r[:,1]-r[:,1].mean(); T=np.ptp(t); _,f,n0,rad,er,res=cfit(t,Q,y,V,1/x['P'],np.array(x['pole'])); h=np.array([0,0,1.]) if abs(n0[2])<.9 else np.array([1.,0,0]); u=np.cross(h,n0); u/=np.linalg.norm(u); v=np.cross(n0,u)
    def cost(p):
        n=n0+p[1]*u+p[2]*v; n/=np.linalg.norm(n); a1=np.cross(h,n); a1/=np.linalg.norm(a1); b1=np.cross(n,a1); w=2*np.pi*(f+p[0]*1e-5); c,ss=np.cos(w*t),np.sin(w*t); X=np.c_[V@a1*c+V@b1*ss,V@b1*c-V@a1*ss]; X=X-Q@(Q.T@X); z=np.linalg.lstsq(X,y,rcond=None)[0]; return ((y-X@z)**2).sum()
    st=np.array([.3e-1/T*1e5/3,.03,.03]); c0=cost(np.zeros(3)); H=np.zeros((3,3)); I=np.eye(3)*st
    for i in range(3):
        for j in range(3): H[i,j]=(cost(I[i]+I[j])-cost(I[i]-I[j])-cost(-I[i]+I[j])+cost(-I[i]-I[j]))/(4*st[i]*st[j])
    try: C=np.linalg.inv(H/2)*max(1,x['left']); dP=np.sqrt(abs(C[0,0]))*1e-5/f**2; dp=np.degrees(np.sqrt(abs(C[1,1]+C[2,2])/2))
    except Exception: dP=dp=np.nan
    e=M.T@n0; P=1/f; g=greatest(D,P); a=g/.0898; q=rad/a; k1=k2=np.nan
    if q<fk[jm]: k1=float(kk[:jm][abs(fk[:jm]-q).argmin()]); k2=float(kk[jm:][abs(fk[jm:]-q).argmin()])
    spin=None; src=''
    try: spin=float(LC[k]['P']); src='LCDB'
    except Exception: pass
    ds=abs(float(sp[k][1])) if k in sp else None; lock=any(z and abs(1/P-24/z)<1.2/T for z in (spin,ds)); out.append(dict(number=k,known=str(k) in J,gaia_list=k in GL,D=D,G=x['G'],passages=x['N'],jitter=x['jit'],left=x['left'],P=P,dP=dP,R=rad,dR=er*rad,lon=np.degrees(np.arctan2(e[1],e[0]))%360,lat=np.degrees(np.arcsin(e[2])),dpole=dp,gap=x['gap'],same=S[str(k)][0],hid0=S[str(k)][1],hid1=S[str(k)][2],a=a,k1=k1,k2=k2,spin=spin,dr4spin=ds,lock=lock,a_au=float(r[0,18])))
out.sort(key=lambda z:-z['gap']); json.dump(out,open('catalog.json','w'),default=float); new=[z for z in out if not z['known']]; print(len(out),'orbits;',len(new),'not in the list of doubles;',sum(z['lock'] for z in new),'locked or one body;',sum(z['gaia_list'] for z in new),'also in the Gaia list')
for z in out: print('%6d%s%s D %.1f G %.1f P %.5f+-%.5f R %.2f+-%.2f pole %.0f %+.0f +-%.0f gap %.0f jit %.1f->%.2f a %.0f k %.2f/%.2f spin %s/%s %s'%(z['number'],'*' if z['known'] else ' ','g' if z['gaia_list'] else ' ',z['D'],z['G'],z['P'],z['dP'],z['R'],z['dR'],z['lon'],z['lat'],z['dpole'],z['gap'],z['jitter'],z['left'],z['a'],z['k1'],z['k2'],z['spin'],None if z['dr4spin'] is None else round(z['dr4spin'],4),'LOCKED' if z['lock'] else ''))
