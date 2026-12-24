"""own prediction of the passages (chain on the circular orbit) and the dip moment, Earth and Sun, at the fixed apparent period"""
from three import *
from geo2 import geom,sv
from ref import load as rl,prep as rp,frame,circ
import time
t0=time.time(); rng=np.random.default_rng(4); PRED={}
curves=['4350_91_1_3','2500_42_3_2','699_44_4_2','699_44_4_3','6364_46_3_4','6364_46_4_1','27789_87_1_3','27789_54_1_4']
rowsall=rl([4350,2500,699,6364,27789]); res=[]
def chain(n,mid):
    r=rowsall[n]; Di,U,Y,V,_=rp(r,'his'); lt=1/(r[:,4]*np.pi/180/3.6e6*1.495978707e8)*.0057755183; tm=r[:,1]-lt; t=tm-tm.mean(); T_=np.ptp(t); q=F[n]; e_=np.radians(23.4392911); M=np.array([[1,0,0],[0,np.cos(e_),-np.sin(e_)],[0,np.sin(e_),np.cos(e_)]]); lo,la=np.radians(q['lon']),np.radians(q['lat']); p=M@np.array([np.cos(la)*np.cos(lo),np.cos(la)*np.sin(lo),np.sin(la)]); f=1/q['P']; sc=max(1,q['left']); cur,_,_,xx,_=circ(U,Y,V,t,f,p); best=cur
    A,E=geom(n,np.array(mid)); De=A-E; l2=np.linalg.norm(De,axis=1)*.0057755183; P_=p; ch=[]
    for i in range(5000):
        f2=f+rng.normal()*.02/T_; p2=P_+rng.normal(size=3)*.05; p2/=np.linalg.norm(p2); c2=circ(U,Y,V,t,f2,p2)[0]
        if np.log(rng.random())<.5*(c2-cur)/sc: cur,f,P_=c2,f2,p2
        if i>500 and i%6==0:
            _,_,_,xx,X=circ(U,Y,V,t,f,P_); xx=xx+np.linalg.cholesky(np.linalg.inv(X.T@X)*sc)@rng.normal(size=2); a,b=frame(P_); o=[]
            for LS in (De,A):
                LS=LS/np.linalg.norm(LS,axis=1)[:,None]; lon=np.arctan2(LS@b,LS@a); th=np.arctan2(xx[1],xx[0])+2*np.pi*f*(np.array(mid)-l2-tm.mean()); d=((th-lon)/np.pi)%1; o+=[-d/2/f,np.degrees(np.arcsin(LS@P_))]  # last passage before mid, in days
            ch.append(np.array(o))
    return np.array(ch),best  # samples x 4 x len(mid)
for f in curves:
    if not os.path.exists('F:/Moons/tess/lc/'+f+'.pkl'): continue
    n,t,y,N,B,L,e,s,h=load(f); z=F[n]; T=np.ptp(t); mid=t.mean()+2459000; off=0.
    ch,_=chain(n,[mid-3,mid,mid+3]); H=z['P']/2
    def cm(x): c=np.angle(np.mean(np.exp(2j*np.pi*x/H)))/2/np.pi*H; d=(x-c+H/2)%H-H/2; return c,np.std(d),d
    si,ssi,dsi=cm(ch[:,0,1]); sh,ssh,_=cm(ch[:,2,1]); 
    dr=[]  # apparent half period from the movement of the last passage between mid-3 and mid+3
    for j in (0,2): c0,c1=cm(ch[:,j,0])[0]+mid-3,cm(ch[:,j,2])[0]+mid+3; k=round((c1-c0)/H); dr.append((c1-c0)/k)
    bad=(N>1.5*np.median(N))|(B>3*np.median(B)); g=~bad&(abs(e)<(5 if n not in(4350,2500) else 9)*s); tt,ee=t[g],e[g]; w=z['D']/(2*np.pi*z['a']/z['P'])
    r=[]
    for nm,c,sg,hp in (('Earth',si,ssi,dr[0]),('Sun',sh,ssh,dr[1])):
        q=np.arange(-hp/2,hp/2,w/8); zz=[]
        for d in q:
            x=((tt+2459000-mid-c-d+hp/2)%hp)-hp/2; i=abs(x)<w/2; zz.append(-ee[i].sum()/s/np.sqrt(max(1,i.sum())))
        zz=np.array(zz); j=zz.argmax(); sc=1.4826*np.median(abs(zz-np.median(zz))); r.append((nm,sg,hp,q[j],zz[j],zz[abs(q).argmin()],sc,q,zz))
    d_sep=((sh-si+H/2)%H)-H/2; dm=[abs(x[3]) for x in r]; m=min(dm); u=np.linspace(0,1,2000)*H; near=np.minimum(abs((u+H/2)%H-H/2),abs((u-d_sep+H/2)%H-H/2)); ch1=(near<=m).mean(); far=np.sort(r[0][8])[::-1]
    res.append((f,m,ch1,H,r)); print('%-13s half orbit seen %.4f/%.4f d | tilt Earth %.1f+-%.1f Sun %.1f+-%.1f | Sun minus Earth passage %+.3f d | '%(f,dr[0],dr[1],ch[:,1,1].mean(),ch[:,1,1].std(),ch[:,3,1].mean(),ch[:,3,1].std(),d_sep)+' ; '.join('%s: prediction error %.3f, dips %+.3f d away (%.1f errors), %.1f sigma there, %.1f at the prediction, typical %.1f'%(x[0],x[1],x[3],abs(x[3])/x[1],x[4],x[5],x[6]) for x in r)+' | chance to be as near as the nearer one %.2f'%ch1,flush=True)
import math
def fisher(p): x=-2*np.log(p).sum(); k=len(p); return math.exp(-x/2)*sum((x/2)**i/math.factorial(i) for i in range(k))
P=np.array([max(r[2],.02) for r in res]); nm=[r[0] for r in res]; print('all',np.round(P,2),'fisher %.4f'%fisher(P)); w=[i for i,x in enumerate(nm) if not x.startswith(('4350','2500'))]; print('new ones only %.3f'%fisher(P[w]),'known two %.3f'%fisher(P[[i for i in range(len(nm)) if i not in w]])); print('%.0f s'%(time.time()-t0))
