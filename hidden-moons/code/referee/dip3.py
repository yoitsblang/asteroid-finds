from dip1 import *
from geo2 import *
import json,time
t0=time.time(); C=json.load(open('dipctl.json')); W={}
for q in ('ps1','ps2'): W.update({x['n']:x for x in json.load(open('F:/Moons/%s_cv.json'%q))})
def app(n,jd0,jd1):
    """apparent periods of the circular Gaia orbit as seen from the Earth and the Sun"""
    x=W[n]; p=np.array(x['pole']); p/=np.linalg.norm(p); jd=2459000+np.linspace(jd0,jd1,60); A,E=geom(n,jd); De=A-E; lt=np.linalg.norm(De,axis=1)*.0057755; h=np.eye(3)[np.argmin(abs(p))]; a=np.cross(p,h); a/=np.linalg.norm(a); b=np.cross(p,a); o=[]
    for V_ in (De,A): U=-V_/np.linalg.norm(V_,axis=1)[:,None]; lon=np.unwrap(np.arctan2(U@b,U@a)); o+=[1/np.polyfit(jd,(jd-lt)/x['P']-lon/2/np.pi,1)[0],np.degrees(np.arcsin(U@p)).mean()]
    return o
# period from the dips alone
R=np.load('dips.npy'); 
def fit2(A,B,sa,sb):
    ka=np.round((A-A[0])/6.32); kb=np.round((B-B[0])/6.32); X=np.zeros((len(A)+len(B),3)); X[:len(A),0]=1; X[len(A):,1]=1; X[:,2]=np.r_[ka,kb]; y=np.r_[A,B]; w=1/np.hypot(np.r_[sa,sb],.01); x,*_=np.linalg.lstsq(X*w[:,None],y*w,rcond=None); cov=np.linalg.inv((X*w[:,None]).T@(X*w[:,None])); r=y-X@x; return x,np.sqrt(np.diag(cov)),r,((r*w)**2).sum(),len(y)-3
T=R[:,0]; S=R[:,1]; A,B=T[[0,2,5]],T[[1,3]]; x,e,r,c,dof=fit2(A,B,S[[0,2,5]],S[[1,3]]); print('period from five dips %.4f +- %.4f, misfits'%(x[2],e[2]),np.round(r,3),'chi2 %.1f for %d'%(c,dof),'offset B-A %.3f d = %.3f of the orbit'%((x[1]-x[0])%x[2],((x[1]-x[0])%x[2])/x[2]))
print('least eccentricity for that offset:',[round(e_,3) for e_ in np.arange(0,.9,.005) if .5-(np.arcsin(e_)+e_*np.sqrt(1-e_*e_))/np.pi<=min(((x[1]-x[0])%x[2])/x[2],1-((x[1]-x[0])%x[2])/x[2])][:1])
# any other period? depth of box means at all covered comb times
v=C['2786_48_1_4']; cov=np.array(v['cov']); D5=np.sort([a for a,_,_ in v['dn']])
def two(D,P,tol):
    ph=D%P; best=0
    for i in range(len(D)):
        g1=np.abs((D-D[i]+P/2)%P-P/2)<tol
        for j in range(len(D)):
            g2=np.abs((D-D[j]+P/2)%P-P/2)<tol; k=(g1|g2).sum(); n1,n2=g1.sum(),(g2&~g1).sum()
            if k>best and n1>1: best=k
    return best
PP=np.arange(1.,13,.002); ok=[P for P in PP if two(D5,P,.03)==5]
def missing(P):  # covered comb times without a dip
    m=0;tot=0
    for a in (D5[0],D5[1]):
        for k in range(-30,31):
            q=a+k*P
            if D5[0]-3<q<cov[-1] and np.abs(cov-q).min()<.015: tot+=1; m+=np.abs(D5-q).min()>.06
    return m,tot
print('periods 1-13 d that put all five on two combs (tolerance .03 d):'); 
grp=np.split(np.array(ok),np.nonzero(np.diff(ok)>.01)[0]+1); print([(round(g.mean(),3),'empty places %d of %d'%missing(g.mean())) for g in grp][:25])
rng=np.random.default_rng(1)
def draw():
    while True:
        d=np.sort(rng.choice(cov,5,replace=False))
        if np.diff(d).min()>.3: return d
N_=60000; hit=0; 
Dm=np.array([draw() for _ in range(N_)])
def hits(Dm,Pa,Pb,tol):  # fixed period window, vectorised over small grid
    h=np.zeros(len(Dm),bool)
    for P in np.arange(Pa,Pb+1e-9,.01):
        df=np.abs((Dm[:,:,None]-Dm[:,None,:]+P/2)%P-P/2)<tol; 
        for i in range(5):
            for j in range(5):
                if i!=j: h|=(df[:,i,:]|df[:,j,:]).all(1)&(df[:,i,:].sum(1)>1)
    return h
h=hits(Dm,6.27,6.34,.03); print('five random dips on two combs with the Gaia period (6.27-6.34, tolerance .03 d): %d of %d'%(h.sum(),N_),'%.0f s'%(time.time()-t0))
h4=0
# every curve: pairs of the five deepest dips at whole numbers of the own orbit, against the orbits of the others
nn=sorted({v['n'] for v in C.values() if v['P']}); own=[];oth=[];Ps={v['n']:v['P'] for v in C.values() if v['P']}
def pairs(D,P,rel=.005,tol=.03):
    k=0
    for i in range(len(D)):
        for j in range(i): q=(D[i]-D[j])/P; m=round(q); k+=(m>=1 and abs(q-m)*P<tol+rel*m*P)
    return k
for f,v in C.items():
    if not v['P'] or v['P']<2.5: continue
    D=np.sort([a for a,s,_ in v['dn'] if s>4]); 
    if len(D)<2: continue
    own.append((pairs(D,v['P']),f,len(D))); oth+=[pairs(D,p) for k,p in Ps.items() if k!=v['n'] and 2.5<p<20]
oth=np.array(oth); print('curves with orbit over 2.5 d and at least two dips over 4 scatters:',len(own),'| pairs at the own period:',sorted(own,reverse=True)[:8],'| with the periods of others: 3 or more pairs %d of %d, 4 or more %d'%((oth>=3).sum(),len(oth),(oth>=4).sum()))
for n,f in ((2500,'2500_42_3_2'),(2786,'2786_48_1_4')):
    v=C[f]; D=np.sort([a for a,s,_ in v['dn']]); a=app(n,min(v['cov']),max(v['cov'])); print(n,'dips',D.round(2),'differences',np.round([D[j]-D[i] for i in range(5) for j in range(i+1,5)],2),'Gaia P %.4f, apparent (Earth) %.4f lat %.1f, (Sun) %.4f lat %.1f'%(W[n]['P'],*a))
print('%.0f s'%(time.time()-t0))
