"""one number q per group of asteroids, passages with a disc under 30 mas only, constant along the scan free; errors from the spread between asteroids (sandwich)"""
from curve import *
import curve
X=load(); curve.X=X
def pre(dcol=None,TH=30.):
    P=[]
    for z in Z:
        n,D,f2,G,a=int(z[0]),z[13],z[10],z[11],z[12]
        if not (D<1000 and a<5.6): continue
        r=X[n]; r=r[(r[:,16]>0)]; r=r[D*r[:,4]<TH]
        if len(r)<12: continue
        s=np.sqrt(var(r,nm(D),D)*max(f2,1)); A=r[:,8:14]/s[:,None]; q,_=np.linalg.qr(A/np.sqrt((A**2).sum(0))); y=r[:,7]/s; B=np.c_[r[:,14],np.ones(len(r))]/s[:,None]; y=y-q@(q.T@y); B=B-q@(q.T@B); k=abs(y)<4.5; B,y=B[k],y[k]
        P.append((n,D,G,a,z[15],np.degrees(r[:,5]).mean(),(D*r[:,4]).mean(),B.T@B,B.T@y))
    return P
def q(P,sel,D=None):
    """q with diameters D (default table)"""
    N=np.zeros((2,2)); Y=np.zeros(2); L=[]
    for p,g in zip(P,sel):
        if not g: continue
        d=p[1] if D is None else D[p[0]]; m=np.array([d,1.]); n=p[7]*np.outer(m,m); y=p[8]*m; e=1/(1+(.15**2)*n[0,0]*0.7); N+=n*e; Y+=y*e; L.append((n*e,y*e))
    if len(L)<8: return np.nan,np.nan,len(L)
    C=np.linalg.inv(N); x=C@Y; U=np.array([y-n@x for n,y in L]); V=C@(U.T@U)@C; return x[0],np.sqrt(V[0,0]),len(L)
if __name__=='__main__':
    P=pre(); D=np.array([p[1] for p in P]); G=np.array([p[2] for p in P]); a=np.array([p[3] for p in P]); al=np.array([p[4] for p in P]); ph=np.array([p[5] for p in P]); th=np.array([p[6] for p in P]); tx=np.array([S0[p[0]][6] or '?' for p in P]); f=lambda w:'%.3f+-%.3f (%d)'%q(P,w)
    print('all',f(D>0)); print('type',' | '.join(t+' '+f(tx==t) for t in ('C','Ch','B','P','D','X','M','E','S','K','L','V','A','?')))
    print('albedo',' | '.join('%.2f-%.2f '%(x,y)+f((al>=x)&(al<y)) for x,y in ((0,.035),(.035,.045),(.045,.055),(.055,.07),(.07,.1),(.1,.15),(.15,.2),(.2,.25),(.25,.5))))
    print('D',' | '.join('%d-%d '%(x,y)+f((D>=x)&(D<y)) for x,y in ((12,14),(14,16),(16,20),(20,25),(25,32),(32,40),(40,60),(60,100))))
    print('disc',' | '.join('%d-%d '%(x,y)+f((th>=x)&(th<y)) for x,y in ((2,6),(6,8),(8,10),(10,13),(13,17),(17,22),(22,30))))
    print('zone',' | '.join('%.2f-%.2f '%(x,y)+f((a>=x)&(a<y)) for x,y in ((1.8,2.5),(2.5,2.82),(2.82,3.3),(3.3,4.2),(4.9,5.5))))
    print('phase',' | '.join('%d-%d '%(x,y)+f((ph>=x)&(ph<y)) for x,y in ((8,14),(14,16),(16,18),(18,20),(20,23),(23,28))))
    print('G',' | '.join('%d-%d '%(x,y)+f((G>=x)&(G<y)) for x,y in ((9,14),(14,15),(15,16),(16,17),(17,18),(18,20))))
