"""Years behind, from the big comparison: per telescope and year (or star catalogue label). Star map pmbig_14_18. Halves: even and odd asteroids."""
import sys; ARG=sys.argv[1:]; sys.argv=sys.argv[:1]; from dcr import *; import glob
def mp(f): M=np.genfromtxt(f,delimiter=',',names=True); p=np.full((3072,2),np.nan); p[M['hp'].astype(int)]=np.c_[M['a'],M['d']]; return np.where(np.isfinite(p),p,np.nanmean(p,0))
PMB=mp('pmbig_14_18.csv')
def load():
    S={}
    for f in sorted(glob.glob('st3_*.pkl')):
        for k,v in pickle.load(open(f,'rb')).items(): S.setdefault(k,[]).append(v)
    return {k:np.concatenate(v) for k,v in S.items()}
def nightly(v,PM,st):
    m=PM[ang2pix_nest(16,v[:,6],v[:,7])]; ze,zn,z=zen(st,v[:,1],v[:,6],v[:,7]); key=np.unique(v[:,0]*1e5+np.floor(v[:,1]),return_inverse=True)[1]; n=key.max()+1; cnt=np.bincount(key,minlength=n); av=lambda x:np.bincount(key,x,n)/cnt; E=[]
    for c in (0,1): e=v[:,2+c]; q=np.median(e); h=np.percentile(abs(e-q),68)*3.5; E.append(av(np.clip(e,q-h,q+h)))
    return E,[av(m[:,0]),av(m[:,1])],[av(ze),av(zn)],av(v[:,0]).astype(int),av(2000+(v[:,1]-2451545)/365.25)
def years(v,PM,st,B=100):
    E,P,Z,ast,y=nightly(v,PM,st); n=len(ast); u,ai=np.unique(ast,return_inverse=True); O=np.ones(n); N=np.zeros(n); W=[1/np.percentile(abs(e-np.median(e)),68) for e in E]; X=np.r_[np.c_[-P[0],Z[0],O,N]*W[0],np.c_[-P[1],Z[1],N,O]*W[1]]; Y=np.r_[E[0]*W[0],E[1]*W[1]]
    f=lambda w:(lambda A:np.linalg.lstsq(A.T@X,A.T@Y,rcond=None)[0])(X*np.r_[w,w][:,None]); q=f(np.ones(n)); s=np.std([f(np.bincount(rng.integers(0,len(u),len(u)),minlength=len(u))[ai].astype(float)) for _ in range(B)],0); return q,s,n,len(u),y.mean()
if __name__=='__main__':
    S=load(); CAT={0:'2MASS',1:'Gaia1',2:'Gaia2',3:'Gaia3',9:'other'}
    for st in ARG or ('T05','T08','M22','W68','R17','F51','F52','G96','703','I41','V00','D29','X05'):
        if st not in S: continue
        v0=S[st]; y0=2000+(v0[:,1]-2451545)/365.25; out=[]; print(st,flush=True)
        for c in (0,1,2,3,9):
            for a in range(2015,2027):
                g=(y0>=a)&(y0<a+1)&(v0[:,8]==c)
                if g.sum()<500: continue
                q,s,n,na,ym=years(v0[g],PMB,st); out.append((ym,q[0],s[0],c)); print('   %d %-6s nights %6d asteroids %4d: %5.1f +- %.1f years behind; air %+.0f, constant RA %+.0f Dec %+.0f'%(a,CAT[c],n,na,q[0],s[0],q[1],q[2],q[3]),flush=True)
        o=np.array([r for r in out if r[3]==2 or st[0]!='T'])
        if len(o)>2 and st in('T05','T08','M22','W68'): w=1/o[:,2]**2; x=o[:,0]-2020; A=np.c_[x,np.ones(len(x))]; C=np.linalg.inv((A*w[:,None]).T@A); q=C@((A*w[:,None]).T@o[:,1]); k=(w*(o[:,0]-2015.5)*o[:,1]).sum()/(w*(o[:,0]-2015.5)**2).sum(); print('   grows %.2f +- %.2f a year, zero in %.1f, chi2 %.1f/%d; if frozen at 2015.5: %.2f of the expected size, chi2 %.1f'%(q[0],C[0,0]**.5,2020-q[1]/q[0],(w*(o[:,1]-A@q)**2).sum(),len(o)-2,k,(w*(o[:,1]-k*(o[:,0]-2015.5))**2).sum()))
