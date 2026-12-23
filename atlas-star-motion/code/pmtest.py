"""Do a telescope's errors follow the average motion of the stars in each patch of sky, times the years since a fixed date? residual = c * motion * (t - 2015.5) + constant"""
import numpy as np,pickle,sys
M=np.genfromtxt('pmmap.csv',delimiter=',',names=True); pm=np.full((3072,2),np.nan); pm[M['hp'].astype(int)]=np.c_[M['a'],M['d']]
def ang2pix_nest(ns,ra,de):
    z=np.sin(np.radians(de)); ph=np.radians(ra)%(2*np.pi); tt=ph/(np.pi/2); za=abs(z); eq=za<=2/3; f=np.zeros(len(z),int); x=f.copy(); y=f.copy()
    t1=ns*(.5+tt); t2=ns*z*.75; jp=np.floor(t1-t2).astype(int); jm=np.floor(t1+t2).astype(int); fp=jp//ns; fm=jm//ns; fe=np.where(fp==fm,(fp&3)+4,np.where(fp<fm,fp&3,(fm&3)+8)); xe=jm&(ns-1); ye=ns-(jp&(ns-1))-1
    nt=np.minimum(tt.astype(int),3); tp=tt-nt; tm=ns*np.sqrt(3*(1-za)); a=np.minimum((tp*tm).astype(int),ns-1); b=np.minimum(((1-tp)*tm).astype(int),ns-1); fc=np.where(z>=0,nt,nt+8); xc=np.where(z>=0,ns-b-1,a); yc=np.where(z>=0,ns-a-1,b)
    f=np.where(eq,fe,fc); x=np.where(eq,xe,xc); y=np.where(eq,ye,yc); p=np.zeros(len(z),int)
    for i in range(12): p|=((x>>i)&1)<<(2*i)|((y>>i)&1)<<(2*i+1)
    return p+f*ns*ns
if __name__=='__main__':
    # check of the pixel routine: mean motion must be smooth; compare with a direct query later
    S=pickle.load(open('stations2.pkl','rb')); rng=np.random.default_rng(0)
    print('station, nights | declination: slope on motion x years, error, constant | right ascension | declination map only (year fixed effects)')
    for st in sys.argv[1:] or ('T05','T08','M22','W68','F51','F52','G96','I41','703','R17','D29','V00','X05'):
        v=np.array(S[st]); y=2000+(v[:,1]-2451545)/365.25; m=pm[ang2pix_nest(16,v[:,6],v[:,7])]; key=np.unique(v[:,0]*1e5+np.floor(v[:,1]),return_inverse=True)[1]; n=key.max()+1; med=lambda a:np.array([np.median(a[key==i]) for i in range(n)]) if n<4000 else np.bincount(key,a,n)/np.bincount(key,minlength=n)
        E=[med(v[:,k]) for k in(2,3)]; T=med(y)-2015.5; P=[med(m[:,k]) for k in(0,1)]; out=[]
        for c in (1,0):
            e=-0+E[c]; h=np.percentile(abs(e-np.median(e)),68)*4; g=abs(e-np.median(e))<h; X=np.c_[-P[c]*T,np.ones(n)][g]; q=np.linalg.lstsq(X,e[g],rcond=None)[0]; bs=[]
            for _ in range(60): i=rng.integers(0,g.sum(),g.sum()); bs.append(np.linalg.lstsq(X[i],e[g][i],rcond=None)[0])
            out.append('%+.2f +- %.2f, %+5.1f'%(q[0],np.std(bs,0)[0],q[1]))
        c=1; e=E[1]; yr=np.floor(T); h=np.percentile(abs(e-np.median(e)),68)*4; g=abs(e-np.median(e))<h; X=np.c_[-P[1]*T,np.array([yr==k for k in np.unique(yr)]).T.astype(float)][g]; q=np.linalg.lstsq(X,e[g],rcond=None)[0]; bs=[]
        for _ in range(60): i=rng.integers(0,g.sum(),g.sum()); bs.append(np.linalg.lstsq(X[i],e[g][i],rcond=None)[0][0])
        print(st,n,'|',out[0],'|',out[1],'| %+.2f +- %.2f'%(q[0],np.std(bs)))
