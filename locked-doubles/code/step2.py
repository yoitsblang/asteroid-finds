"""free offset x,y in the body at the true spin rate against 400 false rates"""
import pickle,glob,numpy as np,sys,time; sys.path.insert(0,'F:/Lopside'); from step1 import phot
OFF=np.r_[0,np.arange(3,203),-np.arange(3,203)]
def prep(d,m,drop=None,kell=.87):
    r=d['r']; R=d['D']/2; mk=r[:,4]; em=m['ell'].mean(0); y=r[:,7]-kell*(m['ell'][0]-em)*R*mk; s=np.sqrt(r[:,2]+r[:,3]+.2**2+(.015*d['D']*mk)**2); C=np.c_[r[:,8:14],np.ones(len(y)),em*R*mk]; B=np.einsum('nij,ni->nj',m['B'],r[:,15:18])*(R*mk)[:,None]
    k=np.ones(len(y),bool) if drop is None else drop; y,s,C,B=y[k],s[k],C[k],B[k]; t=r[k,1]; w=1/s; C=C/np.sqrt((C**2).sum(0))
    for _ in range(6): Q=np.linalg.qr(C*w[:,None])[0]; e=y*w-Q@(Q.T@(y*w)); q=1.4826*np.median(abs(e)); w=1/s/np.sqrt(1+(e/3/max(q,.3))**2)
    f=max(.5,np.sqrt((e**2).sum()/max(5,len(y)-8))); return Q,w/f,e/f,B,t,f
def fit(Q,w,e,B,t,off=OFF):
    T=t.max()-t.min(); ph=2*np.pi*np.outer(off,(t-t.mean())/T); c,s=np.cos(ph),np.sin(ph); X=(B[:,0]*c+B[:,1]*s)*w; Y=(-B[:,0]*s+B[:,1]*c)*w; X=X-(X@Q)@Q.T; Y=Y-(Y@Q)@Q.T
    a,b,cc=(X*X).sum(1),(X*Y).sum(1),(Y*Y).sum(1); p,q=X@e,Y@e; D=a*cc-b*b; x=(cc*p-b*q)/D; y=(a*q-b*p)/D; return x*p+y*q,x,y,np.array([cc[0],-b[0],a[0]])/D[0]
if __name__=='__main__':
    P={}
    for f in glob.glob('F:/Lopside/mod/*.pkl'): P.update(pickle.load(open(f,'rb')))
    L=[]; t0=time.time()
    for u,d in P.items():
        if d['D']<10 or len(d['r'])<30: continue
        b=[]
        for m in d['m']:
            ph=phot(d,m)
            if ph is None: continue
            if np.argmin(ph) in(0,1,23) and np.median(ph)/ph[0]>1.2: b.append((ph[0],np.median(ph)/ph[0],m))
        if not b: continue
        ph,g,m=min(b,key=lambda x:x[0]); q=prep(d,m); c2,x,y,cov=fit(*q[:5]); mo=(m['al'][0]-m['ell'][0]); L.append(dict(u=u,D=d['D'],P=m['spin']['P'],model=m['model'],n=len(q[2]),c2=c2[0],mx=c2[1:].max(),md=np.median(c2[1:]),rank=int((c2[1:]>=c2[0]).sum()),x=x[0],y=y[0],cov=cov,gain=g,ph=ph,f=q[5],ax=m['ax']))
    pickle.dump(L,open('step2.pkl','wb')); print('asteroids',len(L),'%.0f s'%(time.time()-t0)); r=np.array([l['rank'] for l in L]); c=np.array([l['c2'] for l in L]); print('median chi2 gain at the true rate %.2f, at false rates %.2f (2 expected mean, 1.39 median)'%(np.median(c),np.median([l['md'] for l in L]))); print('true rate is the best of 401: %d of %d (chance: %.1f)'%((r==0).sum(),len(L),len(L)/401)); print('rank in top 1%%: %d (chance %.1f); top 10%%: %d (chance %.1f)'%((r<4).sum(),len(L)*4/401,(r<40).sum(),len(L)*40/401))
    L.sort(key=lambda l:l['mx']-l['c2']); print('number D P n | chi2 true, best false | offset % of radius +- | direction')
    for l in L[:25]: print('%6d %5.0f km %8.3f h n %3d | %6.1f %5.1f | %.1f +- %.1f %% (%.2f km) | %4.0f deg | shape %s'%(l['u'],l['D'],l['P'],l['n'],l['c2'],l['mx'],100*np.hypot(l['x'],l['y']),100*np.sqrt((l['cov'][0]+l['cov'][2])/2),np.hypot(l['x'],l['y'])*l['D']/2,np.degrees(np.arctan2(l['y'],l['x'])),np.round(l['ax'],2)))
