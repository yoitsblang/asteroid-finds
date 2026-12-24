import numpy as np,pickle,glob,sys,json
OR={6905:2.7550,1363:2.6325,3514:3.9956,6364:2.3042,1497:1.6911,1589:6.4967,1626:2.1386,1878:7.9091,2470:5.7397,2786:6.3036,5163:2.1642,699:2.0817,7593:2.2096,901:1.7196,3626:2.5622,3305:6.4223,3221:8.6007}
def get(f):
    L=pickle.load(open('F:/Moons/tess/lc/'+f+'.pkl','rb'))
    if L is None: return None
    t,F,N,B,V=(np.asarray(L[k],float) for k in 'tFNBV'); g=np.isfinite(F*N*B); t,F,N,B,V=(x[g] for x in(t,F,N,B,V)); y=F*10**(.4*(V-np.median(V))); y/=np.median(y); m=1.4826*np.median(abs(y-1)); g=abs(y-1)<5*m; return t[g],y[g],B[g],N[g]
def trend(t,kind):
    x=(t-t.mean())/np.ptp(t)*2; d=np.diff(t); k=d.argmax(); half=(t>t[k]+d[k]/2) if d[k]>.4 else np.zeros(len(t),bool); C=[np.ones_like(t)]
    if kind=='const': return np.c_[tuple(C)]
    if kind=='halves': return np.c_[(~half).astype(float),half.astype(float)] if half.any() else np.c_[tuple(C)]
    if kind=='lin/half': return np.c_[tuple([~half,half,(~half)*x,half*x])].astype(float) if half.any() else np.c_[np.ones_like(t),x]
    if kind=='quad/half': return np.c_[tuple([h*x**p for h in ((~half),half) for p in range(3)])].astype(float) if half.any() else np.c_[tuple(x**p for p in range(3))]
def gls(t,y,A,F):
    Q,_=np.linalg.qr(A); r=y-Q@(Q.T@y); o=[]; 
    for f in F:
        C=np.c_[np.cos(2*np.pi*f*t),np.sin(2*np.pi*f*t)]; C=C-Q@(Q.T@C); x=np.linalg.lstsq(C,r,rcond=None)[0]; o.append((r@r-((r-C@x)**2).sum(),np.hypot(*x)))
    o=np.array(o); return o[:,0]/(r@r),o[:,1]
if __name__=='__main__':
    for f in sys.argv[1:]:
        z=get(f)
        if z is None: print(f,'none'); continue
        t,y,B,N=z; n=int(f.split('_')[0]); P=OR[n]; T=np.ptp(t); print('== %s points %d days %.1f orbit %.4f, wave wanted %.4f d'%(f,len(t),T,P,P/2)); F=np.arange(.25,3,1/(10*T))
        for kind in ('const','halves','lin/half','quad/half'):
            A=trend(t,kind); p,a=gls(t,y,A,F); j=np.argsort(-p); pk=[]
            for i in j:
                if all(abs(F[i]-F[q])*T>1 for q in pk): pk.append(i)
                if len(pk)==4: break
            # rank among independent bins between .25 and 3 / d at 2/P
            b=p[abs(F-2/P)<.5/T].max(); ind=[p[(F>=x)&(F<x+1/T)].max() for x in np.arange(.25,3-1/T,1/T)]; print('  no spin removed, trend %-9s strongest waves (d, amp): %s | at P/2: share %.4f rank %d of %d independent; median bin %.5f'%(kind,' '.join('%.3f(%.4f)'%(1/F[i],a[i]) for i in pk),b,1+sum(q>b for q in ind),len(ind),np.median(ind)))
        A=np.c_[trend(t,'lin/half')]; b=np.log(np.maximum(B-B.min()+50,1)); A2=np.c_[A,b,b*b]; p,a=gls(t,y,A2,F); i=p.argmax(); print('  with sky brightness (log, squared) as regressors: strongest %.3f d amp %.4f'%(1/F[i],a[i])); p,a=gls(t,b,A,F); i=p.argmax(); w=abs(F-2/P)<.5/T; ind=[p[(F>=x)&(F<x+1/T)].max() for x in np.arange(.25,3-1/T,1/T)]; print('  sky itself: strongest %.3f d; at P/2 rank %d of %d'%(1/F[i],1+sum(q>p[w].max() for q in ind),len(ind)))
        # two halves separately
        d=np.diff(t); k=d.argmax(); 
        for nm,m in (('first',t<=t[k]),('second',t>t[k])) if 100<k<len(t)-100 else (('first',t<np.median(t)),('second',t>=np.median(t))):
            tt,yy=t[m],y[m]; A=np.c_[np.ones(m.sum()),tt-tt.mean()]; FF=np.arange(.3,3,.005); p,a=gls(tt,yy,A,FF); i=p.argmax(); q=abs(FF-2/P).argmin(); C=np.c_[A,np.cos(4*np.pi*tt/P),np.sin(4*np.pi*tt/P)]; x=np.linalg.lstsq(C,yy,rcond=None)[0]; print('  %s half (%.1f d): strongest %.3f d amp %.4f; at P/2 amp %.4f phase %.2f'%(nm,np.ptp(tt),1/FF[i],a[i],a[q],np.arctan2(x[3],x[2])/2/np.pi%1))
