import io,contextlib,sys
with contextlib.redirect_stdout(io.StringIO()): from alone import *
t0=time.time(); H=2.3055/2; n=6364; z=F[n]; w=z['D']/(2*np.pi*z['a']/z['P']); D=[prep(f) for f in ('6364_46_3_4','6364_46_4_1')]; q=np.arange(0,H,w/8)
def joint(E,H,q): 
    S=0;W=0
    for (t,_,s),e in zip(D,E): a,b=comb(t,e,H,w,q); S=S+a/s; W=W+b/s/s
    return -S/np.sqrt(np.maximum(W,1e-9))
zz=joint([x[1] for x in D],H,q); j=zz.argmax(); nul=np.array([joint([shuf(x[0],x[1]) for x in D],H,q).max() for _ in range(12000)]); print('6364 both cameras %.2f, 12000 shuffles: max %.2f, p = %.1e; normal tail from mean %.2f sd %.2f'%(zz[j],nul.max(),(1+(nul>=zz[j]).sum())/12001,nul.mean(),nul.std()))
PP=np.exp(np.arange(np.log(1.1),np.log(5.),.0015)); Z=np.array([joint([x[1] for x in D],p/2,np.arange(0,p/2,w/5)).max() for p in PP]); o=np.argsort(-Z)[:1]; pk=[]; 
for i in np.argsort(-Z):
    if all(abs(1/PP[i]-1/PP[k])>.5/26 for k in pk): pk.append(i)
    if len(pk)==6: break
print('period free 1.1-5 d, best combs:',[(round(PP[i],4),round(Z[i],1)) for i in pk],'about %d independent periods'%(2*26*(1/1.1-1/5)))
for nm,k0 in (('A',0),('B',1)):
    r=[]
    for lo in np.arange(-.24,.239,.04):
        S=W=0
        for t,e,s in D: x=(t-q[j]+H/2); k=np.floor(x/H); ph=x%H-H/2; i=(ph>=lo)&(ph<lo+.04)&(k%2==k0); S+=(e[i]*s/s**2).sum(); W+=(i.sum())/s**2
        r.append('%+.2f:%+.3f(%.3f)'%(lo+.02,S/W,W**-.5))
    print('6364 fold side',nm,' '.join(r))
# split camera 3 in halves
t,e,s=D[0]; m=np.median(t)
for nm,g in (('first half',t<m),('second half',t>=m)): S,W=comb(t[g],e[g],H,w,q); v=-S/np.sqrt(np.maximum(W,1e-9)); print('camera 3',nm,'at the common phase %.1f sigma, own best %.1f'%(v[j],v.max()))
# 27789 at the claimed phase with milder masks
sys.argv=['x']
for f,Pa in (('27789_87_1_3',2.3954),('27789_54_1_4',2.3953)):
    n,t,y,N,B,L,e,s,h=load(f); z=F[n]; w=z['D']/(2*np.pi*z['a']/z['P']); H=Pa/2
    for nm,g in (('all frames',(abs(e)<8*s)&(N<2.5*np.median(N))),('sky under 5x',(abs(e)<5*s)&(N<2*np.median(N))&(B<5*np.median(B))),('sky under 2x',(abs(e)<5*s)&(N<1.5*np.median(N))&(B<2*np.median(B)))):
        tt,ee=t[g],e[g]; q=np.arange(0,H,w/8); S,W=comb(tt,ee,H,w,q); v=-S/np.sqrt(np.maximum(W,1e-9))/s; j=v.argmax(); r=[]
        for k in np.arange(np.floor(t[0]/H)-1,np.ceil(t[-1]/H)+1):
            i=abs(tt-k*H-q[j])<w/2
            if i.sum()>=6: r.append((k*H+q[j],ee[i].mean(),np.median(ee[i]),np.median(B[abs(t-k*H-q[j])<w/2]),int(k)%2))
        sh=np.array([(lambda a:(-a[0]/np.sqrt(np.maximum(a[1],1e-9))/s).max())(comb(tt,shuf(tt,ee),H,w,q)) for _ in range(1500)]); print(f,nm,'phase %.3f, %.1f sigma, shuffled %.1f+-%.1f, p %.3f |'%(q[j],v[j],sh.mean(),sh.std(),(1+(sh>=v[j]).sum())/1501),' '.join('%.2f%s:%+.2f/%+.2f(sky %.0f)'%(a,'AB'[k],b,c,d) for a,b,c,d,k in r))
print('%.0f s'%(time.time()-t0))
