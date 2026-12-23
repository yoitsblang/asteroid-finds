"""Is there more light on one side? asteroid against stars, same frames. usage: wedge.py N PA FROM TO"""
from shape import *
def vec(M,pa): E=np.linalg.solve(M,[1,0]); N=np.linalg.solve(M,[0,1]); t=np.radians(pa); return N/np.hypot(*N)*np.cos(t)+E/np.hypot(*E)*np.sin(t)
def wed(T,M,pa,r0=2.2,r1=6.):
    b=np.median(T[(rr>10)&(rr<18)]); S=T-b; core=S[rr<=2.5].sum(); out=[]
    for k in range(6):
        v=vec(M,pa+60*k); c=(xx*v[0]+yy*v[1])/np.maximum(rr,1e-9); out.append(S[(rr>r0)&(rr<=r1)&(c>np.cos(np.radians(30)))].sum())
    return (out[0]-np.mean(out[1:]))/core,core,np.array(out)/core
def nightset(n,D,pa):
    F=[]
    for x in D:
        f=fetch(x); H,A=fits(open(f,'rb').read()) if f else (None,None)
        if A is None: continue
        a=A-median_filter(gaussian_filter(A,1),61); sd=1.4826*np.median(abs(a-np.median(a))); X,Y,M=pix(H,x['ra'],x['dec']); F.append((a/sd,X,Y,M,x,H))
    if len(F)<3: return None
    x0=F[0][4]; dX=[np.subtract(pix(f[5],x0['ra'],x0['dec'])[:2],(F[0][1],F[0][2])) for f in F]; C=[]
    for f in F:
        u=cen(f[0],f[1],f[2],4); u=cen(f[0],*u); c=cut(f[0],*u); 
        if c is not None and np.hypot(u[0]-f[1],u[1]-f[2])<4: C.append(c)
    if len(C)<3: return None
    T=np.mean(np.sort(C,0)[:-1],0) if len(C)>3 else np.median(C,0); ast=wed(T,F[0][3],pa); st=[]
    g=gaussian_filter(F[0][0],1); pk=(g==maximum_filter(g,9))&(g>2.5)
    for i,j in zip(*np.nonzero(pk)):
        if np.hypot(i-F[0][2],j-F[0][1])<30: continue
        c=[]
        for f,d in zip(F,dX):
            p=(j+d[0],i+d[1])
            if min(p)<R+5 or p[0]>f[0].shape[1]-R-6 or p[1]>f[0].shape[0]-R-6: break
            u=cen(f[0],*p); u=cen(f[0],*u)
            if np.hypot(u[0]-p[0],u[1]-p[1])>2.5: break
            q=cut(f[0],*u)
            if q is None: break
            c.append(q)
        if len(c)<len(F): continue
        s=np.mean(np.sort(c,0)[:-1],0) if len(c)>3 else np.median(c,0); w=wed(s,F[0][3],pa); sm=gaussian_filter(s,1)
        if .5*ast[1]<w[1]<8*ast[1] and sm[(rr>6)&(rr<13)].max()<.35*sm[R,R]: st.append(w[0])
    return ast,np.array(st),T,F[0][3],x0
if __name__=='__main__':
    n=int(sys.argv[1]); pa=float(sys.argv[2]); G=collections.defaultdict(list)
    for x in sorted(images(n),key=lambda x:x['date']):
        if sys.argv[3]<=x['date']<sys.argv[4]: G[x['date'][:10]].append(x)
    for d,D in G.items():
        z=nightset(n,D,pa if pa>=0 else (D[0]['vangle']+180)%360)
        if z is None: print(d,'no use'); continue
        a,s,T,M,x=z; print(d,'V %.1f'%x['vmag'],'core %.0f'%a[1],'wedge %+.3f'%a[0],'| stars',len(s),'mean %+.3f sd %.3f, share of stars above it %.3f'%(s.mean(),1.4826*np.median(abs(s-np.median(s))),(s>=a[0]).mean()),'| all six wedges',a[2].round(2),flush=True)
