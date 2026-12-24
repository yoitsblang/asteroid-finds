"""build the convex solid from its facet areas (Minkowski), its spin stability, and the light-centre motion it foretells at the Gaia moments; pair alongside. nothing fitted to positions"""
from gn import *; from scipy.spatial import HalfspaceIntersection,ConvexHull
def thin(x,G,cut=.0015):
    k=x>x.sum()*cut; return x[k],G[k]
def poly(h,G):
    hs=HalfspaceIntersection(np.c_[G,-h],np.zeros(3)); P=hs.intersections; F=hs.dual_facets; ar=np.zeros(len(h)); cen=np.zeros((len(h),3)); inc=[[] for _ in h]
    for v,f in enumerate(F):
        for i in f: inc[i].append(v)
    for i,v in enumerate(inc):
        if len(v)<3: continue
        p=P[v]; c=p.mean(0); u=np.cross(G[i],[1,0,0] if abs(G[i,0])<.8 else [0,1,0]); u/=np.linalg.norm(u); w=np.cross(G[i],u); a=np.arctan2((p-c)@w,(p-c)@u); p=p[np.argsort(a)]; q=np.roll(p,-1,0); t=.5*(np.cross(p-c,q-c)@G[i]); ar[i]=t.sum(); cen[i]=((t[:,None]*(p+q+c)/3).sum(0)/max(t.sum(),1e-15))
    return ar,cen,(ar*h).sum()/3
def build(x,G):
    a=x-0.; 
    for _ in range(200): a=np.maximum(a-(G@np.linalg.solve((G.T*x)@G,G.T@a))*x,1e-9*x.sum())      # exact closure
    def f(h):
        if h.min()<1e-3: return 1e3,np.zeros(len(h))
        A,_,V=poly(h,G); return np.log(a@h)-np.log(V)/3, a/(a@h)-A/(3*V)
    h=np.ones(len(a)); r=minimize(f,h,jac=True,method='L-BFGS-B',bounds=[(.05,20)]*len(h),options=dict(maxiter=3000,maxfun=6000,ftol=1e-13,gtol=1e-9)); h=r.x; A,c,V=poly(h,G); s=(a.sum()/A.sum())**.5; h=h*s; A,c,V=poly(h,G); return a,h,A,c,V
def solid(h,G,A,c,V):
    """centre of mass and second moments by splitting into cones from the origin"""
    from scipy.spatial import HalfspaceIntersection; P=HalfspaceIntersection(np.c_[G,-h],np.zeros(3)).intersections; H=ConvexHull(P); v,f=P,H.simplices; m=P.mean(0); a,b,d=v[f[:,0]]-m,v[f[:,1]]-m,v[f[:,2]]-m; vol=abs(np.einsum('ij,ij->i',a,np.cross(b,d)))/6; Vt=vol.sum(); cm=(vol[:,None]*(a+b+d)/4).sum(0)/Vt; a,b,d=a-cm,b-cm,d-cm; vol2=abs(np.einsum('ij,ij->i',a,np.cross(b,d)))/6; s=a+b+d; T=sum(np.einsum('i,ij,ik->jk',vol2/20,p,p) for p in (a,b,d,s))/Vt; return Vt,cm+m,T,P
def foretell(F,Lx):
    y=(Lx*F_al(F)).sum(1)*F.k*F.w; return y-F.Q@(F.Q.T@y)
def F_al(F): return rot(F.r[:,15:18]@F.sp.M,F.sp.phase(F.r[:,1],F.r[:,24]))
if __name__=='__main__':
    for n,m,tags in ((6916,19667,('TESS3','TESS4')),(6916,19668,('TESS3','TESS4')),(16941,23621,('TESS3','TESS4')),(16941,23622,('TESS3',))):
        txt,sh,src=models(n)[m]; F=Fit(n,txt,sh); ph=F.sp.phase(F.r[:,1],F.r[:,24]); O,S=rot(F.r[:,21:24]@F.sp.M,ph),rot(F.r[:,18:21]@F.sp.M,ph); e2=(F.e**2).sum(); o=F.at()[0]; print('\n%d/%d Gaia positions: measured offset (%.0f,%.0f)%% of R, free fit takes %.1f'%(n,m,100*o[1],100*o[2],o[0]))
        for tg in tags:
            q=np.load(f'gn_{n}_{m}_{tg}.npz'); x,G=thin(q['x'],q['G']); a,h,A,c,V=build(x,G); Vt,cm,T,P=solid(h,G,A,c,V); R=(3*Vt/4/np.pi)**(1/3); w,Ev=np.linalg.eigh(T); ax=np.sqrt(5*w)/R; tilt=np.degrees(np.arccos(min(1,abs(Ev[2,0])))); mu=np.maximum(O@G.T,0); m0=np.maximum(S@G.T,0); W=A*mu*m0*(.1+1/np.maximum(mu+m0,1e-9)); X=((W@c)/W.sum(1)[:,None]-cm)/R; y=foretell(F,X); g=scan(F.B[:,0],F.B[:,1],F.w,F.Q,y,F.tt,np.zeros(1))[0]
            print('  convex (%s): facets %d, area error %.1f %%, size along own axes %.2f %.2f %.2f R, shortest axis %.0f deg off the spin axis | foretold offset (%.0f,%.0f)%% | position chi2 taken away %.1f'%('TESS+Gaia' if tg=='TESS3' else 'with ZTF',len(a),100*abs(A-a).sum()/a.sum(),*ax[::-1],tilt,100*g[1],100*g[2],e2-((F.e-y)**2).sum()),flush=True)
        pf={16941:'pf_16941_23621_b',6916:'pf_6916_19667_b'}[n] if m!=19668 else 'pf_6916_19668_m'
        if m==23622: continue
        for gg,p,ch,_,_ in pickle.load(open(f'F:/Lopside/referee/tess/{pf}.pkl','rb')):
            if gg not in (-1,1.,2.): continue
            k,g_,e1,f1,e_2,f2,sf,t1,t2=p; g_=gg if gg>0 else g_; Ce,Aa,B,C=pair(k,1.,e1,e_2,f1,f2); al=g_*(Aa[0]+Aa[1]); m1=1/(1+k**3); Ce=np.array([-al*(1-m1),al*m1]); cc,s=np.cos(sf),np.sin(sf); Q=np.array([[cc,s,0],[-s,cc,0],[0,0,1.]]); _,X1,Y1,Z1=lcv(O@Q.T,S@Q.T,Ce,Aa,B,C,40,.1); X=np.c_[X1,Y1,Z1]@Q; y=foretell(F,X); g=scan(F.B[:,0],F.B[:,1],F.w,F.Q,y,F.tt,np.zeros(1))[0]; print('  pair g %.2f k %.2f chi2 light %.0f | foretold offset (%.0f,%.0f)%% | position chi2 taken away %.1f'%(g_,k,sum(ch),100*g[1],100*g[2],e2-((F.e-y)**2).sum()),flush=True)
