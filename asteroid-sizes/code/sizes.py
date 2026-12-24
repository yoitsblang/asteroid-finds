"""S (km) and S90 of every asteroid with the measured noise; saves S.npy: n, S, err, S90, err90, even, err, odd, err, passages, chi2 per freedom, G, a, D table, D error, albedo, mean phase deg, corr"""
from noise import *
def nm(D): return (1.18,.43,.0249,.196) if D<30 else (1.12,.24,.0243,.156) if D<60 else (1.48,1.06,.0107,.335)
def lsq(A,y): c=np.sqrt((A**2).sum(0))+1e-300; U,V,W=np.linalg.svd(A/c,full_matrices=False); return (W.T@((U.T@y)/V))/c,(W.T/V)@(W.T/V).T/c/c[:,None]
def one(r,D,p=None):
    s=np.sqrt(var(r,p or nm(D),D)); w=r[:,16]>0
    for it in range(4):
        x,C=lsq(r[w,8:16]/s[w,None],r[w,7]/s[w]); e=(r[:,7]-r[:,8:16]@x)/s; w2=abs(e)<4.5
        if (w2==w).all() or w2.sum()<14: break
        w=w2
    f2=(e[w]**2).sum()/max(1,w.sum()-8); hv=[]; j0=np.nonzero(w)[0]
    for k in (0,1):
        j=j0[k::2]
        if len(j)<9: hv+=[np.nan,np.nan]; continue
        y,Cy=lsq(r[j,8:15]/s[j,None],r[j,7]/s[j]); hv+=[y[6],np.sqrt(Cy[6,6])]
    un=1/np.sqrt((r[w,14]**2/s[w]**2).sum()); return [x[6],np.sqrt(C[6,6]),x[7],np.sqrt(C[7,7]),*hv,w.sum(),f2,r[0,17],r[0,18]],np.degrees(r[w,5]).mean(),np.sqrt(max(0,1-(un/np.sqrt(C[6,6]))**2))
if __name__=='__main__':
    X=load(); L=[]
    for n,r in X.items():
        if len(r)<14: continue
        q,ph,co=one(r,D0(n)); v=S0[n]; L.append([n,*q,v[1] or np.nan,abs(v[3] or np.nan) if v[1] else np.nan,v[4] or np.nan,ph,co])
    L=np.array(L,float); np.save('S.npy',L); print(len(L),'asteroids')
    n,S,sS,Q,sQ,Se,see,So,soo,k,f2,G,a,D,dD,al,ph,co=L.T; tx=np.array([S0[int(i)][6] if S0[int(i)][6] else '?' for i in n]); W=lambda x,s:( (x/s**2).sum()/(1/s**2).sum(),1/np.sqrt((1/s**2).sum()))
    b=np.isfinite(D)&(a<4)&(D<1200); print('chi2 per freedom median %.2f'%np.median(f2)); print('control S90/err: mean %+.3f +- %.3f, scatter %.2f'%((Q/sQ)[b].mean(),1/np.sqrt(b.sum()),(Q/sQ)[b].std()),'| weighted S90/D %+.4f +- %.4f'%W((Q/D)[b],(sQ/D)[b]))
    print('S/err over 0: %.1f %% of %d; over 3: %d, over 5: %d, over 10: %d'%(100*(S[b]>0).mean(),b.sum(),(S/sS>3)[b].sum(),(S/sS>5)[b].sum(),(S/sS>10)[b].sum()))
    print('even against odd: (even-odd)/err scatter %.2f mean %+.3f'%(np.nanstd(((Se-So)/np.hypot(see,soo))[b]),np.nanmean(((Se-So)/np.hypot(see,soo))[b])))
    for lo,hi in ((20,25),(25,30),(30,40),(40,60),(60,90),(90,130),(130,200),(200,1200)): w=b&(D>=lo)&(D<hi); q,e=W((S/D)[w],(sS/D)[w]); r=((S/D)[w]-q)/(sS/D)[w]; print('  D %4d-%4d: %4d asteroids, q = S/D weighted %.3f +- %.3f, median %.3f, median error of one %.0f%%, scatter/err %.2f, S90/D %+.3f +- %.3f'%(lo,hi,w.sum(),q,e,np.median((S/D)[w]),100*np.median((sS/D)[w]),r.std(),*W((Q/D)[w],(sQ/D)[w])))
    w=b&(S/sS>4); 
    # power of S with D: fit log-free, S = q D^p / 50^(p-1)
    from scipy.optimize import least_squares
    F=least_squares(lambda x:np.clip((S[b]-x[0]*D[b]*(D[b]/50)**(x[1]-1))/np.hypot(sS[b],.2*x[0]*D[b]),-4,4),[.7,1.]); C=np.linalg.inv(F.jac.T@F.jac); print('S = q D (D/50)^(p-1): q %.3f +- %.3f, power p %.3f +- %.3f'%(F.x[0],np.sqrt(C[0,0]),F.x[1],np.sqrt(C[1,1])))
    print('by surface type:')
    for t in sorted(set(tx[b]),key=lambda t:-(tx[b]==t).sum())[:14]: w=b&(tx==t); print('  %-4s %4d  q %.3f +- %.3f, scatter/err %.2f, albedo %.3f'%(t,w.sum(),*W((S/D)[w],(sS/D)[w]),(((S/D)[w]-W((S/D)[w],(sS/D)[w])[0])/(sS/D)[w]).std(),np.nanmedian(al[w]))) if w.sum()>9 else 0
