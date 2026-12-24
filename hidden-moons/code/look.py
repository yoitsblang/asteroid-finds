from circ import *
import bin as B
K=B.table_known(); R=B.getrows(K)
for n in [int(x) for x in sys.argv[1:]]:
    r=R[n]; k=K[n]; D=k['Deff']; Q,y,V,s=base(r,D); t=r[:,1]; print(n,k['name'],'P',k['P'],'greatest mas %.2f'%(greatest(D,k['P'])*np.median(r[:,4])))
    c=np.r_[0,np.cumsum(np.diff(t)>5)]
    for q in np.unique(c): w=c==q; print('  %.2f'%t[w][0],' '.join('%.2f:%+.2f(%.2f)'%(a-t[w][0],b*e,e) for a,b,e in zip(t[w],y[w],s[w])))
    P=k['P']; T=np.ptp(t); t=t-t.mean(); F=np.arange(1/P-.004,1/P+.004,1/(5*T)); 
    for h in (1,2):
        best=[]
        for f in F:
            C=np.concatenate([np.c_[V*np.cos(2*np.pi*f*j*t)[:,None],V*np.sin(2*np.pi*f*j*t)[:,None]] for j in range(1,h+1)],1); C=C-Q@(Q.T@C); x=np.linalg.lstsq(C,y,rcond=1e-6)[0]; best.append(((y-C@x)**2).sum())
        best=np.array(best); j=best.argmin(); print('  harmonics',h,'chi2',round((y**2).sum()),'->',round(best[j]),'at P',round(1/F[j],5),'free numbers',6*h)
