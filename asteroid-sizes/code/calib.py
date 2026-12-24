from noise import *
from scipy.optimize import minimize
L=np.load('S.npy'); n,S,sS,Q,sQ,Se,see,So,soo,k,f2,G,a,D,dD,al,ph,co=L.T; X=load(); mk=np.array([np.median(X[int(i)][:,4]) for i in n]); th=D*mk; tx=np.array([S0[int(i)][6] if S0[int(i)][6] else '?' for i in n]); b=np.isfinite(D)&(D<1200)&(a<5.6)&(D>=20)
h=lambda th,w:1/(1+(th/w)**2); sg=np.sqrt(sS**2*np.maximum(f2,1))
def nll(p,w): q=p[0]*h(th[w],p[1]); v=(sg[w]/D[w])**2+(p[2]*q)**2; r=(S/D)[w]-q; z=r*r/v; return (np.log(v)+np.where(z<9,z,9+2*(np.sqrt(np.maximum(z,9))-3)*3)).sum()
fit=lambda w:minimize(nll,[.82,100.,.12],args=(w,),method='Nelder-Mead',options=dict(xatol=1e-4,fatol=1e-3,maxiter=900)).x
def boot(w,B=60,rng=np.random.default_rng(1)): i=np.nonzero(w)[0]; return np.std([fit(rng.choice(i,len(i))) for _ in range(B)],0)
ev=b&(n%2==0); od=b&(n%2==1); pe,po=fit(ev),fit(od); pa=fit(b); e=boot(b); print('even: q0 %.3f w %.0f mas extra scatter %.1f%%'%(pe[0],pe[1],100*pe[2]),'| odd: %.3f %.0f %.1f%%'%(po[0],po[1],100*po[2]),'| all: %.3f +- %.3f, %.0f +- %.0f, %.1f +- %.1f%%'%(pa[0],e[0],pa[1],e[1],100*pa[2],100*e[2]))
def size(p):
    A=S/p[0]; u=np.clip(abs(2*A*mk/p[1]),0,.98); DG=2*A/(1+np.sqrt(1-u**2)); t=np.clip(abs(DG)*mk/p[1],0,.8)
    return DG,sg/p[0]*(1+t**2)**2/(1-t**2)
if __name__=='__main__':
    DG,sD=size(pe); w=od; r=np.log(np.clip(DG,1,None)/D); tot=np.hypot(sD/D,pe[2]); print('odd ones with the even calibration: median D_G/D %.3f, 16-84%%: %.2f to %.2f; within 25%%: %.0f%%'%(np.median((DG/D)[w]),*np.percentile((DG/D)[w],[16,84]),100*(abs(DG/D-1)<.25)[w].mean())); good=w&(DG>0)&(sD/D<.12); print('  those measured to better than 12%% (%d): 16-84%%: %.2f to %.2f'%(good.sum(),*np.percentile((DG/D)[good],[16,84])))
    DG,sD=size(pa); tot=np.hypot(sD/D,pa[2]); W=lambda x,s:((x/s**2).sum()/(1/s**2).sum(),1/np.sqrt((1/s**2).sum())); print('by size, corrected D_G/D:',' | '.join('%d-%d: %.3f +- %.3f (%d)'%(lo,hi,*W((DG/D)[w],tot[w]),w.sum()) for lo,hi in ((20,25),(25,30),(30,40),(40,60),(60,90),(90,130),(130,200),(200,1000)) for w in [b&(D>=lo)&(D<hi)]))
    print('by type:',' | '.join('%s %.3f +- %.3f (%d)'%(t,*W((DG/D)[w],tot[w]),w.sum()) for t in ('C','Ch','B','P','D','X','M','S','L','K','A','E','V') for w in [b&(tx==t)] if w.sum()>6)); print('by zone:',' | '.join('%.1f-%.1f %.3f +- %.3f (%d)'%(x,y,*W((DG/D)[w],tot[w]),w.sum()) for x,y in ((1.8,2.5),(2.5,2.82),(2.82,3.3),(3.3,4.1),(4.9,5.6)) for w in [b&(a>x)&(a<y)]))
    np.save('DG.npy',np.c_[n,DG,sD,D,dD,al,G,a,th,k,f2]); o=b&(abs(DG/D-1)/np.where(DG>D,np.hypot(sD/D,pa[2]*DG/D),tot)>4)&(abs(DG/D-1)>.25); print('doubtful table sizes:',o.sum(),'expected by chance under 1'); 
    for i in sorted(np.nonzero(o)[0],key=lambda i:-abs(np.log(max(DG[i],1)/D[i]))): print('%7d %-4s table %6.1f +- %4.1f albedo %.3f | from light shift %6.1f +- %4.1f | ratio %.2f, even %.0f odd %.0f, G %.1f a %.2f n %d chi2 %.1f, S90 %.1f +- %.1f'%(n[i],tx[i],D[i],dD[i],al[i],DG[i],sD[i],DG[i]/D[i],Se[i]/S[i]*DG[i],So[i]/S[i]*DG[i],G[i],a[i],k[i],f2[i],Q[i],sQ[i]))
