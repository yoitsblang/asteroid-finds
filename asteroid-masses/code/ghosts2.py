from model import *; import sys; sys.path.insert(0,'F:/AsteroidPairs/tools'); from orb import kep
G=np.argsort(-PGM0)[:300]; None; S=json.load(open('pert_state.json')); P,V=pl(TR); Y=[]
for k in G:
    s=np.array(S[str(PNUM[k])]); r,v=s[:3]-P[0],s[3:]-V[0]; al=2/np.linalg.norm(r)-v@v/GMP[0]; T=2*np.pi*np.sqrt((1/al)**3/GMP[0]); r,v=r.copy(),v.copy(); kep(r,v,GMP[0],T*137/360); Y.append(np.r_[r+P[0],v+V[0]])
Y=np.array(Y); HP=np.load('pert_eph2.npy'); k0=-590; k1=1715; n=len(Y); H=np.zeros((k1-k0+1,9,n)); P=np.zeros((11,3)); W=np.zeros((11,3)); PXa=np.zeros((3,HP.shape[2])); gm=PGM0*KM
@nb.njit(cache=True,fastmath=True)
def gg(X,V,PX,gm,Pp,Pv,gp,out):
    for i in range(len(X)):
        a0=a1=a2=0.; x0,x1,x2=X[i]
        for j in range(11): d0=Pp[j,0]-x0; d1=Pp[j,1]-x1; d2=Pp[j,2]-x2; r=d0*d0+d1*d1+d2*d2; q=gp[j]/(r*np.sqrt(r)); a0+=q*d0; a1+=q*d1; a2+=q*d2
        for j in range(PX.shape[1]): d0=PX[0,j]-x0; d1=PX[1,j]-x1; d2=PX[2,j]-x2; r=d0*d0+d1*d1+d2*d2+1e-20; q=gm[j]/(r*np.sqrt(r)); a0+=q*d0; a1+=q*d1; a2+=q*d2
        out[i,0]=a0; out[i,1]=a1; out[i,2]=a2
for sg in (1,-1):
    X,V=Y[:,:3].copy(),Y[:,3:].copy(); h=sg*HS
    for k in range(0,(k1-1 if sg>0 else -k0)+1):
        t=TR+k*h; KX=np.zeros((12,n,3)); KV=np.zeros((12,n,3))
        for s in range(12):
            x=X+h*np.tensordot(RA[s,:s],KX[:s],1) if s else X.copy(); v=V+h*np.tensordot(RA[s,:s],KV[:s],1) if s else V.copy(); tt=t+RC[s]*h; planets(tt,CC,INIT,LEN,DEG,P,W); pertpos(min(max(tt,HK0+1e-9),HK0+(len(HP)-1)*HS-1e-9),HP,PXa); gg(x,v,PXa,gm,P,W,GMP,KV[s]); KX[s]=v
        H[sg*k-k0,:3]=X.T; H[sg*k-k0,3:6]=V.T; H[sg*k-k0,6:]=KV[0].T; X=X+h*np.tensordot(RB,KX,1); V=V+h*np.tensordot(RB,KV,1)
H[-1]=H[-2]; np.save('ghost_eph2.npy',H); print('ghosts done',H.shape)
