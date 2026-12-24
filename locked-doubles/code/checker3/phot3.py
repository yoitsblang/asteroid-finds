"""own photometry. Background per pixel: straight-line fit in time through that pixel's own values at frames when the asteroid is outside an exclusion radius (both sides), after a per-frame local sky level is removed. Then aperture sum and PSF-free centroid. usage phot.py n s cam ccd [xoff yoff]"""
import sys,numpy as np; from numba import njit
@njit(cache=True,error_model='numpy')
def run(P,ix,s0,x,y,ok,r0,c0,hw,rin,rout,W,radii):
    nf=len(x); L=P.shape[1]; K=2*hw+1; na=len(radii); A=np.full((nf,na),np.nan); NP=np.full((nf,na),np.nan); C=np.full((nf,4),np.nan); T=np.full(nf,np.nan); SK=np.full((nf,2),np.nan); bufa=np.empty(2*W+2); D=np.empty(K*K); R=np.empty(K*K); X=np.empty(K*K); Y=np.empty(K*K); B=np.empty(K*K)
    for f in range(nf):
        if not ok[f]: continue
        cx=int(np.floor(x[f]+.5)); cy=int(np.floor(y[f]+.5)); m=0; bad=False
        for r in range(cy-hw,cy+hw+1):
            for c in range(cx-hw,cx+hw+1):
                if r<r0 or c<c0 or r-r0>=ix.shape[0] or c-c0>=ix.shape[1]: bad=True; break
                p=ix[r-r0,c-c0]
                if p<0: bad=True; break
                q=f-s0[p]
                if q<0 or q>=L: bad=True; break
                # reference frames
                k=0; g=f-1; 
                while g>=max(0,s0[p],f-W):
                    d=(c-x[g])**2+(r-y[g])**2
                    if ok[g] and d>rin*rin and d<rout*rout: bufa[k]=P[p,g-s0[p]]; k+=1
                    g-=1
                k1=k; g=f+1
                while g<min(nf,s0[p]+L,f+W+1):
                    d=(c-x[g])**2+(r-y[g])**2
                    if ok[g] and d>rin*rin and d<rout*rout: bufa[k]=P[p,g-s0[p]]; k+=1
                    g+=1
                k2=k-k1
                if k1<8 and k2<8: bad=True; break
                if k1>=8 and k2>=8: t=.5*(np.median(bufa[:k1])+np.median(bufa[k1:k]))
                else: t=np.median(bufa[:k])
                D[m]=P[p,q]-t; B[m]=t; R[m]=np.sqrt((c-x[f])**2+(r-y[f])**2); X[m]=c-x[f]; Y[m]=r-y[f]; m+=1
            if bad: break
        if bad: continue
        far=D[:m][R[:m]>=4.5]; sk=np.median(far); s=1.4826*np.median(np.abs(far-sk)); SK[f,0]=sk; SK[f,1]=s
        for j in range(na):
            a=0.
            for i in range(m):
                w=radii[j]+.5-R[i]; w=0. if w<0 else 1. if w>1 else w
                a+=w*(D[i]-sk)
            A[f,j]=a
        a=u=v=w2=0.
        for i in range(m):
            if R[i]<=2.6: a+=D[i]-sk; u+=(D[i]-sk)*X[i]; v+=(D[i]-sk)*Y[i]
        C[f,0]=u/a; C[f,1]=v/a; bb=0.
        for i in range(m):
            if R[i]<=2.6: bb=max(bb,B[i])
        C[f,2]=bb
        T[f]=1
    return A,C,SK
def do(n,s,cam,ccd,dx=0,dy=0,rin=5.,rout=60.,radii=(1.,1.5,2.,2.5,3.,3.5),Wd=.6):
    z=np.load(f'F:/Lopside/referee3/px_{n}_{s}_{cam}_{ccd}.npz'); P=z['P'].astype(np.float64); row,col=z['row'],z['col']; r0,c0=row.min(),col.min(); ix=np.full((row.max()-r0+1,col.max()-c0+1),-1,np.int64); ix[row-r0,col-c0]=np.arange(len(row)); x,y=z['x']+dx,z['y']+dy; dt=float(z['dt'])
    A,C,SK=run(P,ix,z['s0'],x,y,z['ok']&z['ins'],r0,c0,5,rin,rout,int(Wd/dt),np.array(radii)); lt=z['delta']*499.004784/86400
    obs,sun=z['obs'],z['sun']; d=np.linalg.norm(obs,axis=1); r=np.linalg.norm(sun,axis=1); al=np.degrees(np.arccos((obs*sun).sum(1)/d/r))
    return dict(t=z['jd']-lt,jd=z['jd'],A=A,C=C,SK=SK,x=x,y=y,V=z['V'],red=5*np.log10(d*r),al=al,E=-obs/d[:,None],S=-sun/r[:,None],dt=dt,radii=radii)
if __name__=='__main__':
    import pickle; a=[int(v) for v in sys.argv[1:5]]; o=do(*a); pickle.dump(o,open('F:/Lopside/referee2/lc_%d_%d.pkl'%(a[0],a[1]),'wb')); k=np.isfinite(o['A'][:,2]); print(a,'good',k.sum(),'of',len(k),'median flux by aperture',np.nanmedian(o['A'],0).round(1),'centroid',np.nanmedian(o['C'][:,:2],0).round(3),'phase',o['al'][k][[0,-1]].round(1))
