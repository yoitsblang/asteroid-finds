import sys; sys.path.insert(0,'F:/Lopside/referee2'); from binned import load; import numpy as np
W={(9670,35):[(-743.3,-736.8)],(9670,99):[(1049.95,1054.05),(1054.42,1055.45)],(6674,91):[(775.62,778.47),(789.62,793.47)],(1365,70):[(209.95,213.2),(213.75,219.3),(222.3,224.65),(225.9,230.9)],(1365,71):[(236.75,245.85),(249.5,258.6)],(1365,90):[(761.99,764.6),(765.1,773.35)],(1365,91):[(775.4,778.45)],(49938,68):[(155.5,163.9),(169.2,177.4)],(49938,49):[(-359.0,-350.0),(-342.8,-335.7)],(49938,45):[(-470.95,-462.2),(-459.3,-449.5)]}
def clean(n,s,ap=2,deg=2,nh=12,P=None,bin_h=1/3.,clip=4,rel=None,ret=False):
    """reduced mags, free polynomial in time + Fourier fold, clipped"""
    R=load(n,s,ap,bin_h); T=R[:,0]-2460000; k=np.zeros(len(T),bool)
    for a,b in W[(n,s)]: k|=(T>a)&(T<b)
    R=R[k&(R[:,1]>0)]; T=R[:,0]-2460000; m=20.44-2.5*np.log10(R[:,1])-R[:,3]; e=1.0857*R[:,2]/R[:,1]; P=P or {1365:31.4655,49938:25.105,6674:36.565,9670:22.383}[n]; x=(T-T.mean())/np.ptp(T)*2
    if s==91 and n==1365: nh=min(nh,6)
    ph=2*np.pi*(R[:,0]-2460000)*24/P; A=np.column_stack([x**i for i in range(deg+1)]+[f(j*ph) for j in range(1,nh+1) for f in(np.cos,np.sin)]); k=np.ones(len(m),bool); w=1/np.hypot(e,.01)
    for _ in range(15):
        c=np.linalg.lstsq(A[k]*w[k,None],m[k]*w[k],rcond=None)[0]; r=m-A@c; s_=1.4826*np.median(abs(r[k])); k=abs(r)<clip*np.maximum(s_,1.0*e)
    y=m-A[:,:deg+1]@c[:deg+1]; return R[k],y[k],e[k],r[k],(ph[k]/2/np.pi)%1,k.mean(),R,m,A[:,:deg+1]@c[:deg+1],k
if __name__=='__main__':
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig,ax=plt.subplots(5,1,figsize=(17,24))
    for a,(n,s) in zip(ax,W):
        R,y,e,r,p,fr,*_=clean(n,s); t=R[:,0]; cy=np.floor((t-t[0])*24/{1365:31.4655,49938:25.105,6674:36.565,9670:22.383}[n]).astype(int); a.scatter(np.r_[p,p+1],np.r_[y,y],c=np.r_[cy,cy],s=7,cmap='jet'); a.invert_yaxis(); a.grid(alpha=.4); a.set_title(f'{n} s{s} kept {fr:.3f}, rms {r.std():.4f}, err {np.median(e):.4f}, phase angle {R[0,4]:.1f}-{R[-1,4]:.1f}'); a.set_xticks(np.arange(0,2.01,.05)); a.tick_params(labelsize=7); print(n,s,'n',len(y),'kept %.3f'%fr,'rms %.4f'%r.std(),'amp %.3f'%(np.percentile(y,99.5)-np.percentile(y,.5)))
    plt.tight_layout(); plt.savefig('F:/Lopside/referee2/p2.png',dpi=65)
