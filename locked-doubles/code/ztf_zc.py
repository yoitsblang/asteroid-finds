"""same ZTF points: one convex body (DAMIT) against the pair"""
import sys; a_=sys.argv[1:4]; sys.argv=['x',*a_]; exec(open('F:/Lopside/ztf/z.py',encoding='utf8').read().split("if __name__=='__main__' and")[0])
def conv(da):
    c_,s_=np.cos(ang[ix]+da),np.sin(ang[ix]+da); t_=lambda v:np.c_[c_*v[ix,0]+s_*v[ix,1],-s_*v[ix,0]+c_*v[ix,1],v[ix,2]]; return -2.5*np.log10(L_.light(*g,np.ascontiguousarray(t_(SS)),np.ascontiguousarray(t_(OO)),.1)[0])
def chi(m):
    y=(red[ix]-m)[use]; C=np.c_[D[use],al[ix][use]]; W=1/np.hypot(sg[ix][use],.05)
    for _ in range(15): x=np.linalg.lstsq(C*W[:,None],y*W,rcond=None)[0]; r=y-C@x; W=1/np.hypot(sg[ix][use],.05)/np.sqrt(1+(r/.3)**2)
    return r
E1,U=bright(0.); rc=min((chi(conv(d_)) for d_ in sh_),key=lambda r:np.sum(np.log1p((r/.1)**2))); rp=min((chi(sum(bright(d_))) for d_ in sh_),key=lambda r:np.sum(np.log1p((r/.1)**2))); inn=E1[use]>.1
n=lambda r:(r/np.hypot(sg[ix][use],.05)); print(u,'chi2 one body %.0f, pair %.0f for %d points | left over in the predicted losses (mag, + is too faint): one body'%((n(rc)**2).sum(),(n(rp)**2).sum(),len(rc)),np.round(np.sort(rc[inn])[::-1],2),'pair',np.round(np.sort(rp[inn])[::-1],2)); print('   nights in the losses',sorted({int(q) for q in np.floor(jd[ix][use][inn])}))
np.savez(f'F:/Lopside/ztf/zc_{u}.npz',rc=rc,rp=rp,E=E1[use],jd=jd[ix][use],q=((ang[ix]-sh-np.arctan2(Ot[ix,1],Ot[ix,0]))/2/np.pi%1)[use],sg=sg[ix][use])
