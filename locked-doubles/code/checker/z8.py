"""true best convex body for TESS + Gaia: outer search over two scales and the slope, exact NNLS inside (300 then 1200 normals)"""
from z3 import *
def mats(D,n):
    i=np.arange(n)+.5; z=1-2*i/n; p=np.pi*(1+5**.5)*i; G=np.c_[np.sqrt(1-z*z)*np.cos(p),np.sqrt(1-z*z)*np.sin(p),z]; M=[]
    for d in D: mu=np.maximum(rot(d['O'],d['ph'])@G.T,0); m0=np.maximum(rot(d['S'],d['ph'])@G.T,0); M.append(mu*m0*(.1+1/np.maximum(mu+m0,1e-9)))
    return M,G
def inner(q,D,M,G,full=False):
    f=[np.ones(len(D[0]['y'])),np.full(len(D[1]['y']),np.exp(q[0])),np.exp(q[1]-q[2]*(D[2]['al']-.3))]; A=np.concatenate([(M[j]*(f[j]/D[j]['e'])[:,None]) for j in range(3)]); b=np.concatenate([d['y']/d['e'] for d in D]); x,rn=nnls(np.r_[A,30*G.T],np.r_[b,0,0,0],maxiter=30000)
    if not full: return rn**2
    r=b-A@x; k=np.cumsum([0]+[len(d['y']) for d in D]); return [float((r[k[j]:k[j+1]]**2).sum()) for j in range(3)],x,[(A@x)[k[j]:k[j+1]]*D[j]['e'] for j in range(3)]
if __name__=='__main__':
    n=int(sys.argv[1])
    for m in [int(v) for v in sys.argv[2].split(',')]:
        _,edge,obl=CASES[n]; sp,h,D=sets(n,m,edge,obl); M,G=mats(D,300); t0=time.time(); best=(1e9,None)
        for a in np.arange(-.4,.41,.2):
            for b in np.arange(-.4,.41,.2): best=min(best,(inner((a,b,1.),D,M,G),(a,b,1.)),key=lambda q:q[0])
        r=minimize(inner,best[1],args=(D,M,G),method='Nelder-Mead',options=dict(maxfev=150,initial_simplex=np.array(best[1])+np.r_[[[0,0,0]],np.diag([.1,.1,.4])])); M,G=mats(D,1200); r=minimize(inner,r.x,args=(D,M,G),method='Nelder-Mead',options=dict(maxfev=40,initial_simplex=r.x+np.r_[[[0,0,0]],np.diag([.03,.03,.15])]))
        c,x,pr=inner(r.x,D,M,G,True); rm=[100*np.sqrt(np.mean((d['y']/q-1)**2)) for d,q in zip(D,pr)]; T=(x[:,None,None]*(G[:,:,None]*G[:,None,:])).sum(0)
        print(n,m,'convex TRUE minimum: edge %.0f/%d oblique %.0f/%d Gaia %.0f/%d total %.0f'%(c[0],len(pr[0]),c[1],len(pr[1]),c[2],len(pr[2]),sum(c)),'scales %.2f %.2f slope %.2f'%(np.exp(r.x[0]),np.exp(r.x[1]),r.x[2]),'rms %',np.round(rm,1),'lowest edge-on model %.2f seen %.2f'%(pr[0].min(),D[0]['y'].min()),'facets',(x>1e-6).sum(),'%.0f s'%(time.time()-t0),flush=True); np.savez(f'tc_{n}_{m}.npz',x=x,G=G,q=r.x,pr0=pr[0],y0=D[0]['y'],ph0=D[0]['ph'])
