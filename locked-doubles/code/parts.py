"""parts.py PART OF: swing of the best ellipsoid (same volume, same inertia axes) and the rest, for every model"""
import sys; sys.argv=[sys.argv[0]]+sys.argv[1:]; from build import *; from numpy.linalg import eigh
def moments(q):
    v,f=q; a,b,c=v[f[:,0]],v[f[:,1]],v[f[:,2]]; w=(a*np.cross(b,c)).sum(1)/6; s=np.sign(w.sum()); w=w*s; V=w.sum(); cm=((a+b+c)/4*w[:,None]).sum(0)/V; a,b,c=a-cm,b-cm,c-cm; w=(a*np.cross(b,c)).sum(1)/6*s
    P=[a,b,c]; C=np.zeros((3,3)); S=a+b+c
    for p in P: C+=np.einsum('i,ij,ik->jk',w/20,p,p)
    C+=np.einsum('i,ij,ik->jk',w/20,S,S); return V,cm,C/V
def sphere(n=24):
    v=[];f=[]
    for i in range(n+1):
        for j in range(2*n): th,ph=np.pi*i/n,np.pi*j/n; v.append((np.sin(th)*np.cos(ph),np.sin(th)*np.sin(ph),np.cos(th)))
    for i in range(n):
        for j in range(2*n): a=i*2*n+j; b=i*2*n+(j+1)%(2*n); f+=[(a,a+2*n,b),(b,a+2*n,b+2*n)]
    return np.array(v),np.array(f)
SP=sphere()
def ell(q):
    V,cm,C=moments(q); l,E=eigh(C); ax=np.sqrt(5*l); return (SP[0]*ax)@E.T,SP[1],np.sort(ax)[::-1]/(3*V/4/np.pi)**(1/3)
if __name__=='__main__':
    part=int(sys.argv[1]); M_=pickle.load(open(f'F:/Lopside/mod/{part}.pkl','rb')); inv={(A[a],m):(a,m) for (a,m) in S if a in A}; t0=time.time()
    for u,d in M_.items():
        r=d['r']; SS,EE=r[:,18:21],r[:,21:24]
        for m in d['m']:
            q=facets(H[inv[(u,m['model'])]]); s=m['spin']; M=frame(s['lam'],s['bet']); a=angle(s,r[:,1],r[:,24]); v,f,ax=ell(q); g=shape((v,f)); X=np.zeros((24,len(r))); Y=np.zeros((24,len(r))); v0=q[0]-moments(q)[1]
            for j in range(24): b=a+2*np.pi*j/24; I,x=light(*g,turn(M,b,SS),turn(M,b,EE),.1); X[j]=np.einsum('ni,ni->n',back(M,b,x),r[:,15:18])
            m['ell']=X; m['ax']=ax
    pickle.dump(M_,open(f'F:/Lopside/mod/{part}.pkl','wb'),4); print('DONE',len(M_),'%.0f s'%(time.time()-t0))
