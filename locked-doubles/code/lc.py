"""light centre and brightness of a shape model. Rotation as DAMIT writes it: r_ecl = Rz(lambda) Ry(90-beta) Rz(phi0 + 2 pi (t-t0)/P) r_body, t = moment at the asteroid (light time taken out)"""
import numpy as np,numba as nb
EPS=np.radians(84381.448/3600); E2Q=np.array([[1,0,0],[0,np.cos(EPS),-np.sin(EPS)],[0,np.sin(EPS),np.cos(EPS)]]); CL=173.1446326846693
def rz(a): c,s=np.cos(a),np.sin(a); return np.array([[c,-s,0],[s,c,0],[0,0,1.]])
def ry(a): c,s=np.cos(a),np.sin(a); return np.array([[c,0,s],[0,1.,0],[-s,0,c]])
def shape(q):
    """vertices, facets -> facet areas, normals, centres relative to the centre of volume, volume-equivalent radius = 1"""
    v,f=q; a,b,c=v[f[:,0]],v[f[:,1]],v[f[:,2]]; cr=np.cross(b-a,c-a)/2; vol=(a*np.cross(b,c)).sum(1)/6; V=vol.sum()
    if V<0: cr=-cr; vol=-vol; V=-V
    cm=((a+b+c)/4*vol[:,None]).sum(0)/V; R=(3*V/4/np.pi)**(1/3); ar=np.linalg.norm(cr,axis=1); k=ar>0; return (ar[k]/R**2),(cr[k]/ar[k][:,None]),(((a+b+c)/3)[k]-cm)/R
@nb.njit(cache=True,fastmath=True)
def light(ar,nr,ce,S,E,c):
    """S,E: directions to Sun and observer in the body frame (N,3). Returns brightness and light centre (N,3) in units of the radius"""
    N=len(S); I=np.zeros(N); X=np.zeros((N,3))
    for i in range(N):
        s0,s1,s2=S[i]; e0,e1,e2=E[i]; t=x=y=z=0.
        for k in range(len(ar)):
            m0=nr[k,0]*s0+nr[k,1]*s1+nr[k,2]*s2
            if m0<=0: continue
            m=nr[k,0]*e0+nr[k,1]*e1+nr[k,2]*e2
            if m<=0: continue
            w=ar[k]*m*m0*(c+1/(m+m0)); t+=w; x+=w*ce[k,0]; y+=w*ce[k,1]; z+=w*ce[k,2]
        I[i]=t
        if t>0: X[i,0]=x/t; X[i,1]=y/t; X[i,2]=z/t
    return I,X
def frame(lam,bet): return E2Q@rz(np.radians(lam))@ry(np.radians(90-bet))      # body axes without spin -> ICRF
def angle(sp,t,dist): return np.radians(sp['phi0'])+2*np.pi*(t-dist/CL-sp['jd0'])/(sp['P']/24)
def turn(M,a,V):
    """ICRF vectors V (N,3) seen in the body frame at angles a"""
    q=V@M; c,s=np.cos(a),np.sin(a); return np.stack([c*q[:,0]+s*q[:,1],-s*q[:,0]+c*q[:,1],q[:,2]],1)
def back(M,a,X):
    c,s=np.cos(a),np.sin(a); return np.stack([c*X[:,0]-s*X[:,1],s*X[:,0]+c*X[:,1],X[:,2]],1)@M.T
if __name__=='__main__':   # check with a ball: Lambert+LS centre must lie towards the Sun; and with an off-centre ball
    n=40; v=[];f=[]
    for i in range(n+1):
        for j in range(2*n): th,ph=np.pi*i/n,np.pi*j/n; v.append((np.sin(th)*np.cos(ph)+5,np.sin(th)*np.sin(ph),np.cos(th)))
    for i in range(n):
        for j in range(2*n): a=i*2*n+j; b=i*2*n+(j+1)%(2*n); c=a+2*n; d=b+2*n; f+=[(a,c,b),(b,c,d)]
    q=shape((np.array(v),np.array(f))); print('area/4pi %.4f'%(q[0].sum()/4/np.pi)); al=np.radians(20); E=np.array([[1.,0,0]]); S=np.array([[np.cos(al),np.sin(al),0]]); print(light(*q,S,E,.1), 'Lambert only', light(*q,S,E,1e6)[1][0,1])
    M=frame(40,30); V=np.random.default_rng(1).normal(size=(5,3)); a=np.arange(5.); print(abs(back(M,a,turn(M,a,V))-V).max()); print('pole',M@[0,0,1], E2Q@[np.cos(.5236)*np.cos(.6981),np.cos(.5236)*np.sin(.6981),np.sin(.5236)])
