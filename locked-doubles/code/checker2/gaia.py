import sys; sys.path.insert(0,'F:/Lopside/referee2'); from obj import *; import glob
for f in sorted(glob.glob('F:/Lopside/wide/*.pkl')):
    for r in pickle.load(open(f,'rb')):
        if r['u'] in(6674,1365,49938): print({k:(np.round(v,3).tolist() if isinstance(v,(np.ndarray,float,np.floating)) else v) for k,v in r.items() if k not in('ph',)})
def centre(x,al=15.,B=None,N=72):
    """mean along the line of centres of (light centre - centre of volume), in units of the radius of the disc with the same mean projected area; + is towards body 2 (at +x)"""
    C,A,R=two(x); V=A.prod(1); Vc=(V[:,None]*C).sum(0)/V.sum(); out=[]; ar=[]
    dirs=[]; 
    for b in np.radians([-60,-40,-20,0,20,40,60]) if B is None else [np.radians(B)]:
        for t in np.linspace(0,2*np.pi,N,endpoint=False): dirs.append((b,t))
    dirs=np.array(dirs); E=np.stack([np.cos(dirs[:,0])*np.cos(dirs[:,1]),np.cos(dirs[:,0])*np.sin(dirs[:,1]),np.sin(dirs[:,0])],1); a=np.radians(al); S=np.stack([np.cos(dirs[:,0])*np.cos(dirs[:,1]+a),np.cos(dirs[:,0])*np.sin(dirs[:,1]+a),np.sin(dirs[:,0])],1)
    f=[flux(C,A,R,E,S,x[4],Q0,np.eye(2)[k]) for k in(0,1)]   # light of each body with the other one still in the way
    full=[]
    for k in (0,1):
        Al=np.zeros(2); Al[k]=1; full.append(flux(C,A,R,E,S,x[4],Q0,Al))
    I=np.array(full); X=(I[0]*C[0,0]+I[1]*C[1,0])/I.sum(0)-Vc[0]; ex=np.array([1,0,0])-E*E[:,:1]; w=1-E[:,0]**2      # projected on the sky; least squares for one body-fixed offset along x
    area=np.array([np.pi*np.sqrt((E[:,0]*np.cos(R[k])+E[:,1]*np.sin(R[k]))**2*(A[k,1]*A[k,2])**2+(-E[:,0]*np.sin(R[k])+E[:,1]*np.cos(R[k]))**2*(A[k,0]*A[k,2])**2+E[:,2]**2*(A[k,0]*A[k,1])**2) for k in(0,1)]).sum(0).mean(); Re=np.sqrt(area/np.pi); return (X*w).sum()/w.sum()/Re,Re,(V.min()/V.max())**(1/3),V
if __name__=='__main__':
    for n in (6674,1365,49938):
        try: o=pickle.load(open(f'F:/Lopside/referee2/obj_{n}.pkl','rb'))['two']
        except Exception as e: print(n,e); continue
        P=CFG[n][0]*3600
        for c,x in sorted(o,key=lambda q:q[0])[:5]:
            z,Re,q,V=centre(x); rho=3*np.pi/(6.674e-11*P*P)/np.abs(V).sum(); print(n,'cost %.0f'%(2*c),'light centre off %.1f %% of radius'%(100*z),'size ratio %.2f'%q,'separation %.2f equal-area radii'%(1/Re),'gap/separation %.2f'%(1-abs(x[5])-abs(x[8])),'Kepler density %.0f'%rho,'half widths b1+b2 %.3f'%(abs(x[6])+abs(x[9])))
