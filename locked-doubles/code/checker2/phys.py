import sys; sys.path.insert(0,'F:/Lopside/referee2'); from ren import *; import pickle,numpy as np
D={1365:(10.89,31.465),49938:(10.836,25.105),6674:(11.507,36.565),9670:(12.639,22.383)}
def vol(L,rng):
    X=rng.uniform(-1,1,(600000,3))*np.array([1.,.6,.6]); inn=np.zeros(len(X),bool)
    for C,A,z in L: d=X-C; u=np.stack([np.cos(z)*d[:,0]+np.sin(z)*d[:,1],-np.sin(z)*d[:,0]+np.cos(z)*d[:,1],d[:,2]],1)/A; inn|=(u**2).sum(1)<1
    return inn.mean()*8*.36
for n in (int(v) for v in sys.argv[1:]):
    rng=np.random.default_rng(1); c,x=pickle.load(open(f't11_{n}.pkl','rb')); a1,b1,c1,a2,b2,c2=x[5:11]; e=x[13:21]
    V1=vol([(np.array([-.5,0,0]),np.array([a1,b1,c1]),np.radians(x[11])),(np.array([-.5+e[0],e[1],0]),np.array([e[0],e[2],e[3]]),0.)],rng); V2=vol([(np.array([.5,0,0]),np.array([a2,b2,c2]),np.radians(x[12])),(np.array([.5-e[4],e[5],0]),np.array([e[4],e[6],e[7]]),0.)],rng)
    dm,P=D[n]; P*=3600; rho=3*np.pi/(6.674e-11*P*P)/((V1+V2)*3/4/np.pi); r1,r2=(3*V1/4/np.pi)**(1/3),(3*V2/4/np.pi)**(1/3); s=dm/2/np.sqrt(r1**2+r2**2); print(n,'axis (%.0f,%.0f) P %.4f'%(x[0],x[1],x[2]),'r/d %.3f %.3f ratio %.2f density %.0f'%(r1,r2,min(r1,r2)/max(r1,r2),rho),'| separation %.1f km, diameters %.1f %.1f km'%(s,2*r1*s,2*r2*s))
