"""best of ALL convex bodies (any shape): the light is linear in the surface area facing each way, so non-negative least squares finds the global best"""
import pickle,numpy as np; from scipy.optimize import nnls; from foldmine import folded; from shape3 import dirs
def data(tag,nb=100):
    D=pickle.load(open(f'my_{tag}.pkl','rb')); m,s,n=folded(D['q'],D['y'],nb); s=np.sqrt(np.maximum(s,.6*np.nanmedian(s))**2+.008**2); return (np.arange(nb)+.5)/nb,m,s
GE={'16941_21_1_3':(1.7,.6,6.3),'6916_58_1_1':(-7.5,-7.0,-7.2)}
if __name__=='__main__':
    n=1500; i=np.arange(n)+.5; z=1-2*i/n; ph=np.pi*(1+5**.5)*i; G=np.c_[np.sqrt(1-z*z)*np.cos(ph),np.sqrt(1-z*z)*np.sin(ph),z]
    for tag,g in GE.items():
        q,m,s=data(tag); O,S=dirs(*g); M=[]
        for a in 2*np.pi*q:
            c,si=np.cos(a),np.sin(a); f=lambda V:np.array([c*V[0]+si*V[1],-si*V[0]+c*V[1],V[2]]); mu=np.maximum(G@f(O),0); m0=np.maximum(G@f(S),0); M.append(mu*m0*(.1+1/np.maximum(mu+m0,1e-9)))
        M=np.array(M); W=1/s; A=np.r_[M*W[:,None],50*G.T/1.]; x,r=nnls(A,np.r_[m*W,0,0,0]); fit=M@x; ch=(((m-fit)*W)**2).sum(); k=np.argsort(m)[:6]; print(tag,'best convex body of any shape: chi2 %.0f for 100 bins, worst misses %.0f sigma; lowest light %.2f against %.2f seen; closure %.3f'%(ch,abs((m-fit)*W).max(),fit.min(),np.nanmin(m),np.linalg.norm(G.T@x)/x.sum())); np.save(f'convex_{tag}.npy',fit)
