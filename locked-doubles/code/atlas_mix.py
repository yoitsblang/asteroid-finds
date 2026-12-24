"""mixing number: 0 = the other picture is right, 1 = two bodies apart are right. Also a placebo: losses moved by a quarter and an eighth of a turn"""
import sys,json,time,os,numpy as np; A=sys.argv[:]; src=open('F:/Lopside/atlas/grade.py',encoding='utf8').read().split("if __name__=='__main__':\n    LST")[0]; sys.argv=['x','90',A[2],A[3]]; exec(src); FF=f'F:/Lopside/atlas/mix{A[3]}_{A[2]}.json'; R=json.load(open(FF)) if os.path.exists(FF) else {}
LST=[o for o in O if o['cls']!='open' or o['known']][int(A[3])::int(A[2])]; T0=time.time()
def mix(y,D,X,nt): # robust line with nuisance; error by resampling nights
    Z=np.c_[X,D]; W=np.ones(len(y))
    for _ in range(30): c=np.linalg.lstsq(Z*W[:,None],y*W,rcond=None)[0]; e=y-Z@c; s=max(.02,1.4826*np.median(abs(e))); W=1/np.sqrt(1+(e/(2*s))**2)
    b=c[-1]; Dx=D*W-(X*W[:,None])@np.linalg.lstsq(X*W[:,None],D*W,rcond=None)[0]; g=Dx*e*W; un,iv=np.unique(nt,return_inverse=True); G=np.bincount(iv,g); return float(b),float(np.sqrt((G**2).sum())/(Dx**2).sum())
for o in LST:
    N=o['u']
    if str(N) in R or time.time()-T0>float(A[1]): continue
    ns=load(N); t,red,X,ok,Y,g=model(ns,N); b=best(ns); La,lo,ph,*_=Y[b]; r=dict(cls=o['cls'],known=bool(o['known'])); nt=np.floor(t[ok])
    for k in('one','touch'): Lk,lk,*_=Y[k]; r[k]=mix((red-Lk-lk)[ok],(La+lo-Lk-lk)[ok],X[ok],nt)
    u,p,rr=ns['OUT'][b]; Rr=ns['Rm'](u[2:4]); sp=ns['sp']; k_,a,el,sh=p; 
    R[str(N)]=r; json.dump(R,open(FF,'w')); print(N,o['cls'],'known' if o['known'] else '','against one %.2f +- %.2f | against touching %.2f +- %.2f'%(*r['one'],*r['touch']),flush=True)
