import sys; sys.path.insert(0,'F:/Lopside/referee2'); N_=sys.argv[1]; sys.argv=['x',N_,'0']; src=open('F:/Lopside/referee2/t11.py').read().split("B=pickle.load")[0]; src=src.replace("TM=float(sys.argv[2])","TM=0"); exec(src)
best=pickle.load(open(f'F:/Lopside/referee2/t11_{n}.pkl','rb')); out={0:best}; print(n,'no bridge',round(2*best[0]))
def br(h): return lambda x:(np.vstack([sh(x)[0],[[0,0,0]]]),np.vstack([sh(x)[1],[[.5,h,h]]]),np.r_[sh(x)[2],0.])
y=best[1]
for h in (.01,.02,.03,.04,.06,.08,.11):
    c=[least_squares(resid2,np.clip(z,l_+1e-6,h_-1e-6),args=(d,br(h)),bounds=(l_,h_),x_scale=s_,loss='soft_l1',f_scale=3.,max_nfev=25,jac=lambda x,dd,s:fit.num(x,dd,s,s_,l_,h_)) for z in (y,y+rng.normal(size=21)*s_)]; r=min(c,key=lambda q:q.cost); y=r.x; out[h]=(r.cost,r.x); s,rr=report(d,r.x,br(h)); C,A,R=br(h)(r.x); w=np.sqrt(np.sqrt((A[0,1:].prod()*A[1,1:].prod()))); print(n,'bridge half width',h,'= %.2f of lobe half width'%(h/w),'robust %.0f'%rob(d,rr),' '.join(s.split()[3:]),'pen %.1f'%pen(C,A,R),flush=True); pickle.dump(out,open(f'F:/Lopside/referee2/t12_{n}.pkl','wb'))
