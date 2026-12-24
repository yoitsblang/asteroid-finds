"""profile: long axes sum fixed to G x separation (G=1 touching). continuation from the free fit in both directions; two poles"""
import sys; sys.path.insert(0,'F:/Lopside/referee2'); from fit import *
d=Data(1365,ztf=False); base=pickle.load(open('F:/Lopside/referee2/t1.pkl','rb'))
def mk(G): 
    def sh(x):
        f,b1,c1,b2,c2,p1,p2=x[5:12]; return np.array([[-.5,0,0],[.5,0,0]]),np.array([[f*G,b1,c1],[(1-f)*G,b2,c2]]),np.radians([p1,p2])
    return sh
lo=[0,-90,31.35,-400,0,.15]+[.01]*4+[-60,-60]; hi=[720,90,31.58,800,.6,.85]+[1.2]*4+[60,60]
import fit; fit.SC=np.array([3,3,.002,3,.1]+[.03]*5+[3,3])
def run2(sh,x0):
    sc=fit.SC; x0=np.clip(x0,np.array(lo)+1e-6,np.array(hi)-1e-6); return least_squares(resid,x0,args=(d,sh),bounds=(lo,hi),x_scale=sc,loss='soft_l1',f_scale=3.,max_nfev=30,jac=lambda x,dd,s:num(x,dd,s,sc,lo,hi))
out={}
for i,(c,x) in enumerate(base):
    a1,b1,c1,a2,b2,c2,p1,p2=x[5:]; y=np.r_[x[:5],a1/(a1+a2),b1,c1,b2,c2,p1*.5,p2*.5]
    for G in (.25,.3,.35,.4,.45,.5,.55,.6,.7,.8,.9,1.):
        r=run2(mk(G),y); r2=run2(mk(G),np.r_[r.x[:5],.5,(r.x[6]+r.x[8])/2,(r.x[7]+r.x[9])/2,(r.x[6]+r.x[8])/2,(r.x[7]+r.x[9])/2,0,0]); r=min(r,r2,key=lambda q:q.cost); y=r.x; s,_=report(d,r.x,mk(G)); out[(i,G)]=(r.cost,r.x); print(i,G,round(2*r.cost),s,r.x.round(3).tolist(),flush=True)
pickle.dump(out,open('F:/Lopside/referee2/t3.pkl','wb'))
