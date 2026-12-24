"""pair fitted to ZTF alone -> does it foretell the TESS month? against false phases, and against a single ellipsoid fitted the same way"""
import sys; sys.path.insert(0,'F:/Lopside/referee2'); from obj import *
n=int(sys.argv[1]); sec=[int(v) for v in sys.argv[2].split(',')]; P,poles,fl=CFG[n]; Z=Data(n,floor=fl); Z.good=Z.g>=1000
class Sub: pass
def sub(d,k):
    s=Sub(); s.__class__=Data; 
    for a in('t','m','e','al','E','S','g','good'): setattr(s,a,getattr(d,a)[k])
    B=d.B[k]; s.B=B[:,np.abs(B).sum(0)>0]; return s
z=sub(Z,Z.g>=1000); z.good[:]=True; T=sub(Z,np.isin(Z.g,sec)); T.good[:]=True; lo,hi=bounds(P); one=lambda x:(np.zeros((1,3)),np.array([[x[5],x[6],x[7]]]),np.zeros(1))
def shiftcurve(x,sh):
    out=[]
    for u in np.arange(0,360,6):
        y=x.copy(); y[3]+=u; r=T.lin(mags(T,*sh(y),*y[:4],y[4],Q0)); out.append(np.sum(np.where(abs(r)<4,r**2,8*abs(r)-16)))
    return np.array(out)
base=np.sum(np.minimum((T.lin(np.zeros(len(T.t)))),1e9)**2)
for lab,sh,rest,k in (('pair',two,[[.2,.13,.12,.16,.11,.1,0,0],[.2,.1,.1,.15,.08,.1,0,0]],13),('single',one,[[.5,.3,.25],[.5,.2,.4]],8)):
    R=[]
    for l,b in poles[:4]:
        for e in rest:
            r=run(z,sh,scan(z,l,b,P,sh,e),lo[:k],hi[:k],nfev=25); R.append((2*r.cost,r.x))
    R.sort(key=lambda q:q[0]); 
    for c,x in R[:2]:
        s=shiftcurve(x,sh); i=s.argmin(); r,_=T.lin(mags(T,*sh(x),*x[:4],x[4],Q0),True); print(n,lab,'ZTF chi2 %.0f of %d'%(c,len(z.t)),x.round(3).tolist(),'\n    TESS chi2 at true phase %.0f (rms %.3f), flat line %.0f, n %d; best shift %d deg -> %.0f; rank among 60 shifts %d; median of false shifts %.0f'%(s[0],r.std(),base,len(T.t),(i*6+180)%360-180,s[i],(s<s[0]).sum()+1,np.median(s[5:55])),flush=True)
        pp=((T.t-2460000)*24/P)%1; q=np.arange(0,360,1.); f=[]; 
        # predicted centres of drops
        mm=mags(T,*sh(x),*x[:4],x[4],Q0); o=np.argsort(pp); h=[(round(pp[o][j],3),round(mm[o][j]-np.median(mm),2)) for j in np.argsort(-mm[o])[:6]]; print('    predicted faintest bins (phase, mag):',h,' observed faintest:',[(round(pp[j],3),round(T.m[j]-np.median(T.m),2)) for j in np.argsort(-T.m)[:6]],flush=True)
