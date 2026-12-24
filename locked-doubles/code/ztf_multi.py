"""all TESS months + ZTF: one free rounded shape, against the same with covers and shadows, over distance. multi.py N part file file ..   part: comma list of distances, 'one' always"""
import sys,os; N_=int(sys.argv[1]); AS=sys.argv[2]; LCS=sys.argv[3:]; import time,pickle,numpy as np
s2=open('F:/Lopside/tess/two.py',encoding='utf8').read(); sys.argv=['fair.py',str(N_)]; exec(open('F:/Lopside/ztf/fair.py',encoding='utf8').read().split("if __name__=='__main__':\n    SH=")[0]); sys.argv=['two.py','none']; ns={}; exec(s2.split("if __name__=='__main__'")[0],ns)
src=W_[N_]['src']; SH={src:pickle.load(open(f'F:/Lopside/{src}.pkl','rb'))}; RAW=True; z=one(N_,SH); q=.4*np.log(10); jd=z['jd']; TTf=lambda t:(t-2457200)/(jd.max()-2457200); FL=float(os.environ.get('FL','.01')); useZ=os.environ.get('NOZTF') is None
ph0,S,O,ly,w,blk,tt=[],[],[],[],[],[],[]
for i,f in enumerate(LCS):
    d=ns['fold'](f); ok=np.isfinite(d['F']); ok&=np.nan_to_num(d['F'])>.08*np.nanmedian(d['F']); F=d['F'][ok]/np.median(d['F'][ok]); e=np.hypot(d['e'][ok]/np.median(d['F'][ok]),FL); n=ok.sum(); ph0.append(2*np.pi*d['q'][ok]); S.append(np.tile(d['Se'],(n,1))); O.append(np.tile(d['Oe'],(n,1))); ly.append(np.log(F)); w.append(F/e); blk.append(np.full(n,i)); t0_=np.median(d['raw'][0]); t0_+=2457000 if t0_<1e6 else 0; tt.append(np.full(n,TTf(t0_)))
nT=sum(map(len,ph0)); X=np.zeros((nT,len(LCS)))
if LCS: X[np.arange(nT),np.concatenate(blk)]=1
if useZ:
    e2=np.hypot(.65*z['sg'],.025); GR=np.unique(np.c_[z['sea'],z['fid']],axis=0); X2=np.c_[np.array([((z['sea']==a)&(z['fid']==b)).astype(float) for a,b in GR]).T,np.radians(z['al'])]; ph0.append(z['ang']); S.append(z['SS']); O.append(z['OO']); ly.append(-q*z['red']); w.append(1/(q*e2)); blk.append(np.full(len(jd),len(LCS))); tt.append(TTf(jd)); X=np.block([[X,np.zeros((nT,X2.shape[1]))],[np.zeros((len(jd),X.shape[1])),X2]]) if LCS else X2
ph0,S,O,ly,w,blk,tt=map(np.concatenate,(ph0,S,O,ly,w,blk,tt)); G=grid(400)
def C(v,p=None,NN=16,x0=None,it=5):
    ph=ph0+2*np.pi*(v[0]+v[1]*tt); M=mat(S,O,ph,G); y=ly
    if p is not None: k,a,el,sh=p; y=ly-np.log(np.maximum(pts(ph-sh,S,O,k,a,el,NN),1e-9)/np.maximum(pts(ph-sh,S,O,k,1e4,el,NN),1e-9))
    return fit(M,G,y,w,X,it=it,x0=x0)
bad=lambda p: not(.2<p[0]<=1 and .4<p[2]<=1 and p[1]<12) or p[1]<T(p[0],p[2])*.98
T=lambda k,el:(1/(1+k**3))**(1/3)*el**(-2/3)*(1+k); t0=time.time()
def show(t,r): print(t,'all %.0f of %d |'%(r[0],len(ly)),' '.join('%s %.0f/%d'%(('ZTF' if i==len(LCS) else LCS[i].split('_')[1]),(r[3][blk==i]**2).sum(),(blk==i).sum()) for i in np.unique(blk)),'%.0f s'%(time.time()-t0),flush=True)
B1=minimize(lambda v:C(v,it=6)[0],[0,0],method='Nelder-Mead',options=dict(maxfev=30,initial_simplex=[[0,0],[.02,0],[0,.02]])); r1=C(B1.x,it=60); show('ONE free rounded shape',r1)

if os.path.exists(f'F:/Lopside/ztf/j2_{N_}.pkl') and not os.environ.get('SCAN'): old=pickle.load(open(f'F:/Lopside/ztf/j2_{N_}.pkl','rb'))['two'][0]
else:
    q0=min((C(B1.x,np.array([.8,3.6,.75,t]),x0=r1[1]+.02,it=4)[0],t) for t in np.linspace(0,2*np.pi,30,endpoint=False)); old=np.array([0,0,0,0,0,0,q0[1]]); print('start turn %.0f deg'%np.degrees(q0[1]))
out={'one':(B1.x,r1)}
for A in AS.split(','):
    be=(1e9,)
    for k0,el0 in ((.9,.6),(.9,.72)) if A=='touch' or float(A)<3 else ((.9,.72),):
        mk=lambda u:np.array([u[2],T(u[2],u[3])*1.001 if A=='touch' else float(A),u[3],u[4]]); f=lambda u: 1e6 if bad(mk(u)) else C(u[:2],mk(u),x0=r1[1]+.02,it=4)[0]
        u0=np.r_[B1.x,k0,el0,old[6]-old[0]]; st=np.array((.008,.01,-.1,-.08,.05)); r=minimize(f,u0,method='Nelder-Mead',options=dict(maxfev=100,initial_simplex=np.array([u0]+[u0+np.eye(5)[j]*st[j] for j in range(5)]))); p=mk(r.x); r2=C(r.x[:2],p,28,x0=r1[1]+.02,it=60); be=min(be,(r2[0],p,r2,r.x),key=lambda c:c[0])
    p=be[1]; show('distance %5s = %.2f R ratio %.2f long/short %.2f density %.2f |'%(A,p[1],p[0],1/p[2],3*np.pi*p[1]**3/(6.674e-11*(z['sp']['P']*3600)**2)/1000),be[2]); out[A]=be
pickle.dump(dict(out=out,ph0=ph0,ly=ly,w=w,blk=blk,tt=tt,S=S,O=O,X=X,LCS=LCS),open(f'F:/Lopside/ztf/multi_{N_}_{AS.split(",")[0]}.pkl','wb'))
