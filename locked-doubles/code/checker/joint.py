"""all data together in the body frame: TESS edge-on + TESS oblique + Gaia magnitudes. best convex body of any shape (global optimum)"""
import sys,json,urllib.parse,urllib.request,pickle,os,numpy as np; sys.path.insert(0,'F:/Lopside/referee'); from ref import *; from scipy.optimize import nnls
def vecs(n,cen,j0,j1):
    f=f'F:/Lopside/referee/tess/v_{n}_{cen[-3:].replace("@","_")}_{j0:.0f}.npy'
    if os.path.exists(f): return np.load(f)
    q={'format':'json','COMMAND':f"'{n};'",'CENTER':f"'{cen}'",'EPHEM_TYPE':'VECTORS','REF_PLANE':"'FRAME'",'START_TIME':f"'JD{j0:.4f}'",'STOP_TIME':f"'JD{j1:.4f}'",'STEP_SIZE':"'1d'",'VEC_TABLE':"'1'",'CSV_FORMAT':'YES','OUT_UNITS':"'AU-D'"}
    R=json.loads(urllib.request.urlopen('https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode(q),timeout=60).read())['result']; b=R[R.index('$$SOE')+5:R.index('$$EOE')].strip().split('\n'); a=np.array([[float(z) for z in (l.split(',')[0:1]+l.split(',')[2:5])] for l in b]); np.save(f,a); return a
def binned(n,sp,t,y,nb):
    """t: asteroid time. returns body-frame S,O, phase, light, error per phase bin after slow drift is removed"""
    j0,j1=t.min()-1,t.max()+2; s,o=vecs(n,'500@10',j0,j1),vecs(n,'500@399',j0,j1); un=lambda V:V/np.linalg.norm(V,axis=1)[:,None]; I=lambda v:un(np.stack([np.interp(t,v[:,0],-un(v[:,1:])[:,k]) for k in range(3)],1)); S,O=I(s)@sp.M,I(o)@sp.M; ph=np.radians(sp.phi0)+2*np.pi*(t-sp.t0)*sp.f; q=(ph/2/np.pi)%1; b=(q*nb).astype(int); base=np.ones(len(t)); K=np.arange(t.min(),t.max()+5,5.); H=np.maximum(0,1-abs(t[:,None]-K)/5)
    for _ in range(8): m=np.array([np.median((y/base)[b==k]) if (b==k).any() else np.nan for k in range(nb)]); r=y/base/m[b]; w=1/np.sqrt(1+((r-1)/.12)**2); x=np.linalg.lstsq(H*(m[b]*w)[:,None],y*w,rcond=1e-6)[0]; base=H@x
    z=y/base; e=np.array([1.4826*np.median(abs(z[b==k]-m[k]))*1.25/np.sqrt((b==k).sum()) if (b==k).sum()>2 else np.nan for k in range(nb)]); g=np.isfinite(m)&np.isfinite(e); e=np.sqrt(np.maximum(e,.6*np.nanmedian(e))**2+.008**2)
    return dict(S=np.array([un(S[b==k].mean(0)[None])[0] for k in range(nb) if g[k]]),O=np.array([un(O[b==k].mean(0)[None])[0] for k in range(nb) if g[k]]),ph=2*np.pi*((np.arange(nb)+.5)/nb)[g],y=m[g],e=e[g],al=None)
def sets(n,model,edge,obl,nb=100,fl=(.025,.03)):
    s=sets0(n,model,edge,obl,nb)
    for d in s[2]: d["e"]=np.sqrt(d["e"]**2*(0 if d["al"] is not None else 1)+(fl[1]*d["y"] if d["al"] is not None else fl[0])**2)
    return s
def sets0(n,model,edge,obl,nb=100):
    txt,h,src=models(n)[model]; sp=Spin(txt); D=[]; c=pickle.load(open(f'F:/Lopside/referee/tess/my_{edge}.pkl','rb')); D.append(binned(n,sp,c['t'],c['y'],nb))
    for f in obl:
        L=pickle.load(open(f'F:/Lopside/tess/lc/{f}.pkl','rb')); y=L['F']*10**(.4*(L['V']-np.nanmedian(L['V']))); g=np.isfinite(y)&(L['B']<np.nanpercentile(L['B'],80)); m=np.median(y[g]); g&=abs(y-m)<.9*m; D.append(binned(n,sp,L['t'][g],y[g]/m,50))
    r=rows(n); g=np.isfinite(r[:,14]); r=r[g]; G=r[:,14]-5*np.log10(r[:,24]*r[:,25]); y=10**(-.4*(G-np.median(G))); D.append(dict(S=r[:,18:21]@sp.M,O=r[:,21:24]@sp.M,ph=sp.phase(r[:,1],r[:,24]),y=y,e=.02*y,al=r[:,5])); return sp,h,D
def rot(V,ph): c,s=np.cos(ph),np.sin(ph); return np.stack([c*V[:,0]+s*V[:,1],-s*V[:,0]+c*V[:,1],V[:,2]],1)
def nice(D,model_fn):
    pass
def convexfit(D,use,n=1200,slope=0.):
    i=np.arange(n)+.5; z=1-2*i/n; p=np.pi*(1+5**.5)*i; G=np.c_[np.sqrt(1-z*z)*np.cos(p),np.sqrt(1-z*z)*np.sin(p),z]; Ms=[]
    for d in D: mu=np.maximum(rot(d['O'],d['ph'])@G.T,0); m0=np.maximum(rot(d['S'],d['ph'])@G.T,0); Ms.append(mu*m0*(.1+1/np.maximum(mu+m0,1e-9)))
    sc=[1.]*len(D); sl=0.; hist=[]
    for it in range(25):
        A=[];b=[]
        for j in use: d=D[j]; f=1/(sc[j]*(np.exp(-sl*(d['al']-.3)) if d['al'] is not None else 1.)); A.append(Ms[j]/(d['e']*f)[:,None]); b.append(d['y']/d['e'])
        x,_=nnls(np.r_[np.concatenate(A),30*G.T],np.r_[np.concatenate(b),0,0,0],maxiter=20000); ch=[]
        for j in range(len(D)):
            d=D[j]; m=Ms[j]@x
            if d['al'] is not None: X=np.c_[m,-m*(d['al']-.3)]; w=1/d['e']; q=np.linalg.lstsq(X*w[:,None],d['y']*w,rcond=None)[0]; sc_=q[0]; sl=np.clip(q[1]/q[0],-3,3); pr=X@q; 
            else: w=1/d['e']; sc_=(m*d['y']*w*w).sum()/(m*m*w*w).sum(); pr=sc_*m
            if j!=use[0]: sc[j]=1/sc_
            else: sc[j]=1.
            ch.append((((d['y']-pr)/d['e'])**2).sum()); d['cx']=pr
        hist.append(sum(ch[j] for j in use))
        if it>5 and abs(hist[-1]-hist[-2])<.05: break
    return ch,x,G
CASES={16941:(None,'16941_21_1_3',['16941_2_1_1']),6916:(None,'6916_58_1_1',['6916_90_1_1'])}
if __name__=='__main__':
    for n,(_,edge,obl) in CASES.items():
        for m in models(n):
            sp,h,D=sets(n,m,edge,obl); N=[len(d['y']) for d in D]; print(n,'pole %.0f %.0f'%(sp.lam,sp.bet),'points edge-on, oblique, Gaia',N)
            for use,nm in (([0],'edge-on TESS alone'),([0,1],'both TESS'),([0,1,2],'all'),([1,2],'without the edge-on curve')): ch,x,G=convexfit(D,use); print('   convex fitted to %-26s chi2 %s | lowest light edge-on: model %.2f seen %.2f'%(nm,' '.join('%.0f'%c for c in ch),D[0]['cx'].min(),D[0]['y'].min()),flush=True)
