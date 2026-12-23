"""Independent witness: mass from Gaia plus all telescopes EXCEPT Rubin (star motion corrected, each telescope's own constant offset and scatter by year from the whole sample). wit.py BIG:SMALL ..."""
import sys; ARG=sys.argv[1:]; from lag3 import *; import fitter,gzip,os,json,time; from fitter import *; sys.argv=['x','0','1']; import weigh as wg
fitter.HE=np.load('pert_eph2.npy'); D=gaia_all(); H=np.load('enc.npz'); HM=dict(zip(H['tn'].tolist(),H['H'])); T0={0:1999.5,1:2015.0,2:2015.5,3:None}
def lagof(st,cat):
    if cat==2 and st in ('T05','T08','M22','W68','R17'): return 2015.5
    if cat==1 and st in ('I41','T05','T08'): return 2015.0
    return None
S=load(); CAL={}
def corr(v,st):
    e=v[:,2:4].copy(); m=PMB[ang2pix_nest(16,v[:,6],v[:,7])]; y=2000+(v[:,1]-2451545)/365.25
    for c in np.unique(v[:,8]):
        t=lagof(st,int(c))
        if t: w=v[:,8]==c; e[w]+=m[w]*(y[w]-t)[:,None]
    ze,zn,z=zen(st,v[:,1],v[:,6],v[:,7]); return e,y,ze,zn
def cal(st):
    """per year: constant and air term, scatter of a night"""
    v=S[st]; e,y,ze,zn=corr(v,st); out={}
    for a in range(2016,2027):
        w=(y>=a)&(y<a+1)&(v[:,8]>0)
        if w.sum()<300: continue
        key=np.unique(v[w,0]*1e5+np.floor(v[w,1]),return_inverse=True)[1]; n=key.max()+1; c=np.bincount(key); av=lambda x:np.bincount(key,x,n)/c; r=[]
        for j,zz in ((0,ze),(1,zn)): q=np.median(e[w,j]); h=np.percentile(abs(e[w,j]-q),68)*3.5; E=av(np.clip(e[w,j],q-h,q+h)); X=np.c_[np.ones(n),av(zz[w])]; k=np.linalg.lstsq(X,E,rcond=None)[0]; f=E-X@k; r+=[k[0],k[1],np.percentile(abs(f-np.median(f)),68)]
        out[a]=r
    return out
ST=[s for s in S if s!='X05']; CAL={s:cal(s) for s in ST}
def nightset(n,y0=2016.):
    """corrected nightly numbers of one asteroid from all telescopes but Rubin"""
    L=[q for q in json.load(gzip.open('obs/%d/%d.json.gz'%(n//20000,n),'rt')) if q[9] in CAL and '2016'<=q[0]<'2026-12-20' and q[1] and q[2] and q[8]]; G=ground(L,{q[9] for q in L}); return L,G
def fit(big,n,rub,use_ground=True,PM=True):
    z=Test(n,HM[n],D[n],rub if rub else []); P,V=pl(z.t0); r=z.x-P[0]; v=z.v-V[0]; a=1/(2/np.linalg.norm(r)-v@v/GMP[0]); mm=np.sqrt(GMP[0]/a**3); sA=2e-10/365.25/max(z.D,.5)*mm*a*a/2; j=PIX[big]; gm=PGM0.copy(); g=0.
    L,G=nightset(n); a_=np.array([x[:8] for x in G]); y=2000+(a_[:,0]-2451545)/365.25; st=np.array([g_[9] for g_ in G]); cat=np.array([{'2MASS':0,'Gaia1':1,'Gaia2':2,'Gaia3':3,'Gaia3E':3}.get(q[8],9) for q in L]); K=(cat>0)&np.array([int(q) in CAL[s] for q,s in zip(y,st)]); a_,y,st,cat=a_[K],y[K],st[K],cat[K]
    for it in range(3):
        rT0=z.rT; z.rT=np.r_[np.array(rT0,float).ravel(),a_[:,0]] if use_ground else rT0; z.integrate(gm,[j]); z.rT=rT0; z.residuals(); A=[z.h[:,:8]/z.s[:,None]]; B=[z.o/z.s]
        if rub: ro,rh,rs,rt=wg.nights(z,None if it==0 else np.zeros(8)) if False else wg.nights(z,None); A.append(rh[:,:8]/rs[:,None]); B.append(ro/rs)
        if use_ground:
            sv=tuple(getattr(z,k_,None) for k_ in ('rT','rO','rU','rE','rN')); z.rT,z.rO=a_[:,0],a_[:,3:6]; z.rU,z.rE,z.rN=unit(a_[:,1],a_[:,2]); u,Dd,PP,ph,al=z.look(z.rT,z.rO,(1.,-1.)); d=(z.rU-u-.5*ph)/MAS; e=np.c_[(d*z.rE).sum(1),(d*z.rN).sum(1)]; h=np.stack([np.einsum('nvk,nk->nv',PP,z.rE),np.einsum('nvk,nk->nv',PP,z.rN)],1)/Dd[:,None,None]/MAS; z.rT,z.rO,z.rU,z.rE,z.rN=sv; vv=np.c_[np.full(len(e),n),a_[:,0],e,a_[:,6],0*y,a_[:,1:3],cat]; o=[];hh=[];s_=[];tt=[]
            for s in np.unique(st):
                w=np.nonzero(st==s)[0]; ee,yy,ze,zn=corr(vv[w],s) if PM else (e[w],y[w],*zen(s,a_[w,0],a_[w,1],a_[w,2])[:2]); c=np.array([CAL[s][int(q)] for q in yy]); ee=ee-np.c_[c[:,0]+c[:,1]*ze,c[:,3]+c[:,4]*zn]; nt=np.floor(a_[w,0])
                for q in np.unique(nt):
                    i=nt==q
                    for k in (0,1): md=np.median(ee[i,k]); o.append(md); hh.append(h[w[i],k].mean(0)); s_.append(max(c[i,2+3*k].mean(),20.)); tt.append(yy[i].mean())
            o,hh,s_=np.array(o),np.array(hh)[:,:8],np.array(s_); ok=abs(o)<np.maximum(4*s_,250) if it==0 else abs(o-np.median(o))<4*s_; A.append(hh[ok]/s_[ok,None]); B.append(o[ok]/s_[ok])
        A.append(np.diag([0]*6+[1/sA,0])); B.append(np.r_[np.zeros(6),-z.A2/sA,0]); A_=np.concatenate(A); B_=np.concatenate(B); sc=np.sqrt((A_**2).sum(0)); q=np.linalg.lstsq(A_/sc,B_,rcond=1e-15)[0]/sc; cv=np.linalg.pinv((A_/sc).T@(A_/sc),hermitian=True,rcond=1e-17)/np.outer(sc,sc); z.x+=q[:3]; z.v+=q[3:6]; z.A2+=q[6]; gm[j]+=q[7]; r_=B_-A_@q
    ng=len(B[-2]) if use_ground else 0; return gm[j],cv[7,7]**.5,(B[-2]-A[-2]@q).std() if use_ground else np.nan,ng,z
if __name__=='__main__':
    print('telescopes with a grade:',len(CAL)); 
    for p in ARG:
        b,n=map(int,p.split(':')); f='obs/%d/%d.json.gz'%(n//20000,n); rub=[q for q in json.load(gzip.open(f,'rt')) if q[9]=='X05' and q[0]<'2026-12-20']
        for nm,a in (('Gaia + Rubin',(rub,False)),('Gaia + all telescopes but Rubin',([],True)),('the same without star correction',([],True,False)),('everything',(rub,True))):
            if a[0]==[] and not a[1]: continue
            g,s,sd,ng,z=fit(b,n,*a); print('mass of %d from %d, %-34s %.5f +- %.5f  (scatter of other telescopes %.2f of stated, %d numbers)'%(b,n,nm,g,s,sd,ng),flush=True)
