"""weigh2.py PART OF LIST SECONDS: like weigh.py, plus all graded telescopes on the ground (nightly means, star motion and offsets removed with cal.pkl, lasting errors as correlated noise). Output ne2/PART.pkl. Nothing about masses is printed."""
import sys,gzip,pickle,json,os,time; ARGS=sys.argv[1:]; sys.argv=['x','0','1']
import weigh as wg; from weigh import *; import fitter
part,of=int(ARGS[0]),int(ARGS[1]); GH=np.load('ghost_eph2.npy'); HA=np.concatenate([np.load('pert_eph2.npy'),GH],2); del GH; wg.HA=HA; fitter.HE=HA
from pmtest import ang2pix_nest; import obs
CAL=pickle.load(open('cal.pkl','rb')); M_=np.genfromtxt('pmbig_14_18.csv',delimiter=',',names=True); PMB=np.zeros((3072,2)); PMB[M_['hp'].astype(int)]=np.c_[M_['a'],M_['d']]; SN={s:i for i,s in enumerate(sorted({k[0] for k in CAL}))}; CC_={'2MASS':0,'Gaia1':1,'Gaia2':2,'Gaia3':3,'Gaia3E':3}
def zen(lon,rc,rs,t,ra,de):
    lat=np.arctan2(rs,rc); T=(t-2451545.0-69.2/86400); gm=np.radians((280.46061837+360.98564736629*T)%360); H=gm+np.radians(lon)-np.radians(ra); d=np.radians(de); sz=np.sin(lat)*np.sin(d)+np.cos(lat)*np.cos(d)*np.cos(H); z=np.arccos(np.clip(sz,-1,1)); e=-np.cos(lat)*np.sin(H); n=np.sin(lat)*np.cos(d)-np.cos(lat)*np.sin(d)*np.cos(H); s=np.hypot(e,n)+1e-9; tz=np.minimum(np.tan(z),4); return tz*e/s,tz*n/s
def prepare(L):
    L=[q for q in L if q[9]!='P07' and not (q[9]=='I41' and q[0]<'2020-12-29') and q[9] in SN and '2016'<=q[0]<'2026-12-20' and q[1] and q[2] and q[8] and (q[9],CC_.get(q[8],9),int(q[0][:4])) in CAL]
    if len(L)<10: return None
    G=ground(L,SN.keys()); a=np.array([x[:6] for x in G]); K=np.array([CAL[(q[9],CC_.get(q[8],9),int(q[0][:4]))] for q in L]); m=PMB[ang2pix_nest(16,a[:,1],a[:,2])]; zz=np.zeros((len(a),2)); st=np.array([SN[q[9]] for q in L]); inv={v:k for k,v in SN.items()}
    for s in np.unique(st): w=st==s; c=CO[inv[s]]; zz[w]=np.c_[zen(c[0],c[1],c[2],a[w,0],a[w,1],a[w,2])]
    fix=np.c_[K[:,0]*m[:,0]-K[:,1]*zz[:,0]-K[:,2],K[:,0]*m[:,1]-K[:,1]*zz[:,1]-K[:,3]]; yr=np.array([int(q[0][:4]) for q in L]); key=np.unique(st*1e7+np.floor(a[:,0])-2.45e6,return_inverse=True)[1]; grp=st*10000+yr; u,e,n=unit(a[:,1],a[:,2]); return dict(t=a[:,0],O=a[:,3:6],u=u,e=e,n=n,fix=fix,s=K[:,4:6],b=K[:,6:8],key=key,grp=grp)
def block(z,g,first):
    """whitened rows of the ground telescopes about the present path"""
    u,Dd,PP,ph,al=z.look(g['t'],g['O'],(1.,-1.)); d=(g['u']-u-.5*ph)/MAS; k=g['key']; n=k.max()+1; A=[];B=[]; c=np.bincount(k,minlength=n)
    f0=np.zeros(n,int); f0[k]=np.arange(len(k)); gr=g['grp'][f0]
    for j,ax in enumerate((g['e'],g['n'])):
        r=(d*ax).sum(1)+g['fix'][:,j]; h=np.einsum('nvk,nk->nv',PP,ax)/Dd[:,None]/MAS; s=np.maximum(g['s'][:,j],15.); lim=np.maximum(6*s,400) if first else 5*s; ok=abs(r)<lim; w=ok.astype(float); cw=np.bincount(k,w,n); good=cw>0; rn=np.bincount(k,w*r,n)[good]/cw[good]; hn=np.stack([np.bincount(k,w*h[:,v],n)[good]/cw[good] for v in range(h.shape[1])],1); sn=s[f0][good]; bn=g['b'][f0,j][good]; gg=gr[good]; o=np.argsort(gg,kind='stable'); rn,hn,sn,bn,gg=rn[o],hn[o],sn[o],bn[o],gg[o]; cut=np.r_[0,np.nonzero(np.diff(gg))[0]+1,len(gg)]
        for a,b in zip(cut,cut[1:]):
            # diag(s^2)+t^2 J: whiten by its inverse square root, in closed form
            si=1/sn[a:b]; v=si*bn[a:b]; q=v@v; f=(1-1/np.sqrt(1+q))/q if q>1e-12 else .5; X=hn[a:b]*si[:,None]; y=rn[a:b]*si; A.append(X-f*np.outer(v,v@X)); B.append(y-f*v*(v@y))
    return np.concatenate(A),np.concatenate(B)
def one2(n,H,g,L):
    rub=[q for q in L if q[9]=='X05' and q[0]<'2026-03-01']; z=Test(n,H,g,rub); P,V=pl(z.t0); r=z.x-P[0]; v=z.v-V[0]; a=1/(2/np.linalg.norm(r)-v@v/GMP[0]); mm=np.sqrt(GMP[0]/a**3); z.sA=2e-10/365.25/max(z.D,.5)*mm*a*a/2; pr=np.zeros(7); pr[6]=1/z.sA; gd=prepare(L); rT0=z.rT
    def integ_(jm): z.rT=np.r_[rT0,gd['t'].min(),gd['t'].max()] if gd else rT0; z.integrate(GMF,jm); z.rT=rT0; z.residuals()
    for it in range(4):
        integ_([]); A=[z.h[:,:7]]; O=[z.o]; S=[z.s]
        if len(rT0) and it: ro,rh,rs,rt=wg.nights(z,None); A.append(rh[:,:7]); O.append(ro); S.append(rs)
        if gd and it: X,y=block(z,gd,it==1); A.append(X[:,:7]); O.append(y); S.append(np.ones(len(y)))
        x=lsq(np.concatenate(A),np.concatenate(O),np.concatenate(S),pr); z.x+=x[:3]; z.v+=x[3:6]
        if it: z.A2+=x[6]
    T1=[z.T.min(),z.T.max()]+([rT0.min(),rT0.max()] if len(rT0) else [])+([gd['t'].min(),gd['t'].max()] if gd else []); lo=max(min(T1),HK0+4); hi=max(T1); k=np.arange(int(np.ceil((lo-HK0)/HS))+1,min(int((hi-HK0)/HS)-1,len(HA)-3)); X_,V_,_=z.at(HK0+k*HS); out=np.zeros((4000,5)); m=passes(X_,V_,int(k[0]),HA,GMS,PIX.get(n,-1),IMIN,out); E=out[:m]; jm=np.unique(E[:,0].astype(int)); integ_(jm); r=dict(n=n,G=z.gm,D=z.D,a=a,sA=z.sA,A2=z.A2,jm=jm,E=E,o=z.o,h=z.h,s=z.s,t=z.tt)
    if len(rT0): r.update(zip(('ro','rh','rs','rt'),wg.nights(z,None))); r['npic']=len(rT0)
    if gd:
        X,y=block(z,gd,False); hh=np.concatenate([z.h/z.s[:,None],X]); yy=np.concatenate([z.o/z.s,y]); nm=len(jm); p=np.r_[pr,1/(GMS[jm]+.002)]; q=lsq(hh,yy,np.ones(len(yy)),p); e=y-X@q; f=max(1.,np.sqrt((e**2).mean())); R=np.linalg.qr(np.c_[X,y]/f,mode='r'); r['gh']=R[:,:-1]; r['go']=R[:,-1]; r['gchi']=(e**2).mean(); r['gn']=len(y)
    return r
if __name__=='__main__':
    os.makedirs('ne3',exist_ok=True); f=f'ne3/{part}.pkl'; Q=pickle.load(open(f,'rb')) if os.path.exists(f) else {}; Zz=np.load('enc.npz'); HM=dict(zip(Zz['tn'].tolist(),Zz['H'])); N=np.load(ARGS[2]) if ARGS[2].endswith('npy') else json.load(open(ARGS[2])); D=gaia_all(); t0=time.time(); lim=float(ARGS[3]); bad=cnt=0
    for n in N[part::of]:
        n=int(n); p='obs/%d/%d.json.gz'%(n//20000,n)
        if n in Q or n not in D or n not in HM or not os.path.exists(p): continue
        try: Q[n]=one2(n,HM[n],D[n],json.load(gzip.open(p,'rt')))
        except KeyError: continue
        except Exception as e: bad+=1; print(n,repr(e)[:120],flush=True); continue
        cnt+=1
        if cnt%300==0: pickle.dump(Q,open(f+'.tmp','wb')); os.replace(f+'.tmp',f); print(len(Q),'%.0f s'%(time.time()-t0),flush=True)
        if time.time()-t0>lim: break
    pickle.dump(Q,open(f,'wb')); print('part',part,len(Q),'done, failed',bad,'ground chi2 median %.2f'%np.median([q['gchi'] for q in Q.values() if 'gchi' in q]),'%.0f s'%(time.time()-t0))
