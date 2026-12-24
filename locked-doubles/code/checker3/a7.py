"""a7.py n s [ap index]: drops, halves, odd/even, apertures, harmonics, controls"""
import sys; sys.path.insert(0,'F:/Lopside/referee3'); import numpy as np,pickle; from scipy.optimize import least_squares; import cfg3; from cfg3 import P as PP,W as WW
n,s=int(sys.argv[1]),int(sys.argv[2]); P0=PP[n]; o=pickle.load(open(f'F:/Lopside/referee3/lc2_{n}_{s}.pkl','rb')); Tall=o['t']-2460000
def auto():
    F=o['A'][:,1]; md=np.nanmedian(F[F>.2*np.nanmedian(F[F>0])]); k=np.where(np.isfinite(F)&(F>.2*md))[0]; T=Tall[k]; c=np.where(np.diff(T)>.35)[0]; a=np.r_[0,c+1]; b=np.r_[c,len(T)-1]; return [(T[i]+.12,T[j]-.12) for i,j in zip(a,b) if T[j]-T[i]>.7]
WW=dict(WW); WW[(n,s)]=auto()
wr=lambda x:(x+.5)%1-.5; tr=lambda x,W,w:np.clip((W-abs(x))/np.maximum(W-w,1e-4),0,1)
def raw(ap):
    F=o['A'][:,ap]; sk=o['SK'][:,1]; out=[]
    for j,(a,b) in enumerate(WW[(n,s)]):
        k=np.isfinite(F)&(Tall>a)&(Tall<b)&(sk<3*np.nanmedian(sk)); i=np.where(k)[0]; f=F[k]*10**(.4*o['red'][k]); md=np.median(f); d=np.nanmedian(abs(np.diff(f)))/.6745/2**.5/md
        st=max(1,int(round(10/1440/o['dt'])));  m=len(f)//st*st; ff=(f[:m]/md).reshape(-1,st); t=Tall[k][:m].reshape(-1,st); g=np.ptp(t,1)<st*o['dt']*2; out.append(np.column_stack([t.mean(1),np.median(ff,1) if st>2 else ff.mean(1),np.full(m//st,d/st**.5*(1.2 if st>2 else 1)),np.full(m//st,j)])[g])
    return np.vstack(out)
BG=o['C'][:,2]; BGL=max(8*np.nanmedian(BG),1500.)
def o_bg(T): kk=np.isfinite(BG); return np.interp(T,Tall[kk],BG[kk])
def polyC(D,deg):
    T,g=D[:,0],D[:,3]; C=[]
    for u in np.unique(g): k=g==u; x=np.where(k,(T-T[k].mean())/max(np.ptp(T[k]),.1)*2,0); dg=deg if np.ptp(T[k])*24>1.5*P0 else min(deg,1); C+=[np.where(k,x**i,0) for i in range(dg+1)]
    return np.column_stack(C)
def har(p,nh): return np.column_stack([fn(2*np.pi*j*p) for j in range(1,nh+1) for fn in(np.cos,np.sin)])
def ls(M,y,w):
    c=np.linalg.lstsq(M*w[:,None],y*w,rcond=None)[0]
    for _ in range(4): r=(M@c-y)*w; k=abs(r)<4; c=np.linalg.lstsq((M*w[:,None])[k],(y*w)[k],rcond=None)[0]
    return c,(M@c-y)*w
def clean(D,P,deg=2,nh=12,full=False):
    """flat = flux / slow quadratic per stretch; template = running median in 50 phase bins; points > 4.5 sigma from it are cut"""
    T,f,e,g=D.T; ok=(f>.03)&(o_bg(T)<BGL); C=polyC(D,deg); p=(T*24/P)%1; sl=np.ones(len(T)); k=ok.copy()
    for it in range(10):
        y=f/sl; xb=(np.arange(50)+.5)/50; t=np.array([np.median(y[k&(abs(wr(p-c))<.012)]) if (k&(abs(wr(p-c))<.012)).sum()>2 else np.nan for c in xb]); h=np.isfinite(t); tm=np.interp(p,np.r_[xb[h]-1,xb[h],xb[h]+1],np.tile(t[h],3)); r=(f-tm*sl)/e; sc=max(1.4826*np.median(abs(r[ok])),.5); 
        v=1/(1+(r/(2*sc))**2)**2*ok; W_=np.sqrt(v)/e; c=np.linalg.lstsq(C*tm[:,None]*W_[:,None],f*W_,rcond=None)[0]; sl=(C@c).clip(.2,5); k=ok&(abs((f-tm*sl)/e)<4.5*sc)
    E=D[k]*np.array([1,1,max(sc,1),1]); return (E,k.mean(),sc,sl[k]) if full else (E,k.mean(),sc)
def drops(D,P,c0,nh=4,deg=2,free=None):
    T,f,e,g=D.T; C=polyC(D,deg); p=(T*24/P)%1; w=1/e
    def res(q,full=False):
        L=q[2]*tr(wr(p-q[0]),q[1],q[3])+q[6]*tr(wr(p-q[4]),q[5],q[7]); M=np.hstack([C,har(p,nh)])*(1-L)[:,None]; c,r=ls(M,f,w); return (r,c) if full else np.clip(r,-5,5)
    best=None
    for W0 in (.04,.075):
        q0=np.array([c0[0],W0,.3,.006,c0[1],W0,.3,.006]); lo=np.array([c0[0]-.05,.012,0,0,c0[1]-.05,.012,0,0]); hi=np.array([c0[0]+.05,.14,.95,.06,c0[1]+.05,.14,.95,.06]); r=least_squares(res,q0,bounds=(lo,hi),x_scale=[.01,.01,.1,.01]*2,diff_step=1e-3)
        if best is None or r.cost<best.cost: best=r
    J=best.jac; return best.x,np.sqrt(np.diag(np.linalg.pinv(J.T@J))),2*best.cost
def smooth(D,P,nh,deg=2): M=np.hstack([polyC(D,deg),har(D[:,0]*24/P,nh)]); c,r=ls(M,D[:,1],1/D[:,2]); return (np.clip(r,-5,5)**2).sum()
if __name__=='__main__':
    ap=int(sys.argv[3]) if len(sys.argv)>3 else 1; D0=raw(ap); D,kp,sc=clean(D0,P0); 
    Ps=P0+np.linspace(-.006,.006,25)*P0; v=[smooth(D,p,8) for p in Ps]; P=Ps[int(np.argmin(v))]; D,kp,sc=clean(D0,P)
    T,f,e,g=D.T; p=(T*24/P)%1; h=np.array([np.median(f[(abs(wr(p-c))<.012)]) if (abs(wr(p-c))<.012).sum()>2 else 9 for c in np.arange(0,1,.01)]); i=h[:100].argmin()/100; j=np.arange(0,1,.01); z=np.where(abs(wr(j-i-.5))<.1,h,9); c0=(i,j[z.argmin()])
    print('windows',[(round(a,2),round(b,2)) for a,b in WW[(n,s)]]); print(f'{n} s{s} n {len(D)} kept {kp:.3f} scale {sc:.2f} noise {np.median(D[:,2]):.3f} synodic P {P:.3f}; turns covered {sum(b-a for a,b in WW[(n,s)])*24/P:.1f}')
    q,dq,c=drops(D,P,c0); print('  chi2: 4 harm + two drops %.0f'%c,'| smooth folds',{k:round(smooth(D,P,k)) for k in (4,8,12,16)})
    fm=lambda q,dq:f'phase {q[0]:.3f} {q[4]:.3f} half width {q[1]:.3f}+-{dq[1]:.3f} {q[5]:.3f}+-{dq[5]:.3f} bottom {q[3]:.3f} {q[7]:.3f} depth {q[2]:.2f}+-{dq[2]:.2f} {q[6]:.2f}+-{dq[6]:.2f}'
    print('  all        ',fm(q,dq)); cyc=np.floor(T*24/P-q[0]+.25).astype(int); hf=T<np.median(T)
    for lab,k in (('first half',hf),('second half',~hf),('even turns',cyc%2==0),('odd turns',cyc%2==1)):
        try: a,da,ca=drops(D[k],P,(q[0],q[4]),deg=1); print(f'  {lab:11s}',fm(a,da),'chi2 %.0f vs 8 harm %.0f n %d'%(ca,smooth(D[k],P,8,1),k.sum()))
        except Exception as x: print('  ',lab,'failed',x)
    for a2 in (0,3):
        if a2==ap: continue
        E=clean(raw(a2),P)[0]; a,da,ca=drops(E,P,(q[0],q[4])); print('  aperture r=%.1f'%o['radii'][a2],fm(a,da))
    k=np.isfinite(o['A'][:,ap]); inw=np.zeros(len(k),bool)
    for a,b in WW[(n,s)]: inw|=(Tall>a)&(Tall<b)
    k&=inw; pp=(Tall*24/P)%1; ind=k&((abs(wr(pp-q[0]))<.02)|(abs(wr(pp-q[4]))<.02)); ou=k&~((abs(wr(pp-q[0]))<.07)|(abs(wr(pp-q[4]))<.07)); m=lambda v,k:np.nanmedian(v[k]); print('  in/out of drops: star background %.0f/%.0f sky %.2f/%.2f centroid x %.2f/%.2f y %.2f/%.2f'%(m(o['C'][:,2],ind),m(o['C'][:,2],ou),m(o['SK'][:,0],ind),m(o['SK'][:,0],ou),m(o['C'][:,0],ind),m(o['C'][:,0],ou),m(o['C'][:,1],ind),m(o['C'][:,1],ou)))
    pickle.dump(dict(D=D,P=P,q=q,ap=ap),open(f'F:/Lopside/referee3/dr_{n}_{s}.pkl','wb'))
