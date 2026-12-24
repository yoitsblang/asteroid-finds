"""controls at equal shape freedom. mode prof: distance profile; mode false: losses at wrong phases; mode night: leave nights out"""
import sys; A_=sys.argv; from gn import *; exec(open('eq.py').read().split('def run')[0].split('from gn import *')[1])
n,m,mode,TL=int(A_[1]),int(A_[2]),A_[3],float(A_[4]); sp,h,D,Z,ed=setup(n,m); Bz=blocks(D,Z); ds=[b[0] for b in Bz]; wl=lambda B,l:[(b[0],b[1]-q,b[2],b[3]) for b,q in zip(B,l)]; s_=lambda c:' '.join('%.0f'%v for v in c)+' = %.0f'%sum(c)
p0=pickle.load(open(f'eq_{n}_{m if m!=19668 else 19667}_4.pkl','rb'))[0]
if m==19668: p0=[q for q in pickle.load(open('F:/Lopside/referee/tess/pf_6916_19668_m.pkl','rb')) if q[0]<0][0][1].copy()
def opt(p0,fix,ev=110,rounds=1):
    fr=[i for i in range(9) if i not in fix]; st=np.array((-.08,.2,-.06,-.06,-.06,-.06,.05,2.,2.))
    def f(v):
        p=p0.copy(); p[fr]=v; k,g,e1,f1,e2,f2,sh,t1,t2=p
        if not(.15<k<=1 and .5<g<4 and .3<e1<=1.05 and .3<e2<=1.05 and .4<f1<=1.05 and .4<f2<=1.05 and abs(t1)<15 and abs(t2)<15): return 1e6
        return sum(fit(wl(Bz,loss(p,ds,16)),n=250,it=8)[2])+(t1/8)**2+(t2/8)**2
    x=p0[fr]
    for _ in range(rounds): r=minimize(f,x,method='Nelder-Mead',options=dict(maxfev=ev,initial_simplex=np.r_[[x],[x+np.eye(len(fr))[j]*st[i] for j,i in enumerate(fr)]])); x=r.x
    p=p0.copy(); p[fr]=x; return p,fit(wl(Bz,loss(p,ds,36)))[2]
t0=time.time()
if mode=='prof':
    for g in (.8,1.02,1.2,1.5,1.9,2.4,3.):
        b=None
        for k in (p0[0],.75 if p0[0]>.85 else .95):
            q=p0.copy(); q[1]=g; q[0]=k; p,c=opt(q,[1],120,1); b=min(b or (1e9,),(sum(c),c,p),key=lambda z:z[0])
        print(n,m,'g %.2f'%g,s_(b[1]),'k %.2f'%b[2][0],'%.0f s'%(time.time()-t0),flush=True)
        if time.time()-t0>TL: break
if mode=='false':
    base=sum(fit(Bz)[2]); out=[]
    if m==19668: p0,c=opt(p0,[],130,2); print('mirror pole: no losses %.0f, with losses %s'%(base,s_(c)),'k %.2f g %.2f'%tuple(p0[:2]))
    for a in np.arange(20,170,15.):
        q=p0.copy(); q[6]+=np.radians(a); q[1]=min(q[1],2.2); p,c=opt(q,[6],70); out.append(base-sum(c)); print(n,m,'losses turned by %.0f deg: chi2 falls by %.0f'%(a,out[-1]),flush=True)
        if time.time()-t0>TL: break
