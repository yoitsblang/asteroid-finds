"""light at equal shape freedom PLUS Gaia positions (pair foretells the wobble with no free number), against distance"""
import sys; A_=sys.argv; from gn import *; exec(open('eq.py').read().split('def run')[0].split('from gn import *')[1])
n,m,TL=int(A_[1]),int(A_[2]),float(A_[3]); sp,h,D,Z,ed=setup(n,m); Bz=blocks(D,Z); ds=[b[0] for b in Bz]; wl=lambda B,l:[(b[0],b[1]-q,b[2],b[3]) for b,q in zip(B,l)]; s_=lambda c:' '.join('%.0f'%v for v in c)+' = %.0f'%sum(c)
txt,shp,src=models(n)[m]; F=Fit(n,txt,shp); ph=F.sp.phase(F.r[:,1],F.r[:,24]); Of,Sf,Al=rot(F.r[:,21:24]@F.sp.M,ph),rot(F.r[:,18:21]@F.sp.M,ph),rot(F.r[:,15:18]@F.sp.M,ph); e2=(F.e**2).sum(); fre=F.at()[0]
def gain(p,N=24):
    k,g,e1,f1,e_2,f2,sf,t1,t2=p; Ce,Aa,B,C=pair(k,1.,e1,e_2,f1,f2); al=g*(Aa[0]+Aa[1]); m1=1/(1+k**3); Ce=np.array([-al*(1-m1),al*m1]); cc,s=np.cos(sf),np.sin(sf); Q=np.array([[cc,s,0],[-s,cc,0],[0,0,1.]]); _,X,Y,Zz=lcv(Of@Q.T,Sf@Q.T,Ce,Aa,B,C,N,.1); y=((np.c_[X,Y,Zz]@Q)*Al).sum(1)*F.k*F.w; y=y-F.Q@(F.Q.T@y); return e2-((F.e-y)**2).sum(),al
base=fit(Bz)[2]; print(n,m,'one convex body, light',s_(base),'| positions left unexplained: a free wobble would take %.1f'%fre[0],flush=True)
p0=pickle.load(open(f'eq_{n}_{m if m!=19668 else 19667}_4.pkl','rb'))[0]
if m==19668: p0=[q for q in pickle.load(open('F:/Lopside/referee/tess/pf_6916_19668_m.pkl','rb')) if q[0]<0][0][1].copy()
want=np.arctan2(fre[2],fre[1]); d=(p0[6]-want+np.pi)%(2*np.pi)-np.pi
if abs(d)>np.pi/2: p0[6]+=np.pi; p0[[2,3,4,5]]=p0[[4,5,2,3]]
t0=time.time(); fr=[0,2,3,4,5,6,7,8]; st=np.array((-.08,-.06,-.06,-.06,-.06,.05,2.,2.))
for g in (1.02,1.25,1.5,1.9,2.3,2.8,.8):
    b=(1e9,)
    for k in (.6,.8):
        p=p0.copy(); p[0]=k; p[1]=g
        def f(v):
            q=p.copy(); q[fr]=v; k,_,e1,f1,e_2,f2,sh,t1,t2=q
            if not(.15<k<=1 and .3<e1<=1.05 and .3<e_2<=1.05 and .4<f1<=1.05 and .4<f2<=1.05 and abs(t1)<15 and abs(t2)<15): return 1e6
            return sum(fit(wl(Bz,loss(q,ds,16)),n=250,it=8)[2])+(t1/8)**2+(t2/8)**2-gain(q,16)[0]
        x=p[fr]
        for _ in range(2): r=minimize(f,x,method='Nelder-Mead',options=dict(maxfev=90,initial_simplex=np.r_[[x],[x+np.eye(8)[j]*st[j] for j in range(8)]])); x=r.x
        q=p.copy(); q[fr]=x; c=fit(wl(Bz,loss(q,ds,36)))[2]; G_,al=gain(q,40); b=min(b,(sum(c)-G_,c,G_,q,al),key=lambda z:z[0])
    print(n,m,'g %.2f light %s | positions take %.1f of %.1f | light - positions %.0f | k %.2f side %.0f a %.2f R density %.2f  %.0f s'%(g,s_(b[1]),b[2],fre[0],b[0],b[3][0],np.degrees(b[3][6])%360,b[4],3*np.pi*b[4]**3/(6.674e-11*(sp.P*3600)**2)/1000,time.time()-t0),flush=True)
    if time.time()-t0>TL: break
