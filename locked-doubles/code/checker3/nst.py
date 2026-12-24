"""nested test: any convex body, against the same free convex body times the mutual hiding of two separate bodies (4 extra numbers). nst.py n sec"""
import sys; sys.path.insert(0,'F:/Lopside/referee3'); src=open('F:/Lopside/referee3/convz.py').read().split("z=np.r_[0,0,0,sl0")[0].replace("tm=float(sys.argv[2])","tm=float(sys.argv[2])"); exec(src)
from fit import pole,body,flux,T0,disc
o=pickle.load(open(f'F:/Lopside/referee3/obj_{n}.pkl','rb'))['APART']; m00=m0.copy(); QQ=disc(600)
def H(l,b,Pp,phi0,w1,w2,e):
    p=pole(l,b); phi=np.radians(phi0)+2*np.pi*(d.t-T0)*24/Pp; E=body(p,d.E,phi); S=body(p,d.S,phi); C=np.array([[-.5,0,0],[.5,0,0]]); A=np.array([[w1*e,w1,w1],[w2*e,w2,w2]]); R=np.zeros(2); a=flux(C,A,R,E,S,.1,QQ,np.ones(2)); f1=flux(C[:1],A[:1],R[:1],E,S,.1,QQ,np.ones(1)); f2=flux(C[1:],A[1:],R[1:],E,S,.1,QQ,np.ones(1)); return np.clip(a/(f1+f2),1e-3,1.2)
nc=6+len(ts)
def g(y,hide=True):
    global m0
    if hide:
        w1,w2,e=np.exp(y[nc+1]),np.exp(y[nc+2]),1+abs(y[nc+3])
        if (w1+w2)*e>1 or max(w1,w2)/min(w1,w2)>2.5 or e>2.5: return 1e6
        m0=m00+2.5*np.log10(H(y[0],np.clip(y[1],-89,89),P*(1+y[2]*1e-4),y[nc],w1,w2,e))
    else: m0=m00
    return f(y[:nc])
st0=np.r_[5,4,.5,.1,.05,np.full(len(ts),.6),.3]; res={}
def nm(fun,y0,st,k): S=np.vstack([y0]+[y0+np.eye(len(y0))[i]*st[i] for i in range(len(y0))]); return minimize(fun,y0,method='Nelder-Mead',options=dict(initial_simplex=S,maxfev=k,xatol=.01,fatol=.5,adaptive=True))
B1=[];B2=[]
starts=[(l,b) for l,b in poles]+[tuple(o[0][1][:2])]+[tuple(float(v) for v in a.split(':')) for a in sys.argv[4:]]
for l,b in starts: y=np.r_[l,b,0,sl0,ex0,np.zeros(len(ts)),.3]; B1.append((g(y,False),tuple(y)))
B1.sort(); r1=nm(lambda y:g(y,False),np.array(B1[0][1]),st0,260); r1=nm(lambda y:g(y,False),r1.x,st0*.4,200)
print(n,'convex alone %.0f'%r1.fun,'axis',r1.x[:2].round(0),'%.0f s'%(time.time()-t),flush=True)
for x in (o[0][1],o[1][1]):
    C_,A_,R_=two(x); w=np.sqrt((A_[:,0]*np.sin(R_))**2+(A_[:,1]*np.cos(R_))**2)
    for ax in (r1.x[:2],x[:2]):
        ph=x[3]
        c=[]
        for dph in np.arange(-24,25,8.): y=np.r_[ax,r1.x[2:],ph+dph,np.log(w*.9),.3]; c.append((g(y),tuple(y)))
        B2.append(min(c))
B2.sort(); r2=nm(g,np.array(B2[0][1]),np.r_[st0*.6,4,.15,.15,.2],420); r2=nm(g,r2.x,np.r_[st0*.3,2,-.1,-.1,.1],300); v=g(r2.x); 
print(n,'convex x hiding of two bodies %.0f'%r2.fun,'n',len(d.m),'gain %.0f'%(r1.fun-r2.fun),'axis',r2.x[:2].round(0),'(w1+w2)/d %.2f'%np.exp(r2.x[nc+1:nc+3]).sum(),'ratio %.2f'%np.exp(-abs(r2.x[nc+1]-r2.x[nc+2])),'phase',round(r2.x[nc]%180,0),{int(s):round(float(f.r[d.g==s].std()),4) for s in gs},end=' ')
# control: same body, hiding at a wrong phase
wr_=[]
for dph in (45,90,135):
    y=r2.x.copy(); y[nc]+=dph; q=nm(g,y,np.r_[st0*.3,3,-.15,-.15,.1],90); wr_.append(round(r1.fun-q.fun))
print('| gains when the hiding is put at wrong phases 45/90/135:',wr_,'%.0f s'%(time.time()-t),flush=True)
