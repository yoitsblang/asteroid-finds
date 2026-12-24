import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): from pole import *
nt=np.array([float(R[p[0]][11]) for p in P]); G=np.array([p[2] for p in P]); m=D*h
A=np.array([p[7][0,0]-p[7][0,1]**2/p[7][1,1] for p in P])*m*m; Y=np.array([p[8][0]-p[7][0,1]/p[7][1,1]*p[8][1] for p in P])*m; E=1/(1+.15**2*A*.7); A,Y=A*E,Y*E
def fit(X,i):
    b=np.zeros(X.shape[1]); b[0]=np.log(.85)
    for _ in range(12):
        q_=np.exp(X[i]@b); J=X[i]*q_[:,None]; g=J.T@(Y[i]-A[i]*q_); N=(J*A[i][:,None]).T@J; d=np.linalg.solve(N,g); b=b+np.clip(d,-.5,.5)
    return b
rng=np.random.default_rng(4); L=np.log
cols={'const':np.ones(len(P)),'period 20-50 h':(per>=20)&(per<50),'period 50-150 h':(per>=50)&(per<150),'period over 150 h':per>=150,'shape (b/a - 0.75)/0.1':(ba-.75)/.1,'albedo under .045: ln(p/.045)':np.minimum(L(al/.045),0),'albedo .045-.10: ln':np.clip(L(al/.045),0,L(.1/.045)),'albedo over .12':al>.12,'ln(D/25)':L(D/25),'few points (<40)':nt<40,'G-17':G-17}
def show(names):
    X=np.stack([cols[k].astype(float) for k in names],1); i=np.arange(len(P)); b=fit(X,i); B=np.array([fit(X,rng.integers(0,len(P),len(P))) for _ in range(150)]).std(0); print(len(P),'asteroids'); [print('   %-32s %+.3f +- %.3f  (%.1f)'%(k,x,s,x/s)) for k,x,s in zip(names,b,B)]
s2=np.sin(np.radians(ob))**2; cols['lying pole sin2']=s2; cols['lying pole x long']=s2*(.75-ba)/.1; H=np.array([S0[p[0]][0] or np.nan for p in P])
base=['const','shape (b/a - 0.75)/0.1','lying pole sin2','lying pole x long']
show(base); show(base+['period 20-50 h','period 50-150 h','period over 150 h']); show(base+['period 20-50 h','period 50-150 h','period over 150 h','albedo under .045: ln(p/.045)','albedo .045-.10: ln','albedo over .12','ln(D/25)'])
print('share of table albedo under .035 among those under .10, by pole angle:',[(u,round(float((al[(ob>=u)&(ob<v)&(al<.1)]<.035).mean()),3),int(((ob>=u)&(ob<v)&(al<.1)).sum())) for u,v in ((0,30),(30,50),(50,70),(70,91))]); print('by shape:',[(u,round(float((al[(ba>=u)&(ba<v)&(al<.1)]<.035).mean()),3)) for u,v in ((0,.55),(.55,.7),(.7,.85),(.85,1.1))])
