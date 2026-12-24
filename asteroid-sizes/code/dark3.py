from group import *
P=[p for p in pre() if p[3]<3.6 and p[4]>0]; D=np.array([p[1] for p in P]); al=np.array([p[4] for p in P]); rng=np.random.default_rng(1)
N_=np.array([p[7] for p in P]); Y_=np.array([p[8] for p in P]); m=np.c_[D,np.ones(len(D))]; N_=N_*m[:,:,None]*m[:,None,:]; Y_=Y_*m
Sg=N_[:,0,0]-N_[:,0,1]**2/N_[:,1,1]; E=1/(1+.15**2*N_[:,0,0]*.7); N_=N_*E[:,None,None]; Y_=Y_*E[:,None]
def Q(i): 
    A=N_[i].sum(0); return np.linalg.solve(A,Y_[i].sum(0))[0]
def slope(sel,B=300):
    """non-linear fit q = q0 (albedo/0.045)^b on summed normal equations, by scanning b"""
    bs=np.linspace(-.6,1.4,201); x=np.log(al/.045)
    def fit(i):
        best=None
        W=np.exp(bs[:,None]*x[i][None,:]); a00=(W**2)@N_[i,0,0]; a01=W@N_[i,0,1]; a11=N_[i,1,1].sum(); y0=W@Y_[i,0]; y1=Y_[i,1].sum(); det=a00*a11-a01**2; q0=(a11*y0-a01*y1)/det; c=(a00*y1-a01*y0)/det; gain=q0*y0+c*y1; k=gain.argmax(); return bs[k],q0[k]
    i=np.nonzero(sel)[0]; v=np.array([fit(rng.choice(i,len(i))) for _ in range(B)]); b,q0=fit(i); return 'share %.2f+-%.2f, q at 0.045 %.3f+-%.3f (%d)'%(2*b,2*v[:,0].std(),q0,v[:,1].std(),len(i))
for nme,w in (('all D',D>0),('12-20',D<20),('20-35',(D>=20)&(D<35)),('35-100',D>=35)):
    print(nme,'| albedo under .045:',slope(w&(al<.045)),'| .045-.10:',slope(w&(al>=.045)&(al<.10)),'| over .12:',slope(w&(al>=.12)&(al<.5)))
print('mean albedo put right with q0 = 0.83')
for lo,hi in ((0,.025),(.025,.03),(.03,.035),(.035,.04),(.04,.045),(.045,.05),(.05,.06),(.06,.07),(.07,.085),(.085,.10)):
    i=np.nonzero((al>=lo)&(al<hi))[0]; q_=Q(i); b=np.std([Q(rng.choice(i,len(i))) for _ in range(300)]); m_=np.median(al[i]); print('  %.3f-%.3f (%4d): table %.4f, q %.3f+-%.3f, put right %.4f+-%.4f'%(lo,hi,len(i),m_,q_,b,m_*(.83/q_)**2,2*b/q_*m_*(.83/q_)**2))
