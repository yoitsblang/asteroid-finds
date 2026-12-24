import glob
from com import *
RR=np.concatenate([np.load(x) for x in glob.glob('../rows/[ab]*.npy')]); rn=RR[:,0].astype(int); o=np.argsort(rn,kind='stable'); RR,rn=RR[o],rn[o]; u,s_=np.unique(rn,return_index=True); e_=dict(zip(u,zip(s_,np.r_[s_[1:],len(RR)])))
def nm(D): return (1.18,.43,.0249,.196) if D<30 else (1.12,.24,.0243,.156) if D<60 else (1.48,1.06,.0107,.335)
idx=np.nonzero(belt&(al>.045))[0]; rng=np.random.default_rng(1)
# per asteroid normal matrix for [S*h*D, S90, const(sign as scan), const time-odd?], orbit removed
P=[]; absorb=np.full(len(n),np.nan); inj=[]
for j in idx:
    i,k_=e_[n[j]]; r=RR[i:k_]; r=r[(D[j]*r[:,4]<60)&(r[:,16]>0)]
    if len(r)<14: continue
    p=nm(D[j]); w=1/np.sqrt((p[0]**2*r[:,2]+p[1]**2*r[:,3]+(p[2]*D[j]*r[:,4])**2+p[3]**2)*max(1,f2[j])); h=1/(1+(D[j]*r[:,4]/110)**2)
    A=r[:,8:14]*w[:,None]; q_,_=np.linalg.qr(A/np.sqrt((A**2).sum(0))); B=np.c_[r[:,14]*h*D[j],r[:,15]*h*D[j],np.ones(len(r)),r[:,5]]*w[:,None]; y=r[:,7]*w
    raw=(B[:,0]**2).sum(); y=y-q_@(q_.T@y); B=B-q_@(q_.T@B); absorb[j]=1-(B[:,0]**2).sum()/raw
    x=np.linalg.lstsq(B[:,[0,2]],y,rcond=None)[0]; res=y-B[:,[0,2]]@x; g_=abs(res)<4.5; gA=abs(y)<4.5
    P.append((j,B[g_].T@B[g_],B[g_].T@y[g_],B[gA].T@B[gA],B[gA].T@y[gA],(~g_).sum(),(~gA).sum()))
J=np.array([p[0] for p in P]); print('used',len(P),'share of the shift signal taken by the orbit: median %.2f, 16-84 %%: %.2f %.2f'%(np.nanmedian(absorb),*np.nanpercentile(absorb,[16,84])))
def grp(sel,cols,clipA=False):
    N=np.zeros((len(cols),)*2); Y=np.zeros(len(cols)); l=[]
    for p,g_ in zip(P,sel):
        if not g_: continue
        a_,b_=(p[3],p[4]) if clipA else (p[1],p[2]); a_=a_[np.ix_(cols,cols)]; b_=b_[cols]; ew=1/(1+.14**2*.7*a_[0,0]); N+=a_*ew; Y+=b_*ew; l.append((a_*ew,b_*ew))
    C=np.linalg.inv(N); x=C@Y; U=np.array([b-a@x for a,b in l]); V=C@(U.T@U)@C; return x,np.sqrt(np.diag(V)),len(l)
s2=lambda r,m=1:' '.join('%.3f+-%.3f'%(a,b) for a,b in zip(r[0],r[1]))+' (%d)'%r[2]
print('G bin: q alone | q + const | q + S90 | q+S90+const | author clip q+const')
for lo,hi in ((9,14),(14,15),(15,16),(16,17),(17,18),(18,18.7),(18.7,20)):
    w=(G[J]>=lo)&(G[J]<hi)
    if w.sum()>10: print(lo,hi,s2(grp(w,[0])),'|',s2(grp(w,[0,2])),'|',s2(grp(w,[0,1])),'|',s2(grp(w,[0,1,2])),'|',s2(grp(w,[0,2],True)))
ps=(per<50)
print('G bins restricted upright<40, b/a>.6, per<50')
for lo,hi in ((9,15.5),(15.5,17),(17,18),(18,18.7),(18.7,20)):
    w=(G[J]>=lo)&(G[J]<hi)&(obf[J]<40)&(ba[J]>.6)&ps[J]; print(lo,hi,s2(grp(w,[0,2])),'D med %.0f'%np.median(D[J][w]))
print('orbit share taken: q by absorb bins')
for lo,hi in ((0,.3),(.3,.5),(.5,.7),(.7,.85),(.85,1)):
    w=(absorb[J]>=lo)&(absorb[J]<hi)
    if w.sum()>20: print(lo,hi,s2(grp(w,[0,2])))
print('pole effect at fixed b/a .6-.8 by G'); 
for lo,hi in ((9,16),(16,17.5),(17.5,18.5),(18.5,20)):
    w=(G[J]>=lo)&(G[J]<hi)&(ba[J]>.6)&(ba[J]<.8); a_,b_=grp(w&(obf[J]<30),[0,2]),grp(w&(obf[J]>60),[0,2]); print(lo,hi,'upright %.3f+-%.3f (%d) lying %.3f+-%.3f (%d) ratio %.3f'%(a_[0][0],a_[1][0],a_[2],b_[0][0],b_[1][0],b_[2],a_[0][0]/b_[0][0]),'median b/a',np.median(ba[J][w]),'absorb',np.nanmedian(absorb[J][w&(obf[J]<30)]),np.nanmedian(absorb[J][w&(obf[J]>60)]))
