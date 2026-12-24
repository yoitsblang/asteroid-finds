from joint import *
for n,(_,e,o) in CASES.items():
    for m in models(n):
        sp,h,D=sets(n,m,e,o); print(n,'pole %.0f %.0f'%(sp.lam,sp.bet),'latitudes: edge-on sector Earth %.0f Sun %.0f, other sector Earth %.0f Sun %.0f'%tuple(np.degrees(np.arcsin(D[i][k][:,2].mean())) for i in (0,1) for k in ('O','S')))
