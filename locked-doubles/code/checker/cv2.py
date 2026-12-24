from joint import *
for n,(_,edge,obl) in CASES.items():
    for m in models(n):
        sp,h,D=sets(n,m,edge,obl); rms=lambda:' '.join('%.1f%%'%(100*np.sqrt(np.mean((d['y']-d['cx'])**2))) for d in D)
        for use,nm in (([0],'edge-on alone'),([0,1,2],'all')): ch,x,G=convexfit(D,use); print(n,'pole %.0f %.0f'%(sp.lam,sp.bet),'convex',nm,'chi2',' '.join('%.0f'%c for c in ch),'total %.0f'%sum(ch),'rms',rms(),'lowest %.2f seen %.2f'%(D[0]['cx'].min(),D[0]['y'].min()),flush=True)
