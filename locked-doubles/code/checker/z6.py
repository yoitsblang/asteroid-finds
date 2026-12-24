"""which convex number is right? evaluate the new body with independent code, and trace the job 2 fit"""
from z3 import *
for n,m in ((6916,19667),(16941,23621)):
    _,edge,obl=CASES[n]; sp,h,D=sets(n,m,edge,obl); q=np.load(f'cx_{n}_{m}.npz'); x,G=q['x'],q['G']; clo=np.linalg.norm(x@G)/x.sum(); print('\n',n,'facets',(x>0).sum(),'closure |sum xG|/sum x %.4f'%clo)
    k=np.where(x>x.sum()*.02)[0]; print('  big facets (share, lon, lat):',[(round(float(x[i]/x.sum()),2),round(float(np.degrees(np.arctan2(G[i,1],G[i,0])))),round(float(np.degrees(np.arcsin(G[i,2]))))) for i in k[np.argsort(-x[k])]][:12])
    for j,d in enumerate(D):   # straight loop, no shared matrices
        O,S=rot(d['O'],d['ph']),rot(d['S'],d['ph']); L=np.zeros(len(O))
        for i in np.where(x>0)[0]: mu=O@G[i]; m0=S@G[i]; g=(mu>0)&(m0>0); L[g]+=x[i]*mu[g]*m0[g]*(.1+1/(mu[g]+m0[g]))
        w=1/d['e']; X=L[:,None] if d['al'] is None else np.c_[L,L*(d['al']-.3)]; c=np.linalg.lstsq(X*w[:,None],d['y']*w,rcond=None)[0]; r=(d['y']-X@c)*w; print('  set',j,'chi2 %.0f of %d'%((r**2).sum(),len(r)),'scale',np.round(c,3),'slope %.2f'%(c[1]/c[0] if len(c)>1 else 0),'latitudes earth %.0f..%.0f'%tuple(np.degrees(np.arcsin(d['O'][:,2])[[d['O'][:,2].argmin(),d['O'][:,2].argmax()]])))
    ch,x0,_=convexfit(D,[0,1,2]); print('  job 2 routine now:',np.round(ch),round(sum(ch)),'closure %.4f'%(np.linalg.norm(x0@G)/x0.sum()))
