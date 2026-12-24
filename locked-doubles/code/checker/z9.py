from gn import *
for n,m in ((6916,19667),(6916,19668),(16941,23621),(16941,23622)):
    sp,h,D,Z,ed=setup(n,m); N=[len(d['y']) for d in D]; print('\n',n,'pole %.0f %.0f'%(sp.lam,sp.bet))
    E=pickle.load(open(f'z1_{n}.pkl','rb'))[1]; sc=lambda c:' '.join('%.0f'%v for v in c)+' = %.0f'%sum(c)
    zs={k:Z[k][ed] for k in ('O','S','ph')}
    for nm,B in (('edge-on TESS only',blocks(D[:1])),('TESS+Gaia',blocks(D)),('edge-on TESS + ZTF edge-on season',blocks(D[:1],Z,ed)),('TESS+Gaia+ZTF',blocks(D,Z))):
        x,c,ch,R,G,H=fit(B); r=onlyzp(Z,ed,mat(zs,G)@x); q=(r/Z['em'][ed])**2; i=E[ed]>.1
        print('  convex to %-34s chi2 %-28s | ZTF edge-on season with this body: %.0f of %d, loss points %.0f of %d, mean left there %+.3f'%(nm,sc(ch),q.sum(),ed.sum(),q[i].sum(),i.sum(),r[i].mean()-r[~i].mean()),'steps',len(H),flush=True); np.savez(f'gn_{n}_{m}_{nm[:4]}{len(B)}.npz',x=x,G=G)
    if m in (19667,23621,19668):
        F=pickle.load(open(f'F:/Lopside/referee/tess/{"pf_6916_19668_m" if m==19668 else MOD[n][1]}.pkl','rb'))
        for g,p,ch,a,pr in F:
            p=p.copy(); p[1]=g if g>0 else p[1]; L=PF.light(p,[zs|{'al':None}],36,None)[0][0]; r=onlyzp(Z,ed,L); q=(r/Z['em'][ed])**2; i=E[ed]>.1; print('  pair g %.1f to TESS+Gaia chi2 %.0f | ZTF edge-on season, not refitted: %.0f of %d, loss points %.0f of %d, mean left %+.3f'%(p[1],sum(ch),q.sum(),ed.sum(),q[i].sum(),i.sum(),r[i].mean()-r[~i].mean()),flush=True)
