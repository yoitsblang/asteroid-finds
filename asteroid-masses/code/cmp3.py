from solve2 import *
import solve2
Q2=load(); Q3=dict(Q2); N3={}
for f in sorted(glob.glob('ne3/*.pkl')): N3.update(pickle.load(open(f,'rb')))
print(len(Q2),'asteroids,',len(N3),'recomputed with the clock fault put right; missing in the first set',sum(n not in Q2 for n in N3)); Q3.update(N3); o={}
for nm,Q in (('before',Q2),('after',Q3)):
    m,s,M,b,R,C=glob_(Q,'all'); pr=GN+.002; sf=1/np.sqrt(np.maximum(1/s**2-1/pr**2,1e-30)); mf=m*sf**2/s**2; o[nm]=(mf,sf); w=(np.arange(N)>=NP)&(1-(s/pr)**2>.2); z=mf/sf; print(nm,'ghosts: mean %.2f scatter %.2f, 68%% %.2f, greatest %.1f'%(z[w].mean(),z[w].std(),np.percentile(abs(z[w]),68),abs(z[w]).max()),flush=True)
np.save('cmp3.npy',np.array([*o['before'],*o['after']])); a=np.arange(N)<NP; (m1,s1),(m2,s2)=o['before'],o['after']; G1,G2=GN+m1,GN+m2; g=a&(GN/s1>5); d=(m2-m1)/np.maximum(s1,s2); print(g.sum(),'masses over 5 errors: change in errors: median %.2f, 90%% %.2f, greatest %.2f; change in per cent median %.2f'%(np.median(abs(d[g])),np.percentile(abs(d[g]),90),abs(d[g]).max(),100*np.median(abs((G2-G1)/G1)[g])))
for i in np.nonzero(g)[0][np.argsort(-abs(d[g]))][:15]: print('  ',PN[i],'before %.5g+-%.2g after %.5g+-%.2g (%.2f errors)'%(G1[i],s1[i],G2[i],s2[i],d[i]))
for p in (1,2,4,10): i=int(np.nonzero(PN==p)[0][0]); print(p,'%.5f+-%.5f -> %.5f+-%.5f'%(G1[i],s1[i],G2[i],s2[i]))
