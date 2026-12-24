"""controls: brightness matched; halves; sideways part"""
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): from dark3 import *
G=np.array([p[2] for p in P]); n_=np.array([p[0] for p in P]); Zi={int(z[0]):z for z in Z}; R=np.array([Zi[k] for k in n_])
lo=al<.035; md=(al>=.045)&(al<.07)
print('G bins: dark (<.035) | middle (.045-.07)')
for x,y in ((13,15.5),(15.5,16.5),(16.5,17.3),(17.3,18),(18,18.5),(18.5,20)):
    a=np.nonzero(lo&(G>=x)&(G<y))[0]; b=np.nonzero(md&(G>=x)&(G<y))[0]; f=lambda i:(Q(i),np.std([Q(rng.choice(i,len(i))) for _ in range(200)]),len(i)); print('  G %.1f-%.1f  %.3f+-%.3f (%d) | %.3f+-%.3f (%d)'%(x,y,*f(a),*f(b)))
th=R[:,13]*0+np.array([p[6] for p in P]); W=lambda v,s:(np.sum(v/s**2)/np.sum(1/s**2),1/np.sqrt(np.sum(1/s**2)))
print('median-free means of S/D by half and S90/D (discs under 25 mas)')
for nme,w in (('under .030',al<.03),('.030-.035',(al>=.03)&(al<.035)),('.035-.040',(al>=.035)&(al<.04)),('.040-.045',(al>=.04)&(al<.045)),('.045-.055',(al>=.045)&(al<.055)),('.055-.070',(al>=.055)&(al<.07)),('.07-.10',(al>=.07)&(al<.1))):
    k=w&(th<25)&np.isfinite(R[:,5:9]).all(1); s=lambda c:np.hypot(R[k,c]/R[k,13],.15); print('  %-10s %4d  even %.3f+-%.3f  odd %.3f+-%.3f  sideways %+.3f+-%.3f'%(nme,k.sum(),*W(R[k,5]/R[k,13],s(6)),*W(R[k,7]/R[k,13],s(8)),*W(R[k,3]/R[k,13],s(4))))
