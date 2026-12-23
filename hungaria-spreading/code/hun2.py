import io,contextlib,numpy as np
with contextlib.redirect_stdout(io.StringIO()): from hun import *
import csv
print('(1) same slope measured in windows all over the belt (width of Hungaria, +-0.06 AU), small asteroids, any family or none'); a_=TT[:,1]; Dn=TT[:,3]; z=[];sl=[]
for c in np.arange(2.14,3.2,.04):
    w=(abs(a_-c)<.06)&(TT[:,2]>17.3); r=line(a_-c,TT[:,12],TT[:,13],w,boot=100); z.append(r[0]/r[1]); sl.append((c,r[0]*1e4,r[1]*1e4))
print('   slopes',' '.join('%.2f:%+.0f+-%.0f'%s for s in sl)); print('   in errors: mean %.2f scatter %.2f largest %.1f; error-weighted mean slope %+.1f'%(np.mean(z),np.std(z),np.max(np.abs(z)),sum(s[1]/s[2]**2 for s in sl)/sum(1/s[2]**2 for s in sl)))
print('(2) Hungaria, inside V: parts'); v,s=T3[:,12],T3[:,13]; G3=T3[:,2]; T3s=lambda w:line(da,v,s,ins&w)
med=np.median(G3[ins]); inc=np.array([ME[k][4] if k in ME else np.nan for k in n3]); ecc=np.array([ME[k][3] if k in ME else np.nan for k in n3])
for nm,w in (('brighter half',G3<med),('fainter half',G3>=med),('number even',n3%2==0),('number odd',n3%2==1),('inner side',da<0),('outer side',da>=0),('error under 5e-4',s<5e-4),('error over 5e-4',s>=5e-4),('sin i low',inc<np.nanmedian(inc[ins])),('sin i high',inc>=np.nanmedian(inc[ins])),('ecc low',ecc<np.nanmedian(ecc[ins])),('ecc high',ecc>=np.nanmedian(ecc[ins]))): print('   %-18s'%nm,g(T3s(w)))
for nm,q in (('eccentricity',ecc),('sin i',inc)): r=line(q-np.nanmedian(q[ins]),v,s,ins&np.isfinite(q)); print('   slope against %-13s %.1f errors'%(nm,r[0]/r[1]))
for cap in (2,3,4,8): w=ins&(abs(v/s)<cap); W=1/s[w]**2; X_=da[w];m=(W*X_).sum()/W.sum(); print('   cut at %d errors: slope %.1f'%(cap,1e4*(W*(X_-m)*v[w]).sum()/(W*(X_-m)**2).sum()))
wh=ins&(abs(v/s)<5); rng=np.random.default_rng(8); S0=T3s(np.ones(len(da),bool)); sh=[]
for _ in range(1000):
    p=rng.permutation(wh.sum()); W=1/s[wh]**2; X_=da[wh][p]; m=(W*X_).sum()/W.sum(); sh.append((W*(X_-m)*v[wh]).sum()/(W*(X_-m)**2).sum())
print('   shuffled 1000: mean %+.1f scatter %.1f, largest %.1f against real %.1f'%(1e4*np.mean(sh),1e4*np.std(sh),1e4*np.max(np.abs(sh)),1e4*S0[0]))
R={int(r[0]):r for r in list(csv.reader(open('dr4spin.csv')))[1:]}; sg=np.array([np.sign(float(R[k][1])) if k in R else 0 for k in n3])
print('(3) members with their own push over 4 errors: number, a - centre, push (1e-4), errors, listed spin'); k=np.nonzero(ins&(abs(v/s)>4))[0]; k=k[np.argsort(-abs(v/s)[k])]
for i in k[:30]: print('   %6d %+.3f  %+6.2f +- %.2f  %+.1f  %s  old %+.1f new %+.1f gaia %+.1f'%(n3[i],da[i],v[i]*1e4,s[i]*1e4,v[i]/s[i],{1:'forward',-1:'backward',0:'-'}[sg[i]],T3[i,8]/T3[i,9],T3[i,10]/T3[i,11],T3[i,6]/T3[i,7]))
kk=k[sg[k]!=0]; print('   push sign agrees with listed spin: %d of %d; with side of the family: %d of %d'%((np.sign(v[kk])==sg[kk]).sum(),len(kk),(np.sign(v[k])==np.sign(da[k])).sum(),len(k)))
