from com import *
print('belt',belt.sum(),'with K',sum(i in K for i in n),'S>0 of D>20', (S[D>20]>0).mean(),(D>20).sum())
print('all',f(Q(belt))); 
for x,y in ((0,.025),(.025,.03),(0,.03),(.03,.035),(.035,.04),(.04,.045),(.045,.055),(.055,.07),(.07,.1),(.1,.2),(.2,.5)): print('al %.3f-%.3f'%(x,y),f(Q(belt&(al>=x)&(al<y))))
for x,y in ((0,5),(5,8),(8,12),(12,20),(20,50),(50,150),(150,1e5)): print('per',x,y,f(Q(belt&(per>=x)&(per<y))),'al>.045',f(Q(belt&(per>=x)&(per<y)&(al>.045))))
for x,y in ((0,.55),(.55,.7),(.7,.85),(.85,1.1)): print('ba',x,y,' '.join(f(Q(belt&(ba>=x)&(ba<y)&(obf>=u)&(obf<v))) for u,v in ((0,30),(30,50),(50,70),(70,91))))
print('ba>.9',f(Q(belt&(ba>.9))), 'ba>.9 al>.045',f(Q(belt&(ba>.9)&(al>.045))), 'by tilt',[f(Q(belt&(ba>.9)&(obf>=u)&(obf<v))) for u,v in ((0,30),(30,90))])
fr=lambda w:(np.nanmedian(w))
sl=belt&(per>50)&np.array([i in K for i in n]); no=belt&(per>5)&(per<20)&np.array([i in K for i in n])
for nm,v in dict(D=D,G=G,al=al,a=a,ph=ph,phlo=phlo,phhi=phhi,th=th,ob=obf,ba=ba,ca=ca,npt=npt,k=k,f2=f2,H=H,relerr=sS/D,s90=S90/D,perr=perr,ncl=ncl,arc=arc).items(): print('%-7s slow %.4g [%.4g %.4g]  normal %.4g [%.4g %.4g]'%(nm,*np.nanpercentile(v[sl],[50,16,84]),*np.nanpercentile(v[no],[50,16,84])))
print('flags slow',collections.Counter(flag[sl]).most_common(6),'norm',collections.Counter(flag[no]).most_common(6)); print('n slow',sl.sum(),'norm',no.sum(),'share of all DR4 per>50 in belt',(per[belt&np.isfinite(per)]>50).mean(),'over150',(per[belt&np.isfinite(per)]>150).mean(), 'retro slow',(sg[sl]<0).mean(),(sg[no]<0).mean())
print('dark share slow',(al[sl]<.04).mean(),'norm',(al[no]<.04).mean())
