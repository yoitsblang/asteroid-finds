from com import *
L=dict(np.load('lists.npz')); rng=np.random.default_rng(5); alb=lambda d:1329**2/d**2*10**(-.4*H)
# dark: match for slow spin and poles
z=lambda x,w:(x-np.nanmean(x[w]))/np.nanstd(x[w])
w=belt&np.isfinite(obf)&np.isfinite(ba)&np.isfinite(per)&(al<.1)
bins=((0,.03),(.03,.035),(.035,.04),(.04,.045))
def reg(cols,d=D):
    e=np.sqrt((sS[w]/d[w])**2+.12**2); q=S[w]/d[w]; A=np.c_[np.ones(w.sum()),*[((al>=a_)&(al<b_))[w]*1. for a_,b_ in bins],*[c[w] for c in cols]]/e[:,None]; y=q/e; ok=np.ones(len(y),bool)
    for _ in range(3): x=np.linalg.lstsq(A[ok],y[ok],rcond=None)[0]; ok=abs(y-A@x)<4.5
    C=np.linalg.inv(A[ok].T@A[ok]); return x/x[0],np.sqrt(np.diag(C))/x[0]
for nm,c in (('raw',[]),('pole,b/a,slow',[np.sin(np.radians(obf))**2,ba-.7,(per>50)*1.]),('+ lnD,G',[np.sin(np.radians(obf))**2,ba-.7,(per>50)*1.,z(np.log(D),w),z(G,w)])):
    x,e=reg(c); print('dark bins against .045-.10,',nm,' '.join('%.3f+-%.3f'%(1+x[i],e[i]) for i in range(1,5)),'rest',np.round(x[5:],3))
# cross selection combined, independent telescopes
print('pick with one telescope, measure with another: own deficit, other-telescope deficit, both relative to the same at .045-.07')
own=[];
for A,Bs in (('Masiero+2011',('Usui+2011','Tedesco+2002a')),('Usui+2011',('Masiero+2011','Tedesco+2002a')),('Tedesco+2002a',('Masiero+2011','Usui+2011'))):
    for B in Bs:
        s=belt&np.isfinite(L[A])&np.isfinite(L[B]); p=alb(L[A]); c0=Q(s&(p>=.045)&(p<.07),L[A]); c1=Q(s&(p>=.045)&(p<.07),L[B])
        print(' %s -> %s'%(A,B),' | '.join('%.3f-%.3f own %s other %s'%(lo,hi,rat(Q(s&(p>=lo)&(p<hi),L[A]),c0),rat(Q(s&(p>=lo)&(p<hi),L[B]),c1)) for lo,hi in ((0,.03),(.03,.035),(.035,.04))))
# all heat lists say dark
al3=np.array([np.median([1329**2/d**2*10**(-.4*H[j]) for d,e,m,b,_ in K.get(i,[]) if d and m in ('NEATM','STM','TPM')] or [np.nan]) for j,i in enumerate(n)])
# prereg T2 lists only: fixed incl IRAS
def med(i,b_): v=[d for d,e,m,b,_ in K.get(i,[]) if d and b in b_ and m in('NEATM','STM')]; return float(np.median(v)) if v else np.nan
inK=np.array([i in K for i in n]); sl=belt&(per>50)&inK; no=belt&(per>5)&(per<20)&inK
for nm,b_ in (('fixed list as written beforehand (IRAS, Usui, Nugent x2, Masiero 17,20,21)',{'Tedesco+2002a','Usui+2011','Nugent+2015','Nugent+2016','Masiero+2017','Masiero+2020b','Masiero+2021'}),('page list',{'Nugent+2016','Nugent+2015','Masiero+2012','Masiero+2020b','Masiero+2021','Masiero+2017','Usui+2011','Alí-Lagoa+2018'}),('W1W2 only no 2012',{'Nugent+2016','Nugent+2015','Masiero+2020b','Masiero+2021','Masiero+2017'}),('AKARI Usui',{'Usui+2011'}),('IRAS',{'Tedesco+2002a'}),('AliLagoa',{'Alí-Lagoa+2018'})):
    d=np.array([med(i,b_) for i in n]); d=np.where(abs(np.log(d/D))<np.log(2.5),d,np.nan); A,B=Q(sl&np.isfinite(d),d),Q(no&np.isfinite(d),d); print(nm,f(A),f(B),rat(A,B))
d=D.copy(); A,B=Q(belt&(per>50)),Q(belt&(per>5)&(per<20)); print('table sizes, full sample',f(A),f(B),rat(A,B))
# without jitter: claim 4 & 1
c=f2<1.3
print('f2<1.3 b/a<.55',f(Q(belt&c&(ba<.55)&(obf<30))),f(Q(belt&c&(ba<.55)&(obf>70))),'b/a>.9',f(Q(belt&c&(ba>.9))))
# laws of physics: hist of table flags; a>5.6 rows in csv
r=list(csv.DictReader(open('../pub/sizes_from_light.csv'))); aa=np.array([float(x['a_au']) for x in r]); dl=np.array([float(x['listed_diameter_km']) for x in r]); lk=np.array([float(x['diameter_from_light_km']) for x in r]); print('csv a>5.6:',(aa>5.6).sum(),'max light',lk.max(),'min',lk.min(),'light>1000 km',(lk>1000).sum(),' numbers 1-4 & light',lk[:4]); nt_=np.array([x['note'] for x in r]); g=nt_==''; print('no note rows',g.sum(),'light/listed median',np.median((lk/dl)[g]),'light>1.5x',((lk/dl)>1.5)[g].sum())
print('no note selection 2 sigma: median ratio all vs noted; D 12-20:',np.median((lk/dl)[g&(dl<20)]),np.median((lk/dl)[(dl<20)]),(dl<20).sum(),(g&(dl<20)).sum())
