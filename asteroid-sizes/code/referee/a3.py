"""published sizes only, no Gaia positions: fixed / fitted size ratio, slow against normal"""
from com import *
rng=np.random.default_rng(1)
import collections
cnt=collections.Counter((b,m) for v in K.values() for d,e,m,b,al_ in v); print(cnt.most_common(40))
def one(i,bibs): 
    v=[d for d,e,m,b,_ in K.get(i,[]) if d and b in bibs and m in ('NEATM','STM','TPM')]; return float(np.median(v)) if v else np.nan
FIXw=['Nugent+2016','Nugent+2015','Masiero+2020b','Masiero+2021','Masiero+2017','Masiero+2012']; 
L={b:np.array([one(i,{b}) for i in n]) for b in FIXw+['Usui+2011','Alí-Lagoa+2018','Tedesco+2002a','Ryan+2010','Masiero+2011','Masiero+2014','Myhrvold+2022','Hung+2022','Hanuš+2018a','MacLennan+2022b']}
L['WISEfix']=np.array([one(i,set(FIXw)) for i in n]); L['FIXall']=np.array([one(i,set(FIXw)|{'Usui+2011','Alí-Lagoa+2018'}) for i in n]); L['FIT']=np.array([one(i,{'Masiero+2011','Masiero+2014','Myhrvold+2022'}) for i in n])
sl=belt&(per>50); no=belt&(per>5)&(per<20)
def med(x): x=x[np.isfinite(x)&(abs(x)<np.log(2.5))]; b=[np.mean(rng.choice(x,len(x))) for _ in range(200)]; return x.mean(),np.std(b),np.median(x),1.2533*x.std()/np.sqrt(len(x)),len(x)
print('ln(list/M2011) slow-normal; mean and median')
for ref in ('Masiero+2011','Masiero+2014','FIT'):
    for b in L:
        if b==ref: continue
        x=np.log(L[b]/L[ref]); s,o=x[sl&np.isfinite(x)],x[no&np.isfinite(x)]
        if len(s)<30: continue
        A,B=med(s),med(o); print('%-16s/ %-13s slow %.3f (%d) normal %.3f (%d) => slow/normal mean %.3f+-%.3f  median %.3f'%(b,ref,np.exp(A[0]),A[4],np.exp(B[0]),B[4],np.exp(A[0]-B[0]),np.hypot(A[1],B[1]),np.exp(A[2]-B[2])))
print('Gaia q on identical asteroids (both fixed and fitted sizes)')
both=np.isfinite(L['FIXall'])&np.isfinite(L['FIT'])
for b in ('FIXall','WISEfix','FIT','Tedesco+2002a','Ryan+2010','Usui+2011','Alí-Lagoa+2018','Masiero+2011','Masiero+2014','Hung+2022'):
    A,B=Q(sl&np.isfinite(L[b]),L[b]),Q(no&np.isfinite(L[b]),L[b]); s=rat(A,B); A2,B2=Q(sl&both&np.isfinite(L[b]),L[b]),Q(no&both&np.isfinite(L[b]),L[b]); print('%-16s %s %s ratio %s | both: %s %s ratio %s'%(b,f(A),f(B),s,f(A2),f(B2),rat(A2,B2)))
x=np.log(L['FIXall']/L['FIT']); 
for u,v in ((2,5),(5,8),(8,12),(12,20),(20,50),(50,100),(100,200),(200,500),(500,1e5)):
    w=belt&(per>=u)&(per<v)&np.isfinite(x); m=med(x[w]); print('per %d-%d fixed/fitted %.3f+-%.3f median %.3f (%d)'%(u,v,np.exp(m[0]),m[1],np.exp(m[2]),m[4]))
np.savez('lists.npz',**L)
