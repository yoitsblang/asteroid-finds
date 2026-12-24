from com import *
from scipy.interpolate import RegularGridInterpolator as RG
L=dict(np.load('lists.npz')); rng=np.random.default_rng(5)
print('--- test P exactly as written: 0-30 against 60-90')
for nm,w in (('b/a<.7',ba<.7),('b/a>.85',ba>.85),('b/a<.55',ba<.55),('.7-.85',(ba>=.7)&(ba<.85))):
    A,B=Q(belt&w&(obf<30)),Q(belt&w&(obf>=60)); print(nm,f(A),f(B),'upright/lying',rat(A,B)); 
    for l in ('FIT','Usui+2011','WISEfix'):
        A,B=Q(belt&w&(obf<30),L[l]),Q(belt&w&(obf>=60),L[l]); print('     ',l,rat(A,B),A[2],B[2])
print('pole against listed size alone (no Gaia): list ratio by tilt'); x=np.log(L['FIT']/L['Usui+2011'])
for u,v in ((0,30),(30,60),(60,91)): s=x[belt&(obf>=u)&(obf<v)]; s=s[np.isfinite(s)]; print(u,v,'%.3f+-%.3f'%(np.exp(s.mean()),s.std()/len(s)**.5),'median albedo %.4f'%np.median(al[belt&(obf>=u)&(obf<v)]),'share albedo<.035 %.3f'%np.mean(al[belt&(obf>=u)&(obf<v)]<.035),'dark C-like only (al<.1) median',round(np.median(al[belt&(al<.1)&(obf>=u)&(obf<v)]),4))
print('splits of upright/lying (<30 / >60), all shapes')
for nm,w in (('npt<45',npt<45),('npt 45-65',(npt>=45)&(npt<65)),('npt>65',npt>65),('D<20',D<20),('D>35',D>35),('G<16',G<16),('G>18',G>18),('flag0',flag==0),('per 4-20',(per>4)&(per<20)),('prograde',sg>0),('retro',sg<0),('chi2<1.3',f2<1.3),('a<2.7',a<2.7),('a>3',a>3),('ph hi>24',phhi>24),('ph hi<21',phhi<21)):
    A,B=Q(belt&w&(obf<30)),Q(belt&w&(obf>=60)); print('  %-9s %s %s %s'%(nm,f(A),f(B),rat(A,B)))
T=np.load('../tilt.npy'); BA=np.array([.3,.4,.5,.6,.7,.8,.9,1.]); CB=np.array([.3,.4,.5,.6,.7,.8,.9,1.,1.1]); I=RG((BA,CB,np.radians(np.arange(0,91,15))),T,bounds_error=False,fill_value=None)
ok=np.isfinite(obf)&np.isfinite(ba)&belt; t=lambda cb:np.where(ok,I(np.c_[np.nan_to_num(np.clip(ba,.3,1),nan=.7),np.full(len(ba),cb),np.nan_to_num(np.radians(obf),nan=.5)]),np.nan)
t9=t(.89)
print('--- scale k after the egg model (should be ~0.91), by b/a, c/b=.89'); print('  all',f(Q(ok,D*t9)),' al>.045',f(Q(ok&(al>.045),D*t9)))
for u,v in ((0,.5),(.5,.6),(.6,.7),(.7,.8),(.8,.9),(.9,1.1)): w=ok&(ba>=u)&(ba<v)&(al>.045); print('  b/a %.1f-%.1f raw %s model factor %.3f k %s'%(u,v,f(Q(w)),np.nanmean(t9[w]),f(Q(w,D*t9))))
for l in ('FIT','Masiero+2011','Usui+2011','Alí-Lagoa+2018','WISEfix','Tedesco+2002a','Hung+2022'): w=ok&(al>.045)&(per<20); print('  scale of list',l,f(Q(w,L[l]*1.)),'round b/a>.85',f(Q(w&(ba>.85),L[l])))
def best(w,Dx=D):
    r=[]
    for c in np.arange(.5,1.11,.03):
        m=Dx*t(c); s=w&np.isfinite(m); e=np.sqrt((sS[s]/m[s])**2+.12**2); q=S[s]/m[s]; k_=(q/e**2).sum()/(1/e**2).sum(); g_=abs(q-k_)/e<5; r.append((np.minimum(((q-k_)/e)**2,25).sum(),c,k_))
    r=np.array(r); j=r[:,0].argmin(); p=np.polyfit(r[max(0,j-2):j+3,1],r[max(0,j-2):j+3,0],2); return -p[1]/2/p[0],1/np.sqrt(p[0]),r[j,2]
for nm,w in (('all',ok),('al>.045',ok&(al>.045)),('npt<45',ok&(npt<45)),('npt>65',ok&(npt>65))): print('c/b own fit',nm,'%.3f+-%.3f k %.3f'%best(w),'DR4 median c/b %.2f'%np.nanmedian((ca/ba)[w]))
