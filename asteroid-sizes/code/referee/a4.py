from com import *
L=dict(np.load('lists.npz')); rng=np.random.default_rng(3); inK=np.array([i in K for i in n]); sl=belt&(per>50)&inK; no=belt&(per>5)&(per<20)&inK
def z_(x): return (x-np.nanmean(x[sl|no]))/np.nanstd(x[sl|no])
X=dict(lnD=z_(np.log(D)),G=z_(G),lnal=z_(np.log(al)),a=z_(a),ph=z_(ph),th=z_(np.log(th)),sinob=np.sin(np.radians(obf))**2-.3,ba=(np.nan_to_num(ba,nan=.7)-.7),npt=z_(np.nan_to_num(npt,nan=55)),k=z_(k),oneba=(ob>90)*1.-.5)
def reg(d,cols,w):
    s=w&np.isfinite(d)&(abs(np.log(d/D))<np.log(2.5))
    for c in cols: s&=np.isfinite(X[c])
    q=S[s]/d[s]; e=np.sqrt((sS[s]/d[s])**2+.12**2); A=np.c_[np.ones(s.sum()),sl[s],*[X[c][s] for c in cols]]/e[:,None]; y=q/e; ok=np.ones(len(y),bool)
    for _ in range(3): x=np.linalg.lstsq(A[ok],y[ok],rcond=None)[0]; ok=abs(y-A@x)<4.5
    b=[]; j=np.nonzero(ok)[0]
    for _ in range(300): t=rng.choice(j,len(j)); xx=np.linalg.lstsq(A[t],y[t],rcond=None)[0]; b.append(xx[1]/xx[0])
    return 1+x[1]/x[0],np.std(b),len(j),dict(zip(cols,np.round(x[2:]/x[0],3)))
for nm in ('FIXall','WISEfix','Usui+2011','Tedesco+2002a','FIT','Masiero+2011'):
    for cols in ([],['sinob','ba'],['lnD','G','lnal','a','ph','th'],['lnD','G','lnal','a','ph','th','sinob','ba','npt','k','oneba']):
        r=reg(L[nm],cols,sl|no); print('%-14s %-12s slow/normal %.3f+-%.3f (%d)'%(nm,len(cols),*r[:3]),r[3] if len(cols)>2 else '')
# pole distribution
for nm,w in (('slow',sl),('normal',no)): 
    h,_=np.histogram(obf[w],[0,10,30,50,70,90]); print(nm,'pole hist 0-10-30-50-70-90',np.round(h/h.sum(),3),'ba<.55 %.3f'%np.mean(ba[w]<.55))
for nm in ('FIXall','FIT'):
    for lab,c in (('upright <30',obf<30),('>50',obf>50),('ba>.7',ba>.7),('ba<.6',ba<.6),('al>.045',al>.045),('al>.045 & D<20',(al>.045)&(D<20)),('D>20',D>20),('retro',sg<0),('pro',sg>0),('flag0',flag==0),('flag8',flag==8),('npt>60',npt>60)):
        A,B=Q(sl&c,L[nm]),Q(no&c,L[nm]); print('  %-7s %-16s %s / %s = %s'%(nm,lab,f(A),f(B),rat(A,B)))
# table sizes from list pairs vs shape
x=np.log(L['FIXall']/L['FIT']); g=np.isfinite(x)&(abs(x)<.9)
for lab,c in (('ba>.7',ba>.7),('ba<.6',ba<.6),('G<17',G<17),('G>18',G>18),('D<16',D<16),('D>25',D>25),('dark',al<.04),('al>.12',al>.12),('a<2.7',a<2.7),('a>3',a>3)):
    s,o=x[sl&c&g],x[no&c&g]; print('  no Gaia: fixed/fitted slow/normal %-6s %.3f+-%.3f (%d,%d)'%(lab,np.exp(s.mean()-o.mean()),np.hypot(s.std()/len(s)**.5,o.std()/len(o)**.5),len(s),len(o)))
