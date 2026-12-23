"""Correction without any fitted number: position + mean star motion of the patch * (t - 2015.5). Average error of an asteroid over one year of nights, before and after."""
from lag3 import *
S=load(); print('station, year: asteroid-years | average Dec error, 68% size of the yearly average in RA, Dec, total | the same after the correction (mas)')
T=[]
for st in ('T05','T08','M22','W68','R17','X05'):
    v=S[st]; y=2000+(v[:,1]-2451545)/365.25; v=v[(y>=2024)&((v[:,8]==2)|(st=='X05'))]
    if len(v)<500: continue
    E,P,Z,ast,y=nightly(v,PMB,st); 
    for a0,a1 in ((2024,2025),(2025,2027)):
        w=(y>=a0)&(y<a1); k=ast[w]; u,ix=np.unique(k,return_inverse=True); c=np.bincount(ix); g=c>=8; f=lambda x:(np.bincount(ix,x[w])/c)[g]
        if g.sum()<20: continue
        b=[f(E[0]),f(E[1])]; q=[f(E[j]+P[j]*(y-2015.5)) for j in (0,1)] ; h=lambda r:np.percentile(np.hypot(*r),68); d=lambda x:np.percentile(abs(x),68)
        print(st,a0,g.sum(),'| Dec %+.0f, %.0f %.0f %.0f | Dec %+.0f, %.0f %.0f %.0f'%(np.median(b[1]),d(b[0]),d(b[1]),h(b),np.median(q[1]),d(q[0]),d(q[1]),h(q))); T.append((st,g.sum(),h(b),h(q)))
