import sys,csv; sys.argv=['x']
from group import *
P=[p for p in pre(TH=60.) if p[3]<3.6]; R={int(r[0]):r for r in list(csv.reader(open('F:/Yark/dr4spin.csv')))[1:]}; P=[p for p in P if p[0] in R and R[p[0]][1] and R[p[0]][5]]
O={int(r[0]):r[1:4] for r in np.load('F:/Yark/normal.npy')}; e=np.radians(23.4392911)
h=np.array([1/(1+(p[6]/110)**2) for p in P]); D=np.array([p[1] for p in P]); al=np.array([p[4] for p in P]); per=np.array([abs(float(R[p[0]][1])) for p in P]); ba=np.array([float(R[p[0]][5]) for p in P]); tab={p[0]:p[1]*x for p,x in zip(P,h)}
ob=[]
for p in P:
    r=R[p[0]]; l,b=np.radians(float(r[2])),np.radians(float(r[3])); v=np.array([np.cos(b)*np.cos(l),np.cos(b)*np.sin(l),np.sin(b)]); v=np.array([v[0],v[1]*np.cos(e)-v[2]*np.sin(e),v[1]*np.sin(e)+v[2]*np.cos(e)]); ob.append(np.degrees(np.arccos(min(1,abs(v@O[p[0]])))) if p[0] in O else np.nan)
ob=np.array(ob); f=lambda w:'%.3f+-%.3f (%d)'%q(P,w,tab); print('with orbit axis',np.isfinite(ob).sum(),'share within 30 deg',np.nanmean(ob<30),'(chance 0.134)')
if __name__=='__main__':
    for nme,W in (('all albedos',al>0),('table albedo over .045',al>.045)):
        print(nme)
        for x,y in ((0,.55),(.55,.7),(.7,.85),(.85,1.1)): print('  b/a %.2f-%.2f'%(x,y),' | '.join('pole %d-%d deg %s'%(u,v,f(W&(ba>=x)&(ba<y)&(ob>=u)&(ob<v))) for u,v in ((0,30),(30,50),(50,70),(70,91))))
    print('period over 100 h:',' | '.join('pole %d-%d deg %s'%(u,v,f((per>100)&(ob>=u)&(ob<v))) for u,v in ((0,30),(30,50),(50,70),(70,91))))
