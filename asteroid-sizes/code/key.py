"""key numbers of the size work again, with and without the asteroids whose light centre jitters (moon suspects)"""
import sys,json,collections,csv; sys.argv=['x']
from group import *
J=np.load('F:/Moons/jit.npy'); jit={int(r[0]):r[2]/(r[1]-7) for r in J}; print('jit: median %.2f, %d asteroids'%(np.median(list(jit.values())),len(jit)))
P0=[p for p in pre(TH=60.) if p[3]<3.6]; R={int(r[0]):abs(float(r[1] or 0)) for r in list(csv.reader(open('F:/Yark/dr4spin.csv')))[1:]}; K={int(k):v for k,v in json.load(open('cloud.json')).items()}; FIX={'Nugent+2016','Nugent+2015','Masiero+2012','Masiero+2020b','Masiero+2021','Masiero+2017','Usui+2011','Alí-Lagoa+2018'}; FIT={'Masiero+2011','Masiero+2014','Myhrvold+2022'}
for nm_,cut in (('all',1e9),('jitter under 1.8',1.8),('jitter under 1.3',1.3)):
    P=[p for p in P0 if jit.get(p[0],1)<cut]; h={p[0]:1/(1+(p[6]/110)**2) for p in P}; D={p[0]:p[1]*h[p[0]] for p in P}; al=np.array([p[4] for p in P]); per=np.array([R.get(p[0],0) or np.nan for p in P]); f=lambda w,x=D:'%.3f+-%.3f (%d)'%q(P,w,x); print('==',nm_,len(P)); print('albedo',' | '.join('%.3f-%.3f '%(x,y)+f((al>=x)&(al<y)) for x,y in ((0,.03),(.03,.035),(.035,.04),(.04,.045),(.045,.055),(.055,.07),(.07,.1),(.1,.2),(.2,.5)))); print('period',' | '.join('%d-%d '%(x,y)+f((per>=x)&(per<y)&(al>.045)) for x,y in ((2,5),(5,8),(8,12),(12,20),(20,50),(50,150),(150,5000))))
    for g,LS in (('fixed rule',FIX),('fitted',FIT)):
        s={}
        for n in D:
            v=[d for d,e,m,b,a in K.get(n,[]) if d and b in LS]
            if v and .4<np.median(v)/(D[n]/h[n])<2.5: s[n]=float(np.median(v))*h[n]
        a=q(P,[p[0] in s and R.get(p[0],0)>50 for p in P],s); b=q(P,[p[0] in s and 5<R.get(p[0],0)<20 for p in P],s); print('  %-10s slow %.3f+-%.3f (%d) normal %.3f+-%.3f (%d) ratio %.3f+-%.3f'%(g,*a,*b,a[0]/b[0],a[0]/b[0]*np.hypot(a[1]/a[0],b[1]/b[0])))
