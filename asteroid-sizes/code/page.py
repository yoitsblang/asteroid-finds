"""all numbers of the public page, computed in one go into page.json (figure and text read them from there)"""
import sys,json,csv; sys.argv=['x']
import pole
from group import *
from pole import P,R,h,D,al,per,ba,ob,tab
K={int(k):v for k,v in json.load(open('cloud.json')).items()}; out={}; rng=np.random.default_rng(5)
P0=[p for p in pre(TH=60.) if p[3]<3.6]; h0=np.array([1/(1+(p[6]/110)**2) for p in P0]); D0=np.array([p[1] for p in P0]); a0=np.array([p[4] for p in P0]); t0={p[0]:p[1]*x for p,x in zip(P0,h0)}; p0=np.array([abs(float(R[p[0]][1])) if p[0] in R and R[p[0]][1] else np.nan for p in P0]); num=np.array([p[0] for p in P0]); fin=lambda r:[float(r[0]),float(r[1]),int(r[2])]
E=[(0,.03),(.03,.035),(.035,.04),(.04,.045),(.045,.055),(.055,.07),(.07,.1),(.1,.2),(.2,.5)]; out['bins']=E; out['albedo']=[fin(q(P0,(a0>=x)&(a0<y),t0)) for x,y in E]
sim=[]
for err in (.08,.10,.12):
    e=rng.normal(0,err,(400,len(a0))); a1=a0*np.exp(-2*e); r=np.exp(-e); v=[float(r[(a1>=x)&(a1<y)].mean()) for x,y in E]; sim.append([z/v[4] for z in v])
out['sorting']=dict(zip(('8','10','12'),sim))
WISE=['Nugent+2016','Nugent+2015','Masiero+2020b','Masiero+2021','Masiero+2017']; FITS=['Masiero+2011','Masiero+2014','Myhrvold+2022']; NM={'Nugent+2016':'WISE 2016','Nugent+2015':'WISE 2015','Masiero+2020b':'WISE 2020','Masiero+2021':'WISE 2021','Masiero+2017':'WISE 2017','Masiero+2012':'WISE 2012','Usui+2011':'AKARI 2011','Alí-Lagoa+2018':'AKARI 2018','Tedesco+2002a':'IRAS 2002','Masiero+2011':'WISE 2011','Masiero+2014':'WISE 2014','Myhrvold+2022':'WISE again 2022'}
def L(bibs): 
    o={}
    for n,x in zip(num,D0):
        v=[d for d,e,m,b,_ in K.get(int(n),[]) if d and b in bibs and m in ('NEATM','STM','TPM')]
        if v and .4<np.median(v)/x<2.5: o[int(n)]=float(np.median(v))
    return o
H=dict(zip(num.tolist(),h0)); slow,norm=p0>50,(p0>5)&(p0<20)
def ratio(bibs):
    T=L(bibs); s={n:x*H[n] for n,x in T.items()}; i=np.array([int(n) in s for n in num]); a,b=q(P0,slow&i,s),q(P0,norm&i,s); return [a[0]/b[0],a[0]/b[0]*float(np.hypot(a[1]/a[0],b[1]/b[0])),int(a[2]),int(b[2])]
out['slow']={NM[b]:ratio([b]) for b in NM}; out['slow']['rule: all fixed lists']=ratio(WISE+['Usui+2011','Tedesco+2002a']); out['slow']['all fixed without IRAS']=ratio(WISE+['Usui+2011']); out['slow']['fitted lists']=ratio(FITS); out['slow']['listed size (SsODNet best)']=(lambda a,b:[a[0]/b[0],a[0]/b[0]*float(np.hypot(a[1]/a[0],b[1]/b[0])),int(a[2]),int(b[2])])(q(P0,slow,t0),q(P0,norm,t0))
F=L(FITS)
def nog(bibs):
    T=L(bibs); x=np.array([np.log(T[n]/F[n]) if n in T and n in F else np.nan for n in num.tolist()]); g=np.isfinite(x)&(abs(x)<.9); s,o=x[g&slow],x[g&norm]; return [float(np.exp(s.mean()-o.mean())),float(np.hypot(s.std()/len(s)**.5,o.std()/len(o)**.5)*np.exp(s.mean()-o.mean())),len(s),len(o)] if len(s)>30 and len(o)>30 else None
out['nogaia']={NM[b]:nog([b]) for b in NM if b not in FITS}; out['nogaia']['Hung 2022 (full heat model)']=nog(['Hung+2022']); out['nogaia']['all fixed lists of the rule']=nog(WISE+['Usui+2011','Tedesco+2002a'])
W=al>.045; B=[(0,30),(30,50),(50,70),(70,91)]; out['pole']={k:[fin(q(P,w&(ob>=u)&(ob<v),tab)) for u,v in B] for k,w in (('Long (b/a under 0.7)',W&(ba<.7)),('Nearly round (over 0.85)',W&(ba>=.85)))}; out['pole2']={k:[fin(q(P,w&(ob>=u)&(ob<v),tab)) for u,v in ((0,30),(60,91))] for k,w in (('Long',W&(ba<.7)),('Round',W&(ba>=.85)))}
out['round']=fin(q(P,W&(ba>=.9),tab)); out['all']=fin(q(P,W,tab)); json.dump(out,open('page.json','w'),indent=1)
for k,v in out.items(): print(k); [print('   ',a,b) for a,b in v.items()] if isinstance(v,dict) else print('   ',v)
