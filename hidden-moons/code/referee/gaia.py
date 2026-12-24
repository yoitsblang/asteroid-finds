import json,csv,sys,numpy as np,os; os.chdir('F:/Moons')
o=np.load('jit.npy'); J={int(k) for k in json.load(open('johnston.json'))}; n=o[:,0].astype(int); N,D,G,a=o[:,1],o[:,3],o[:,4],o[:,5]; c=o[:,2]/(N-7); P={int(r['number_mp']) for r in csv.DictReader(open('lit/dr4phys.csv'))}; kn=np.isin(n,list(J)); dr=np.isin(n,list(P)); w=(a>1.7)&(a<4.2)&(D<40)&(G<18)
k=(w&dr).sum(); idx=np.nonzero(w)[0]; top=idx[np.argsort(-c[idx])][:k]; print('G<18 D<40: Gaia list %d with %d known; the same number with most jitter: %d known; jitter over 2.5: %d with %d known; Gaia list also in jitter>2.5: %d; >1.8: %d'%(k,(w&dr&kn).sum(),kn[top].sum(),(w&(c>2.5)).sum(),(w&(c>2.5)&kn).sum(),(w&dr&(c>2.5)).sum(),(w&dr&(c>1.8)).sum()))
kk=w&kn; print('known doubles with jitter below 1.3 at G<18: %d of %d; brightness of Gaia list:'%((kk&(c<1.3)).sum(),kk.sum()),np.histogram(G[dr],[8,12,14,15,16,17,18,19,21]))
sec=json.load(open('referee/sec.json')); d={x['n']:x for q in('ps1','ps2') for x in json.load(open('%s_cv.json'%q))}; print('secure',len(sec),'known double',sum(k in J for k in sec),'in Gaia list',[k for k in sec if k in P],'new to both',sum(k not in J and k not in P for k in sec))
W={}
for r in csv.DictReader(open('lit/dr4det.csv')): W.setdefault(int(r['number_mp']),[]).append((float(r['wobble_period']),float(r['wobble_period_error']),float(r['p_value']),float(r['wobble_snr'])))
g=b=0
for k in sec:
    if k in W:
        q=W[k]; P0=d[k]['P']*24; r=min(q,key=lambda x:abs(np.log(x[0]/P0))); ok=abs(r[0]/P0-1)<.1; g+=ok; b+=not ok; print(k,'mine %.1f h'%P0,'Gaia windows',[(round(x[0],1),round(x[1],1),x[2]) for x in q],'OK' if ok else 'NO')
print('agree',g,'not',b)
gps=[k for k in d if d[k]['gap']>12]; print('any LCDB flag:'); sys.path.insert(0,'F:/Moons')
from lc import LC
print([(k,LC[k]['bin'],LC[k]['P'],LC[k]['notes']) for k in sec if k in LC and (LC[k]['bin'] or 'T' in LC[k]['notes'])])
print('sec with spin 2.1-4h: ',sum(1 for k in sec if k in LC and LC[k]['P'].strip('<> ') and 2.1<float(LC[k]['P'].strip('<> '))<4),'spin over 4:',[(k,LC[k]['P'],round(d[k]['P'],2)) for k in sec if k in LC and LC[k]['P'].strip('<> ') and float(LC[k]['P'].strip('<> '))>=4])
