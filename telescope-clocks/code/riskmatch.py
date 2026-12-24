"""each old ZTF position of a listed object against ZTF's own exposure log"""
import json,glob,numpy as np,datetime as dt,collections
L=np.unique(np.concatenate([np.loadtxt(p,delimiter=',',skiprows=1,ndmin=2).reshape(-1,2) for p in glob.glob('F:/Yark/clock/ztflog/*.csv') if len(open(p).read(60))>30]),axis=0); print(len(L))
jd=lambda s:dt.datetime.fromisoformat(s.replace('Z','+00:00')).timestamp()/86400+2440587.5
C=collections.Counter(); R={}
for f in glob.glob('obs/*.json'):
    n=f[4:-5].replace('_',' ')
    for r in json.load(open(f)):
        if r.get('stn')!='I41' or not r.get('obstime') or not '2017-11'<r['obstime'][:7]<'2020-13': continue
        t=jd(r['obstime']); j=np.searchsorted(L[:,0],t+2/86400)-1; d=(t-L[j,0])*86400; e=L[j,1]; c='start' if abs(d)<2 else 'middle' if abs(d-e/2)<2 else 'end' if abs(d-e)<2 else 'inside' if 0<d<e else 'no picture'
        C[c,r.get('notes') or '-',r.get('subfmt')]+=1; R[r['obsid']]=(n,c,float(d),float(e))
json.dump(R,open('match.json','w'))
for k,v in sorted(C.items(),key=lambda x:-x[1]): print(k,v)
c=collections.defaultdict(collections.Counter); [c[v[0]].update([v[1]]) for v in R.values()]; print('objects with at least one start time:',sum(1 for v in c.values() if v['start']),'of',len(c))
