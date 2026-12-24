import json,glob,collections,datetime as dt
R=json.load(open('match.json')); S={x['des']:x for x in json.load(open('sentry.json'))['data']}; tot=collections.Counter(); bad={}
for f in glob.glob('obs/*.json'):
    n=f[4:-5].replace('_',' '); q=[r for r in json.load(open(f)) if r.get('obsid') in R]; g=collections.defaultdict(list)
    for r in q:
        c,d,e=R[r['obsid']][1:]; t=dt.datetime.fromisoformat(r['obstime'].replace('Z','+00:00')).timestamp(); g[round((t-d)/2)].append((c,r['obstime'],r.get('subfmt'),r.get('notes'),r.get('mag')))
    for k,v in g.items():
        cs=sorted(x[0] for x in v); s='+'.join(cs); tot[s]+=1
        if s=='start': bad.setdefault(n,[]).append(v[0])
print(tot); 
for n,v in bad.items(): x=S[n]; print(n,'H',x['h'],'ip',x['ip'],'ps',x['ps_cum'],x['range'],'wrong',len(v),v[:2])
