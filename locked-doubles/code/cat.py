"""final list by rule D from the axis-free fits: cat.py"""
import re,glob,json,os,pickle
R={}
for f in glob.glob('F:/Lopside/ztf/farm*.pkl'): R.update({k:v for k,v in pickle.load(open(f,'rb')).items() if isinstance(v,dict)})
jo=set(int(x) for x in re.findall(r'\((\d+)\)',open('F:/Moons/lit/jo.html',encoding='utf8',errors='replace').read()))
F={o['u']:o for o in json.load(open('F:/Lopside/sumfollow.json'))}; O=[]
for f in glob.glob('F:/Lopside/ztf/pf_*_1.txt'):
    u=int(re.search(r'pf_(\d+)_1',f)[1]); t=open(f).read(); A=re.findall(rf'^{u} (.*?)\s+all (\d+) of (\d+) \| (.*?) \| axis moved ([\d.]+)',t,re.M); S=re.findall(r'ratio ([\d.]+) long/short ([\d.]+) density ([\d.]+)',t)
    if not A: continue
    one=[int(a[1]) for a in A if a[0].startswith('ONE')]; to=[int(a[1]) for a in A if a[0].startswith('touch')]; ap=[(int(a[1]),float(a[0].split()[1]),a[3],float(a[4])) for a in A if a[0].startswith('apart')]
    if not(one and to and ap): continue
    b=min(ap); n=int(A[0][2]); r=[s for s in S][-len(ap):][ap.index(b)] if len(S)>=len(ap) else ('','',''); sc=max(1,b[0]/n); m=(min(one[0],to[0])-b[0])/sc; near=[x[1] for x in ap if x[0]<b[0]+15*sc]
    v=F.get(u,{}); O.append(dict(u=u,P=R.get(u,{}).get('P',v.get('P',0)),one=one[0],touch=to[0],apart=b[0],n=n,m=m,a=b[1],near=near,ratio=float(r[0] or 0),dens=float(r[2] or 0),parts=b[2],tess=len(re.findall(r'\b\d+ \d+/\d+',b[2])),known=u in jo,gaia=v.get('gaia',False),cls='probable' if m>=60 else 'possible' if m>=25 else 'open'))
O.sort(key=lambda o:-o['m']); json.dump(O,open('F:/Lopside/cat.json','w'))
if __name__=='__main__':
    for o in O: print(o['u'],'P %.1f'%o['P'],o['one'],o['touch'],o['apart'],'of',o['n'],'m %.0f'%o['m'],o['cls'],'a',o['near'],'k %.2f d %.1f'%(o['ratio'],o['dens']),o['parts'],'KNOWN' if o['known'] else '','GAIA' if o['gaia'] else '')
