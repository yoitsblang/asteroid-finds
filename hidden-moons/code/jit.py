from circ import *
import re,html,datetime
t=open('lit/jo.html',encoding='latin-1').read(); t=re.sub(r'<(script|style).*?</\1>','',t,flags=re.S); t=html.unescape(re.sub(r'<[^>]+>','\n',t)); t=re.sub(r'\s+',' ',t); mo={m:i+1 for i,m in enumerate('January February March April May June July August September October November December'.split())}; J={}
for m in re.finditer(r'\((\d+)\) ([^()]{2,60}?)\((?:(\d+) )?(?:([A-Z][a-z]+) )?((?:19|20)\d\d)\)',t):
    n=int(m.group(1)); d=(int(m.group(5)),mo.get(m.group(4) or '',6),int(m.group(3) or 15)); J[n]=min(J.get(n,d),d)
json.dump(J,open('johnston.json','w')); print(len(J),'numbered asteroids with known moons; since 2020:',sum(d[0]>=2020 for d in J.values()),'since 2025:',sum(d[0]>=2025 for d in J.values()))
out=[]
for f in sorted(glob.glob('rows/*.npy')):
    R=np.load(f); n=R[:,0].astype(int); b=np.nonzero(np.r_[True,n[1:]!=n[:-1]])[0]; e=np.r_[b[1:],len(R)]
    for i,j in zip(b,e):
        if j-i<20: continue
        r=R[i:j]; k=int(r[0,0]); D=dia(k); Q,y,V,s=base(r,D); T=r[:,1]; dt=np.diff(T); w=np.nonzero(dt<.3)[0]; a,c=y[w],y[w+1]; km=y*s/r[:,4]; g=np.cumsum(np.r_[0,dt>3]); nv=g[-1]+1; mad=np.median(abs(y))*1.4826; out.append((k,j-i,(y**2).sum(),D,r[0,17],r[0,18],np.median(s),np.median(r[:,4]),abs(y).max(),len(w),(a*c).sum(),((a*a+c*c)/2).sum(),((a-c)**2).sum()/2,nv,np.sqrt(np.mean(km**2)),mad))
o=np.array(out); u,ix=np.unique(o[:,0],return_index=True); o=o[ix]; np.save('jit.npy',o); print(len(o),'asteroids')
