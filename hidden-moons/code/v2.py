import json,re,time,os,urllib.request,numpy as np
from circ import greatest
from blindp import PUB
d={}
for q in ('ps1_cv.json','ps2_cv.json'): pass
L2={}
for q in ('ps2_0.json','ps2_1.json'): L2.update(json.load(open(q)))
J=json.load(open('johnston.json')); K=[k for k in L2 if k in J and int(k) not in PUB]; print(len(K),'known doubles in list 2 without a look so far'); jt={int(r[0]):r for r in np.load('jit.npy')}
rows=[]
for k in K:
    f='lit/j%05d.html'%int(k)
    if not os.path.exists(f):
        try: b=urllib.request.urlopen(urllib.request.Request('https://www.johnstonsarchive.net/astro/astmoons/am-%05d.html'%int(k),headers={'User-Agent':'Mozilla/5.0 (compatible; research script)'}),timeout=20).read(); open(f,'wb').write(b)
        except Exception as e: print(k,'no page',repr(e)[:50]); time.sleep(1); continue
        time.sleep(1.05)
    h=re.sub(r'\s+',' ',re.sub(r'<[^>]+>',' ',open(f,encoding='latin-1').read())); m=re.search(r'orbital period P s : ([\d.]+)( &plusmn; ([\d.]+))? d \[(\S+?)\]',h)
    if not m or '*E' in m.group(4) or not m.group(2) and float(m.group(1))==round(float(m.group(1)),1): continue
    rows.append((k,float(m.group(1)),float(m.group(3) or 0),m.group(4)))
json.dump(rows,open('v2.json','w')); T=1900.
for k,P,e,src in rows:
    v=L2[k]; z=v["L"]
    if not z: continue
    left=(v['c0']-z[0][0])/(v['N']-12); gap=(z[0][0]-(z[1][0] if len(z)>1 else 0))/max(left,1); eq=[i+1 for i,x in enumerate(z[:6]) if abs(x[1]/P-1)<.01 or abs(1/x[1]-1/P)<1/T]; j=jt[int(k)]; g=greatest(v['D'],P); rms=j[14]; sig=np.sqrt(max(v['c0']/(v['N']-7)-1,0)/(v['c0']/(v['N']-7)))*rms; print('%6s D %.1f G %.1f jitter %.2f published %.4f+-%.4f [%s] mine %.4f gap %.1f place %s | possible %.2f km, jitter %.2f km'%(k,v['D'],v['G'],v['c0']/(v['N']-7),P,e,src,z[0][1],gap,eq or '-',g,sig*1.41))
