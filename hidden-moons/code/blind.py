import json,re,html,glob
d=json.load(open('ps1_0.json')); rows=[]
for f in sorted(glob.glob('lit/j[0-9]*.html')):
    k=str(int(re.search(r'j(\d+)',f).group(1))); t=open(f,encoding='latin-1').read(); t=html.unescape(re.sub(r'<[^>]+>',' ',re.sub(r'</t[dr]>','|',t))); t=re.sub(r'\s+',' ',t)
    p=re.findall(r'(?:orbital period|period)[^|]*\|[^0-9|]*([\d.,]+)[^|]*\|?',t,re.I); q=[m.group(0)[:170] for m in re.finditer(r'orbital period.{0,160}',t,re.I)]; v=d.get(k)
    if not v: continue
    L=v['L']; left=(v['c0']-L[0][0])/(v['N']-12); gap=(L[0][0]-L[1][0])/max(left,1); rows.append((gap,k,left,[round(z[1],4) for z in L[:3]],q[:2]))
for r in sorted(rows,reverse=True): print('%s gap %.0f left %.2f mine %s | %s'%(r[1],r[0],r[2],r[3],' || '.join(r[4])))
