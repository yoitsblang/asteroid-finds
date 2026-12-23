"""For every Catalina exposure: catalogued stars/galaxies near the asteroid (offset, direction). usage: stars_near.py N DATE..."""
from wedge import *; import urllib.parse,io,csv
n=int(sys.argv[1]); I=sorted(images(n),key=lambda x:x['date'])
def cat(ra,dec,r=14/3600):
    u=f'https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/stack.csv?ra={ra:.5f}&dec={dec:.5f}&radius={r:.5f}&columns=[raStack,decStack,gPSFMag,rPSFMag,iPSFMag,rKronMag,iKronMag,primaryDetection]'
    for k in range(3):
        try: return list(csv.DictReader(io.StringIO(urllib.request.urlopen(u,timeout=60).read().decode())))
        except Exception as ex: err=ex; time.sleep(2)
    print('ERR',repr(err)[:100]); return []
def f(v):
    try: v=float(v); return v if 0<v<50 else np.nan
    except Exception: return np.nan
for d in sys.argv[2:]:
    D=[x for x in I if x['date'][:10]==d]
    if not D: print(d,'no pictures'); continue
    ra=np.mean([x['ra'] for x in D]); de=np.mean([x['dec'] for x in D]); R=cat(ra,de,(14+3600*max(np.hypot((x['ra']-ra)*np.cos(np.radians(de)),x['dec']-de) for x in D))/3600); print(d,len(D),'exposures, V %.1f, catalogue entries'%D[0]['vmag'],len(R))
    S={}
    for r in R:
        m=np.nanmin([f(r.get(k)) for k in ('rPSFMag','iPSFMag','rKronMag','iKronMag','gPSFMag')]) if r else np.nan
        if not np.isfinite(m): continue
        a,b=float(r['raStack']),float(r['decStack']); k=next((q for q in S if np.hypot((q[0]-a)*np.cos(np.radians(b)),q[1]-b)*3600<1),None)
        if k is None: S[(a,b)]=m
        else: S[k]=min(S[k],m)
    for (a,b),m in sorted(S.items(),key=lambda z:z[1]):
        o=[((a-x['ra'])*np.cos(np.radians(b))*3600,(b-x['dec'])*3600) for x in D]; r=[np.hypot(*q) for q in o]
        if min(r)<13: print('   mag %.1f'%m,' '.join('%.1f"@%.0f'%(np.hypot(*q),np.degrees(np.arctan2(*q))%360) for q in o))
