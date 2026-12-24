import json,urllib.request,urllib.parse,datetime as dt,time
def obs(n): 
    q=json.loads(urllib.request.urlopen(urllib.request.Request('https://data.minorplanetcenter.net/api/get-obs',data=json.dumps(dict(desigs=[n],output_format=['ADES_DF'])).encode(),method='GET',headers={'Content-Type':'application/json','User-Agent':'research script'}),timeout=90).read())[0]['ADES_DF']; return [r for r in q if r.get('stn')=='I41']
for n in ('1036','7304'):
    z=sorted(obs(n),key=lambda r:r['obstime']); a=[r for r in z if '2017-12'<r['obstime']<'2020-12-29']; b=[r for r in z if '2020-12-29'<r['obstime']<'2023']; 
    for r in a[::max(1,len(a)//6)][:6]+b[::max(1,len(b)//6)][:6]:
        t=dt.datetime.fromisoformat(r['obstime'].replace('Z','+00:00')); jd=t.timestamp()/86400+2440587.5; w=f'obsjd>{jd-.0012:.6f} AND obsjd<{jd+.0012:.6f}'
        u='https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci?'+urllib.parse.urlencode(dict(POS=f"{r['ra']},{r['dec']}",WHERE=w,COLUMNS='obsdate,obsjd,exptime,filtercode,field',CT='csv'))
        try: s=urllib.request.urlopen(u,timeout=100).read().decode().strip().split('\n')
        except Exception as e: print(n,r['obstime'],repr(e)[:100]); continue
        if len(s)<2: print(n,r['obstime'],'no public image'); continue
        h=s[0].split(','); v=dict(zip(h,s[1].split(','))); o=dt.datetime.fromisoformat(v['obsdate'].split('+')[0].strip().replace(' ','T')).replace(tzinfo=dt.timezone.utc); print(n,'reported',r['obstime'],'| ZTF image start',v['obsdate'],'exposure',v['exptime'],'s | reported minus start %+.1f s'%(t-o).total_seconds(),flush=True); time.sleep(1.5)
