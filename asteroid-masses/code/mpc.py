"""Public positions of one asteroid from the Minor Planet Center (their get-obs service), one at a time, kept on disk as compact rows of the CCD positions since 2013."""
import json,os,time,urllib.request,gzip
K=('obstime','ra','dec','rmsra','rmsdec','rmscorr','mag','band','astcat','stn','trksub','obsid')
def get(n,pause=.25):
    f='obs/%d/%d.json.gz'%(n//20000,n); 
    if os.path.exists(f): return json.load(gzip.open(f,'rt'))
    for t in range(4):
        try:
            r=urllib.request.Request('https://data.minorplanetcenter.net/api/get-obs',data=json.dumps({'desigs':[str(n)],'output_format':['ADES_DF']}).encode(),headers={'Content-Type':'application/json'},method='GET'); j=json.load(urllib.request.urlopen(r,timeout=90)); break
        except Exception as e:
            if t==3: raise
            time.sleep(4+6*t)
    L=[[q.get(k) for k in K] for q in j[0].get('ADES_DF') or [] if q.get('obstime') and q['obstime'][:4]>='2013' and q.get('ra')]; os.makedirs(os.path.dirname(f),exist_ok=True); json.dump(L,gzip.open(f,'wt')); time.sleep(pause); return L
