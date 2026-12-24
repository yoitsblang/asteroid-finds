"""brightness of the pairs from the five ATLAS telescopes, from the archive of the Minor Planet Center (3 connections at most)"""
import sys,os,json,time,urllib.request,datetime as dt; from concurrent.futures import ThreadPoolExecutor
exec(open('F:/Lopside/mklist.py',encoding='utf8').read().split("if __name__=='__main__':")[0]); L=[o['u'] for o in O]; T0=time.time(); LIM=float(sys.argv[1]); ST={'T05','T08','M22','W68','R17'}
def f(n):
    p=f'F:/Lopside/atlas/{n}.json'
    if os.path.exists(p) or time.time()-T0>LIM: return None
    try:
        r=urllib.request.Request('https://data.minorplanetcenter.net/api/get-obs',data=json.dumps(dict(desigs=[str(n)],output_format=['ADES_DF'])).encode(),method='GET',headers={'Content-Type':'application/json','User-Agent':'asteroid-study/1.0'}); q=json.loads(urllib.request.urlopen(r,timeout=90).read()); q=q[0]['ADES_DF'] if isinstance(q,list) else q
        o=[[r['stn'],dt.datetime.fromisoformat(r['obstime'].replace('Z','+00:00')).timestamp()/86400+2440587.5,float(r['mag']),r.get('band')] for r in q if r.get('stn') in ST and r.get('mag') and r.get('obstime')]; json.dump(o,open(p,'w')); return n,len(q),len(o)
    except Exception as e: return n,repr(e)[:90]
with ThreadPoolExecutor(3) as ex:
    for r in ex.map(f,L):
        if r: print(*r,end=' | ',flush=True)
print('\nhave',sum(os.path.exists(f'F:/Lopside/atlas/{n}.json') for n in L),'of',len(L))
