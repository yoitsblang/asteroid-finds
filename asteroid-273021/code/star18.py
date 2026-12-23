import sys; sys.path.insert(0,'F:/AsteroidPairs/comet'); sys.argv=['x','273021']; import numpy as np,urllib.request,urllib.parse,csv,io; from look import get,S,day
A,Z,e=get(273021)
for d in ('2018-05-16','2013-10-12'):
    i=[k for k in range(len(e)) if day(A['t'][k])==d and S[A['s'][k]]=='G96']; T=A['t'][i]; print(d,'readings',np.round(e[i],2),'times',np.round((T-T.min())*1440,0),'min')
    q={'format':'text','COMMAND':"'273021;'",'OBJ_DATA':'NO','MAKE_EPHEM':'YES','EPHEM_TYPE':'OBSERVER','CENTER':"'G96'",'TLIST':' '.join("'%.6f'"%x for x in T),'QUANTITIES':"'1,9'",'ANG_FORMAT':'DEG','CSV_FORMAT':'YES'}
    L=[[float(v) for v in l.split(',')[3:6]] for l in urllib.request.urlopen('https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode(q),timeout=40).read().decode().split('$$SOE')[1].split('$$EOE')[0].strip().split('\n')]; ra,de=np.mean([l[0] for l in L]),np.mean([l[1] for l in L]); print('  V',L[0][2])
    R=list(csv.DictReader(io.StringIO(urllib.request.urlopen(f'https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv?ra={ra}&dec={de}&radius=0.008&nDetections.gte=2&columns=[raMean,decMean,rMeanPSFMag,iMeanPSFMag,gMeanPSFMag]',timeout=50).read().decode())))
    for r in R:
        a,b=float(r['raMean']),float(r['decMean']); o=[np.hypot((a-l[0])*np.cos(np.radians(de)),b-l[1])*3600 for l in L]
        if min(o)<9: print('   star r %s i %s distance'%(r['rMeanPSFMag'],r['iMeanPSFMag']),np.round(o,1))
