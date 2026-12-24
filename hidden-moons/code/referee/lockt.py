import sys; sys.path.insert(0,'F:/Moons/referee')
from ref import *
import csv; sys.path.insert(0,'F:/Moons'); os.chdir('F:/Moons')
from lc import LC
sp={int(r[0]):r for r in list(csv.reader(open('F:/Yark/dr4spin.csv')))[1:]}; d={}
for f in ['ps1_0.json','ps2_0.json','ps2_1.json']: d.update(json.load(open(f)))
print('n D P(h) a/D (density 2, q=.53) a/(r1+r2) R/D +- | R/greatest | R as share of a touching pair limit | DR4 b/a | LCDB amp, bin | jitter left gap')
for n in [873,3420,3139,2531,26382,4585,1805,16941,1313,2316,5084,1058,3457,761,3581,3626,1965,7065,3930,5780,7138,6734]:
    v=d.get(str(n)); 
    if not v: print(n,'-'); continue
    z=v['L'][0]; D=v['D']; q=.53; d1=D/np.sqrt(1+q*q); a=amax(D,z[1])[0]/.0897; s=(d1+q*d1)/2; L=v['L']; left=(v['c0']-z[0])/(v['N']-12); gap=(L[0][0]-L[1][0])/max(left,1)
    print('%6d %.1f %.2f | %.2f %.2f | %.3f+-%.3f | %.2f | %.2f | %s | %s | %.1f %.2f %.0f'%(n,D,24*z[1],a/D,a/s,z[2]/D,z[2]*z[3]/D,z[2]/amax(D,z[1])[0],z[2]/(.0897*s),sp[n][5][:5] if n in sp else '-',(LC[n]['amp'],LC[n]['bin'],LC[n]['P']) if n in LC else '-',v['c0']/(v['N']-7),left,gap))
W=json.load(open('tess/wave.json')); print('TESS dip test as written:',[(k,x['dip'].__round__(1),x['diprank'],'wave rank',x['rank']) for k,x in W.items() if x])
