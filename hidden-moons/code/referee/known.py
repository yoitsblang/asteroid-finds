import json,sys
sys.path.insert(0,'F:/Moons'); from importlib import util
PUB=eval(open('F:/Moons/blindp.py').read().split('PUB=')[1].strip())
s={};d={};L={}
for q in ('ps1','ps2'):
    s.update({int(k):v for k,v in json.load(open('F:/Moons/%s_strict.json'%q)).items()}); d.update({x['n']:x for x in json.load(open('F:/Moons/%s_cv.json'%q))})
sec=[k for k,v in s.items() if v[0]>=4 and v[2]<.6*v[1] and d[k]['gap']>12]
print('strict tested',len(s),'secure',len(sec),'of these known doubles:',[k for k in sec if d[k]['known']])
sec1=[k for k in sec if d[k]['P']<150]; print('left/dof of secure over 1.5:',[(k,round(d[k]['left'],2)) for k in sec1 if d[k]['left']>1.5]); 
print('radius over greatest:',[(k,round(d[k]['rel'],2),round(d[k]['P'],1),d[k]['D']) for k in sec if d[k]['rel']>.9])
for k in sec:
    if k in PUB: P=d[k]['P']; print(k,'mine %.4f published %.4f ratio %.4f diff in 1/d %.5f gap %.0f left %.2f'%(P,PUB[k],P/PUB[k],1/P-1/PUB[k],d[k]['gap'],d[k]['left']))
print('periods of secure:',sorted(round(d[k]['P'],2) for k in sec)); 
# separation in arcsec
R=[]
for k in sec:
    D,P=d[k]['D'],d[k]['P']; a=(6.674e-11*2e12*3.14159/6*D**3*(P*86400)**2/39.478)**(1/3)/1e3; R.append((k,round(P,2),D,round(a),round(a/1.496e8/1.5*206265,3),round(a/D,1),round(d[k]['R']/D,2)))
print('n P D a(km) sep at 1.5 au (arcsec) a/D R/D'); [print(x) for x in sorted(R,key=lambda x:-x[4])[:25]]
print('sep>0.1" at 1.5 au:',sum(x[4]>.1 for x in R),' >0.06:',sum(x[4]>.06 for x in R),'of',len(R))
json.dump([int(k) for k in sec],open('sec.json','w'))
