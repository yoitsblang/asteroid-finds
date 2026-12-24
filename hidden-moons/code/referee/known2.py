from ref import *
# all known doubles with a published period: right or wrong by class, from the author's own files
PUB=eval(open('F:/Moons/blindp.py').read().split('PUB=')[1].strip()); d={}; s={}
for q in ('ps1','ps2'): d.update({x['n']:x for x in json.load(open('F:/Moons/%s_cv.json'%q))}); s.update({int(k):v for k,v in json.load(open('F:/Moons/%s_strict.json'%q)).items()})
for k in sorted(PUB,key=lambda k:-(d[k]['gap'] if k in d else 0)):
    if k in d: x=d[k]; print(k,'D %.1f'%x['D'],'gap %.0f left %.2f mine %.3f pub %.3f %s'%(x['gap'],x['left'],x['P'],PUB[k],'SAME' if abs(x['P']/PUB[k]-1)<.01 else 'DIFFERENT'),'strict',s[k][0] if k in s else '-','%.2f->%.2f'%(s[k][1],s[k][2]) if k in s else '')
