"""pairs.csv + numbers for the page from cat.json (rule D)"""
import json,math,csv,pickle,glob,numpy as np,os
C=json.load(open('F:/Lopside/cat.json')); N=json.load(open('F:/Lopside/names.json')); D=json.load(open('F:/Rulers/sizes.json'))['d']; FC=json.load(open('F:/Lopside/fore0.json')) if os.path.exists('F:/Lopside/fore0.json') else {}
GL=open('F:/Moons/lit/dr4det.csv').read(); VS={1365,1722}; rho=lambda P,a:3*math.pi*a**3/(6.6743e-11*(P*3600)**2)/1000; O=[]
for o in C:
    u=o['u']; k=rho(o['P'],1); lo,hi=min(o['near']),max(o['near']); d=(D.get(str(u)) or [None,None])[1]; o.update(name=N.get(str(u),{}).get('name',f'({u})'),D=d,lo=lo,hi=hi,r1=rho(o['P'],lo),r2=rho(o['P'],hi),gaia=o['gaia'] or f',{u},' in GL,cls='very strong' if u in VS else o['cls']); O.append(o)
rank={'very strong':0,'probable':1,'possible':2,'open':3}; O.sort(key=lambda o:(rank[o['cls']],-o['m'])); NEW=[o for o in O if not o['known']]
if __name__=='__main__':
    with open('F:/Lopside/pairs.csv','w',newline='',encoding='utf8') as f:
        w=csv.writer(f); w.writerow('number,name,class,known_before,on_a_Gaia_candidate_list,turn_h,misfit_one_body,misfit_two_touching,misfit_two_apart,measurements,margin,distance_radii_low,distance_radii_high,smaller_to_bigger,density_low,density_high,diameter_km,TESS_months'.split(','))
        for o in O: w.writerow([o['u'],o['name'],o['cls'],'yes' if o['known'] else '','yes' if o['gaia'] else '','%.4f'%o['P'],o['one'],o['touch'],o['apart'],o['n'],'%.0f'%o['m'],o['lo'],o['hi'],'%.2f'%o['ratio'],'%.1f'%o['r1'],'%.1f'%o['r2'],o['D'] if o['D'] else '',o['tess']])
    from collections import Counter; print('new',Counter(o['cls'] for o in NEW),'known',Counter(o['cls'] for o in O if o['known'])); print([o['u'] for o in NEW if o['cls']=='probable']); print([o['u'] for o in NEW if o['cls']=='possible']); print('gaia list',[o['u'] for o in NEW if o['gaia']]); print('sizes',sorted(o['D'] for o in NEW if o['D'] and o['cls'] in('very strong','probable'))); print('turns',min(o['P'] for o in NEW if o['cls'] in('very strong','probable')),max(o['P'] for o in NEW if o['cls'] in('very strong','probable')))
    print('ratio',np.percentile([o['ratio'] for o in NEW if o['cls'] in('very strong','probable')],[10,50,90]))
