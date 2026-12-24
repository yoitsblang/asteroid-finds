"""final groups by rule E: rule D margin plus the ATLAS test. Builds pairs.csv"""
import json,csv,os; exec(open('F:/Lopside/mklist.py',encoding='utf8').read().split("if __name__=='__main__':")[0])
J=lambda p:json.load(open('F:/Lopside/'+p)) if os.path.exists('F:/Lopside/'+p) else {}
MX={**J('atlas/mix0_1.json'),**J('atlas/mixopen.json')}; GR=J('atlas/grade0_1.json'); SE=J('seasons.json'); FO=J('fore0.json'); CUT=J('atlas/nullsum.json').get('cut',65); AM=lambda u:(lambda g:min(g['mis']['one'],g['mis']['touch'])-g['mis']['apart'] if g else None)(GR.get(str(u))); yes=lambda q:q[0]>=.5 and q[0]>3*q[1]; no=lambda q:q[0]<.5 and q[0]<2*q[1]
HELD_BACK={9607} # the rule says strong; the separate check left it open (24 Dec 2026), so it is listed as probable
TA=J('tessalone.json')
def grp(o):
    a=MX.get(str(o['u'])); d={'very strong':2,'probable':2,'possible':1,'open':0}[o['cls']]
    if a is None: return 'open'
    y=yes(a['one']) and yes(a['touch']); n=no(a['one']) or no(a['touch'])
    if d==2 and (AM(o['u']) or 0)>CUT and not n and o['u'] not in HELD_BACK: return 'A'
    if (d==2 and not n) or (d==1 and y): return 'B'
    if d>=1 or y: return 'C'
    return 'open'
for o in O:
    o['grp']=grp(o); o['ta']=(TA.get(str(o['u'])) or {}); o['am']=AM(o['u']); a=MX.get(str(o['u'])) or {}; o['b1'],o['b2']=a.get('one'),a.get('touch'); g=GR.get(str(o['u'])) or {}; o['an'],o['anights'],o['ast'],o['aer']=g.get('n'),g.get('nights'),g.get('strength'),g.get('err'); o['sea']=(SE.get(str(o['u'])) or {}).get('seasons',[])
O.sort(key=lambda o:('ABC'.find(o['grp']) if o['grp']!='open' else 3,o['u'] not in VS,-(o['am'] or -99))); NEW=[o for o in O if not o['known']]; KN=[o for o in O if o['known']]
if __name__=='__main__':
    from collections import Counter; print('new',Counter(o['grp'] for o in NEW),'known',Counter(o['grp'] for o in KN))
    for g in 'ABC': print(g,[o['u'] for o in NEW if o['grp']==g],'known',[o['u'] for o in KN if o['grp']==g])
    A=[o for o in NEW if o['grp']=='A']; print('turns A',min(o['P'] for o in A),max(o['P'] for o in A),'sizes',sorted(o['D'] for o in A if o['D'])[::len(A)-1],'gaia list',[(o['u'],o['grp']) for o in NEW if o['gaia']],'TESS',sum(bool(o['tess']) for o in A)); w=lambda S,k:(sum(o[k][0]/o[k][1]**2 for o in S)/sum(1/o[k][1]**2 for o in S),sum(1/o[k][1]**2 for o in S)**-.5)
    for nm,S in(('A',A),('B',[o for o in NEW if o['grp']=='B']),('C',[o for o in NEW if o['grp']=='C']),('known',KN)): S=[o for o in S if o['b1']]; print(nm,len(S),'against one %.3f +- %.3f'%w(S,'b1'),'against touching %.3f +- %.3f'%w(S,'b2'))
    with open('F:/Lopside/pairs.csv','w',newline='',encoding='utf8') as f:
        c=csv.writer(f); c.writerow('number,name,group,known_before,on_a_Gaia_candidate_list,turn_h,misfit_one_body,misfit_two_touching,misfit_two_apart,measurements,margin,ATLAS_measurements,ATLAS_nights_with_foretold_loss,ATLAS_strength,ATLAS_strength_error,ATLAS_margin,ATLAS_apart_against_one,error,ATLAS_apart_against_touching,error,distance_radii_low,distance_radii_high,smaller_to_bigger,density_low,density_high,diameter_km,TESS_months,next_side_view,brightest_V'.split(','))
        F2=lambda x,k=2:'' if x is None else f'%.{k}f'%x
        for o in O: s=[q for q in o['sea'] if q[0]!=q[1]][:1] or o['sea'][:1]; c.writerow([o['u'],o['name'],o['grp'],'yes' if o['known'] else '','yes' if o['gaia'] else '','%.4f'%o['P'],o['one'],o['touch'],o['apart'],o['n'],'%.0f'%o['m'],o['an'] or '',o['anights'] or '',F2(o['ast']),F2(o['aer']),F2(o['am'],0),*(F2(x) for x in (o['b1'] or (None,None))),*(F2(x) for x in (o['b2'] or (None,None))),o['lo'],o['hi'],'%.2f'%o['ratio'],'%.1f'%o['r1'],'%.1f'%o['r2'],o['D'] or '',o['tess'],f'{s[0][0]} to {s[0][1]}' if s else '',s[0][2] if s else ''])
