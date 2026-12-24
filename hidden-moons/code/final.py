"""final classes after the referee; cross-match with every published list"""
import json,csv,numpy as np,glob
from lc import LC
from mrows import S0
S={};d={};
for q in ('ps1','ps2'): S.update(json.load(open(q+'_strict.json'))); d.update({x['n']:x for x in json.load(open(q+'_cv.json'))})
C={z['number']:z for z in json.load(open('catalog.json'))}; J=json.load(open('johnston.json'))
DR4={}; FPR={}; DR3={}
for r in csv.DictReader(open('lit/dr4det.csv')): DR4.setdefault(int(r['number_mp']),[]).append(float(r['wobble_period']))
for l in open('lit/zen/FPR_343_binary_candidates_Zenodo.csv',encoding='utf8',errors='replace'):
    p=l.split(','); 
    if p[0].isdigit(): FPR.setdefault(int(p[0]),[]).append(float(p[10]) if p[10] not in('','nan') else None)
for l in open('lit/gm/Gaia_Binaries.dat'): p=l.split(); DR3.setdefault(int(p[0]),[]).append(float(p[1]))
TR={int(l.split(',')[0]) for l in open('lit/zen/FPR_Double_Trendy_zenodo.csv',encoding='utf8') if l.split(',')[0].isdigit()}
print('lists: DR4 %d, FPR %d, DR3 %d, trendy %d'%(len(DR4),len(FPR),len(DR3),len(TR)))
R={}
want=set(C)
for f in sorted(glob.glob('rows/*.npy')):
    X=np.load(f,mmap_mode='r'); n=np.array(X[:,0]).astype(int)
    for k in want&set(np.unique(n).tolist()): R.setdefault(k,np.array(X[n==k]))
ONE={26382}; out=[]
for k,z in C.items():
    if z['left']>=1.5: continue
    mk=float(np.median(R[k][:,4])); z['sep_mas']=z['a']*mk; z['size_known']=bool(S0.get(k) and S0[k][1]); z['cls']='A' if z['P']<10 and z['sep_mas']<60 and z['size_known'] else 'B'; z['dr4']=DR4.get(k); z['fpr']=FPR.get(k); z['dr3']=DR3.get(k); z['trend']=k in TR; z['lcdb']=LC.get(k,{}).get('bin',''); z['one']=k in ONE; out.append(z)
json.dump(out,open('final.json','w'))
for c in 'AB':
    o=[z for z in out if z['cls']==c]; n=[z for z in o if not z['known']]; f=[z for z in n if not(z['dr4'] or z['fpr'] or z['dr3'] or z['trend'] or z['lcdb'])]; print('class',c,len(o),'known doubles',len(o)-len(n),'| not known',len(n),'| of these on an earlier candidate list',len(n)-len(f),'(DR4 %d, FPR %d, DR3 %d, trendy %d, LCDB %d)'%(sum(bool(z['dr4']) for z in n),sum(bool(z['fpr']) for z in n),sum(bool(z['dr3']) for z in n),sum(z['trend'] for z in n),sum(bool(z['lcdb']) for z in n)),'| on no list',len(f)); print('   ',[z['number'] for z in f])
for z in out:
    if z['dr4'] or z['fpr'] or z['dr3'] or z['trend']: print(z['number'],z['cls'],'mine %.2f h'%(24*z['P']),'DR4',z['dr4'],'FPR',z['fpr'],'DR3',z['dr3'],'trend' if z['trend'] else '')
