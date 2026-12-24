"""numbers for page and app, taken from the result files. mkpage.py REF CHECK"""
import pickle,glob,json,csv,re,sys,numpy as np
R={}
for f in glob.glob('F:/Lopside/ztf/farm*.pkl'):
    if 'big' in f: continue
    R.update({k:v for k,v in pickle.load(open(f,'rb')).items() if v is not None})
G=[v for v in R.values() if isinstance(v,dict)]; g=np.array([v['gain'] for v in G]); names={}
import gzip
KN=[761,1089,1313,4337,4492,16974,17365,29314,32230]; K=[R[u] for u in KN if isinstance(R.get(u),dict)]; kg=[v['u'] for v in K if v['gain']>40]
big=pickle.load(open('F:/Lopside/bigsh.pkl','rb'))[2]
V=dict(N=f'{len(G):,}',Q='%.0f'%(100*(g<30).mean()),KN=str(len(K)),KG=str(len(kg)),BIG=f'{7244:,}'); print(V,'median %.1f'%np.median(g),'known passing',kg,'over 40:',int((g>40).sum()))
P=sorted([v for v in G if v['gain']>40 and v['wrong']<v['gain']/3 and v['nights']>=3 and v['k']>=.4],key=lambda v:-v['gain'])
V['KG']=str(sum(v['u'] in KN for v in P)); print('known that pass the whole rule',V['KG'])
with open('F:/Lopside/candidates.csv','w',newline='') as f:
    c=csv.writer(f); c.writerow('number,turn_h,ztf_points,misfit_one_body,misfit_with_covers,gain,gain_at_wrong_moments,size_ratio,distance_in_radii,nights_with_loss,known_double_before'.split(','))
    for v in P: c.writerow([v['u'],round(v['P'],3),v['n'],round(v['C0']),round(v['C0']-v['gain']),round(v['gain']),round(v['wrong']),round(v['k'],2),round(v['a'],2),v['nights'],'yes' if v['u'] in KN else ''])
print(len(P),'candidates',[v['u'] for v in P]); json.dump(V,open('F:/Lopside/page_num.json','w'))
