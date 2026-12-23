import json,numpy as np,csv
L=json.load(open('final_list.json')); NM={d[0]:(d[1],d[2] or d[3] or '') for d in json.load(open('names.json'))['data']}; B=json.load(open('F:/Yark/bft.json')); C=B['cols']; D=B['d']; G=6.6743e-20; R=[]
for x in L:
    q=x['gm']/x['err']
    v=D.get(str(x['n'])) or [None]*len(C); dia=v[1]; de=v[2]; cx=v[C.index('taxonomy.complex')]; kg=x['gm']/G; ke=x['err']/G; rho=re=None
    if dia: V=np.pi/6*(dia*1e3)**3; rho=kg/V/1000; re=rho*np.hypot(1/q,3*(de or 0)/dia)
    j=x['jpl']; two=x['top']<.9
    if q<5: continue
    R.append(dict(number=x['n'],name=NM.get(str(x['n']),('',''))[0],GM_km3_s2='%.5f'%x['gm'],GM_error='%.5f'%x['err'],times_error='%.1f'%q,mass_1e18kg='%.4f'%(kg/1e18),mass_error='%.4f'%(ke/1e18),rule='two witnesses' if two else 'single flyby',largest_share_of_one_flyby='%.2f'%x['top'],main_small_asteroid=x['wit'][0][0],GM_gaia_only='%.4f'%x['gaia'][0],error_gaia_only='%.4f'%x['gaia'][1],GM_ground='%.4f'%x['ground'][0],error_ground='%.4f'%x['ground'][1],GM_JPL_2025='%.5f'%j[0] if j else '',error_JPL_2025='%.5f'%j[1] if j else '',diameter_km='%.1f'%dia if dia else '',diameter_error='%.1f'%de if de else '',type=cx or '',density_g_cm3='%.2f'%rho if rho else '',density_error='%.2f'%re if re else ''))
w=csv.DictWriter(open('pub/masses.csv','w',newline='',encoding='utf8'),list(R[0])); w.writeheader(); w.writerows(R); print(len(R),'masses',sum(r['rule']=='two witnesses' for r in R)); 
f=lambda r,k:float(r[k]) if r[k] else np.nan
for t in ('C','Ch','B','P','D','S','X','M','E','K','L','V'):
    s=[r for r in R if r['type']==t and f(r,'times_error')>8 and f(r,'density_error')/f(r,'density_g_cm3')<.25]
    if len(s)>2: d=np.array([f(r,'density_g_cm3') for r in s]); print(t,len(s),'median density %.2f, middle half %.2f to %.2f'%(np.median(d),*np.percentile(d,[25,75])))
for r in R:
    if r['number'] in (936,586,329,1952,169,283,674,455,16,22,87): print({k:r[k] for k in ('number','name','GM_km3_s2','times_error','diameter_km','diameter_error','type','density_g_cm3','density_error','GM_JPL_2025')})
sh=[r for r in R if r['error_JPL_2025'] and f(r,'GM_error')<f(r,'error_JPL_2025')/1.5]; print(len(sh),'sharper',[(r['number'],r['name'],'%.1f'%(f(r,'error_JPL_2025')/f(r,'GM_error'))) for r in sh])
