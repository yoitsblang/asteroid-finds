import json,csv,re,numpy as np
from lc import LC
F=json.load(open('final.json')); W={}
names={}
for l in open('lit/lcdb/lc_summary_pub.txt',encoding='latin-1').read().split('\n'):
    m=re.match(r'\s*(\d+)\s{1,4}\S?\s+(\S.{0,28})',l)
    if m: nm=l[10:40].strip(); names[int(m.group(1))]=nm
h=['number','name','class','known_double','earlier_candidate_list','period_d','period_error_d','swing_radius_km','swing_error_km','orbit_pole_ecl_lon','orbit_pole_ecl_lat','pole_error_deg','clearness_gap','jitter_before','noise_left','same_period_in_5_tries','hidden_visits_before','hidden_visits_after','diameter_km','G','passages','expected_distance_km','expected_distance_mas','spin_h','spin_source','remark']
def lists(z): return '; '.join(n for n,k in (('Gaia DR4','dr4'),('Liberato 2026','fpr'),('Liberato 2024','dr3'),('Liberato 2026 trend','trend')) if z[k])
RM={26382:'swing equals the spin, under 8 h: perhaps one lopsided body, not a moon',16941:'locked: spin equals orbit; small swing, perhaps one body',3626:'locked: spin equals orbit',3930:'locked: spin equals orbit',2786:'dips in TESS sector 48, two series, not understood',699:'doubtful dips in TESS sector 44',14379:'doubtful: orbit does not fit the spin axis, and no drop in Gaia brightness where expected',4875:'no dips in TESS sector 71',6905:'wave in TESS sectors 13, 45, 49',3514:'wave in TESS sector 92',6364:'dips and wave in TESS (sectors 46 and 17), same period',901:'wave in TESS sectors 42, 43',19235:'doubtful: no dips in TESS sector 31, where the moon should have crossed',6016:'known moon at 0.8888 d cannot cause this swing',5772:'known moon at 0.7492 d cannot cause this swing',2847:'known moon at 0.9902 d; does not fit',6186:'known moon at 0.5997 d cannot cause this swing',4350:'published period 1.0413',2871:'published period 1.7696',1626:'published period 2.138',2500:'published period 7.046 (as seen from the Earth)'}
F.sort(key=lambda z:(z['cls'],-z['gap']))
with open('pub/moons.csv','w',newline='',encoding='utf8') as f:
    w=csv.writer(f); w.writerow(h)
    for z in F:
        big=z['cls']=='A'; s=z['spin']; src='LCDB' if s else ''; 
        if not s and z['dr4spin']: s,src=round(z['dr4spin'],4),'Gaia DR4 (many are wrong)'
        w.writerow([z['number'],names.get(z['number'],''),z['cls'],'yes' if z['known'] else 'no',lists(z),'%.5f'%z['P'],'%.5f'%z['dP'],'%.2f'%z['R'],'%.2f'%z['dR'],'%.0f'%z['lon'],'%.0f'%z['lat'],'%.0f'%z['dpole'],'%.0f'%z['gap'],'%.2f'%z['jitter'],'%.2f'%z['left'],z['same'],'%.2f'%z['hid0'],'%.2f'%z['hid1'],'%.1f'%z['D'] if z['size_known'] else '','%.1f'%z['G'],z['passages'],'%.0f'%z['a'] if z['size_known'] else '','%.0f'%z['sep_mas'] if z['size_known'] else '',s or '',src,RM.get(z['number'],'')])
o=np.load('jit.npy'); J=json.load(open('johnston.json')); DR4={int(r['number_mp']) for r in csv.DictReader(open('lit/dr4det.csv'))}; E=DR4|{int(l.split(',')[0]) for f_ in ('FPR_343_binary_candidates_Zenodo.csv','FPR_Double_Trendy_zenodo.csv') for l in open('lit/zen/'+f_,encoding='utf8',errors='replace') if l.split(',')[0].isdigit()}|{int(l.split()[0]) for l in open('lit/gm/Gaia_Binaries.dat')}
from mrows import S0
c=o[:,2]/(o[:,1]-7); m=(c>2.5)&(o[:,4]<19)&(o[:,3]<40)&(o[:,5]>1.7)&(o[:,5]<4.2); ix=np.nonzero(m)[0]; ix=[i for i in ix if str(int(o[i,0])) not in J and LC.get(int(o[i,0]),{}).get('bin','') not in ('B','M','?')]; ix.sort(key=lambda i:-c[i]); fin={z['number']:z['cls'] for z in F}
with open('pub/suspects.csv','w',newline='',encoding='utf8') as f:
    w=csv.writer(f); w.writerow(['number','jitter','G','diameter_km','passages','swing_rms_km','a_au','on_earlier_candidate_list','orbit_here'])
    for i in ix: k=int(o[i,0]); w.writerow([k,'%.2f'%c[i],'%.1f'%o[i,4],'%.1f'%o[i,3] if S0.get(k) and S0[k][1] else '',int(o[i,1]),'%.2f'%o[i,14],'%.3f'%o[i,5],'yes' if k in E else 'no',fin.get(k,'')])
g=np.array([o[i,4] for i in ix]); e=np.array([int(o[i,0]) in E for i in ix]); print(len(ix),'suspects; G<18:',(g<18).sum(),'on earlier lists',e.sum(),'; G<18 on earlier',(e&(g<18)).sum())
A=[z for z in F if z['cls']=='A']; print(len(A),[names.get(z['number'],'')[:24] for z in A if not z['known']][:40])
