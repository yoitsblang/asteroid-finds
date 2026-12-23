"""Candidates that had not reached the page, confirmed by TESS -> extra_confirmed_by_tess.csv"""
import pickle,csv,json
H=pickle.load(open('F:/AsteroidPairs/tess/harm_left.pkl','rb')); PUB={93547:'7.9479 (2026)',16676:'11.568 (2026)',37114:'2.6371 (2026)',131271:'3.6423 (2026)',82942:'3.945 (2026)',120042:'2.1 (2019)',8051:'12.3902 (2020); 49.9717 (2025)'}
O=[]
for n,(f,v,o) in H.items():
    if v!='CONFIRMED': continue
    b=max(o,key=lambda x:x['z']); O.append((int(n),'%.4f'%(48/b['f']),'%.4f'%b['f'],'%.0f'%max(x['z'] for x in o),PUB.get(int(n),'none found')))
O.sort(key=lambda r:float(r[1])); w=csv.writer(open('C:/Users/HP-Omen/Documents/Sky Hunt/release/fast-asteroids/extra_confirmed_by_tess.csv','w',newline='')); w.writerow(['number','spin_h_two_bumps','brightness_waves_per_day','tess_strength_z','published_spins_h']); w.writerows(O); print(len(O),sum(r[4]=='none found' for r in O),'fastest',O[:4])
