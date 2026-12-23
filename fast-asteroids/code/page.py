"""Put the TESS verdicts into the public table and page. usage: page.py [final]"""
import pickle,csv,sys,re,collections
P='C:/Users/HP-Omen/Documents/Sky Hunt/release/fast-asteroids/'; T='F:/AsteroidPairs/tess/'; H={}
import os
if not os.path.exists(T+'harm_secure.pkl'): sys.exit('no harm_secure.pkl')
for k in ('secure','likely'): H.update(pickle.load(open(T+f'harm_{k}.pkl','rb')))
R=list(csv.DictReader(open(P+'fast_spinners.csv',encoding='utf8'))); K=[k for k in R[0] if not k.startswith('tess_')]
for r in R:
    n=int(r['number']); r['tess_result']=r['tess_spin_h']=r['tess_strength_z']=''
    if n not in H: r['tess_result']='not observed or too faint'; continue
    f,v,o=H[n]; b=max(o,key=lambda x:x['z']); m=max(x['z'] for x in o); L={'CONFIRMED':('confirmed',48),'three bumps':('three bumps per turn',72),'four bumps':('four bumps per turn',96),'half wave stronger':('half wave stronger: slower spin',96),'another wave':('another period is stronger',0),'seen, weak':('seen, weak',48),'no answer':('no answer',0)}[v]
    r['tess_result']=L[0]; r['tess_strength_z']='%.0f'%m
    if L[1]: r['tess_spin_h']='%.4f'%(L[1]/b['f'])
    if v=='another wave': b=max(o,key=lambda x:x['zb']); r['tess_strength_z']='%.0f'%b['zb']; r['tess_spin_h']='%.4f'%(48/b['fb'])
    if n in (106148,58958): pass
MC={106148:'472.4 (McNeill 2023)',58958:'11.576 (McNeill 2023)'}
for r in R:
    n=int(r['number'])
    if n in MC and MC[n].split()[0] not in r['published_spins_h']: r['published_spins_h']=(r['published_spins_h']+'; ' if r['published_spins_h'] else '')+MC[n]
w=csv.DictWriter(open(P+'fast_spinners.csv','w',newline='',encoding='utf8'),K+['tess_result','tess_spin_h','tess_strength_z']); w.writeheader(); w.writerows(R)
for g in ('secure','likely, exact spin unsure','clear rhythm, shape unsure'): print(g,collections.Counter(r['tess_result'] for r in R if r['grade']==g))
s=open(P+'README.md',encoding='utf8').read(); by={r['number']:r for r in R}; W={'confirmed':'yes','seen, weak':'weak','no answer':'no answer','not observed or too faint':'not seen'}
out=[]
for l in s.split('\n'):
    if l.startswith('| Number | Name | One spin') and 'TESS' not in l: l+=' TESS agrees |'
    elif re.match(r'\| \d+ \|',l) and l.count('|')==8 and l.split('|')[1].strip() in by: l+=' '+W[by[l.split('|')[1].strip()]['tess_result']]+' |'
    out.append(l)
s='\n'.join(out); s=s.replace('| S | Published spin, hours | TESS agrees |\n|---|---|---|---|---|---|---|\n','| S | Published spin, hours | TESS agrees |\n|---|---|---|---|---|---|---|---|\n'); open(P+'README.md','w',encoding='utf8',newline='\n').write(s)
