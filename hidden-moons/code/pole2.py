import json,csv,numpy as np,glob,re
from lc import LC
S={};d={}
for q in ('ps1','ps2'):
    try: S.update(json.load(open(q+'_strict.json'))); d.update({x['n']:x for x in json.load(open(q+'_cv.json'))})
    except FileNotFoundError: pass
sp={int(r[0]):r for r in list(csv.reader(open('F:/Yark/dr4spin.csv')))[1:]}; eps=np.radians(23.4392911); M=np.array([[1,0,0],[0,np.cos(eps),-np.sin(eps)],[0,np.sin(eps),np.cos(eps)]])
def v(l,b): l,b=np.radians(float(l)),np.radians(float(b)); return M@np.array([np.cos(b)*np.cos(l),np.cos(b)*np.sin(l),np.sin(b)])
G=[];H=[]
for k,(same,a,b,Ps) in S.items():
    k=int(k); x=d[k]
    if not(same>=4 and b<.6*a and x['P']<150 and x['gap']>12) or k not in sp: continue
    r=sp[k]; s=float(r[1]); c=[float(np.sign(s)*v(r[i],r[i+1])@np.array(x['pole'])) for i in (2,7) if r[i]]
    try: L=float(LC[k]['P'])
    except Exception: L=np.nan
    ok=abs(abs(s)/L-1)<.01; (G if ok else H).append((k,x['P'],s,L,[round(np.degrees(np.arccos(np.clip(q,-1,1)))) for q in c],len(c)))
for nm,Z in (('spin of the brightness model right (equal to the light curve database within 1 %)',G),('not equal or not in the database',H)):
    print(nm,len(Z)); [print('  %6d orbit %.3f d spin %.3f h (database %s) angle orbit - spin direction %s'%(z[0],z[1],z[2],z[3],z[4])) for z in Z]; m=np.array([min(z[4]) for z in Z]); f=np.array([z[5] for z in Z])
    if len(m): p=1-np.prod(1) ; pr=[1-(1-(1-np.cos(np.radians(40)))/2)**q for q in f]; print('  within 40 deg: %d of %d, by chance expected %.1f'%((m<=40).sum(),len(m),sum(pr)),'median',np.median(m))
