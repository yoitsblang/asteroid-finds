import json,csv,numpy as np
S=json.load(open('ps1_strict.json')); d={x['n']:x for x in json.load(open('ps1_cv.json'))}; sp={int(r[0]):r for r in list(csv.reader(open('F:/Yark/dr4spin.csv')))[1:]}; hd=open('F:/Yark/dr4spin.csv').readline().strip(); print(hd)
eps=np.radians(23.4392911); M=np.array([[1,0,0],[0,np.cos(eps),-np.sin(eps)],[0,np.sin(eps),np.cos(eps)]])
def v(l,b): l,b=np.radians(float(l)),np.radians(float(b)); return M@np.array([np.cos(b)*np.cos(l),np.cos(b)*np.sin(l),np.sin(b)])
A=[];B=[]
for k,(same,a,b,Ps) in S.items():
    k=int(k); x=d[k]; p=np.array(x['pole']); e=M.T@p; good=same>=4 and b<.6*a and x['P']<150 and x['gap']>12
    if good: B.append((k,np.degrees(np.arcsin(e[2])),x['known']))
    if k in sp and good:
        r=sp[k]; c=[]
        for i in (2,7):
            try: c.append(float(v(r[i],r[i+1])@p))
            except Exception: pass
        sg=np.sign(float(r[1])) if r[1] else 0
        if c: A.append((k,x['P'],x['gap'],c,sg,r[1],r[11])); print(k,'orbit %.4f d gap %.0f, ecl. lat of orbit pole %.0f, spin %s h, points %s, angle to spin poles'%(x['P'],x['gap'],np.degrees(np.arcsin(e[2])),r[1],r[11]),[round(np.degrees(np.arccos(np.clip(q,-1,1)))) for q in c],'(orbit error about 10-20)')
best=np.array([np.degrees(np.arccos(max(q[3]))) for q in A]); bn=np.array([np.degrees(np.arccos(np.clip(-min(q[3]),-1,1))) for q in A]); print(len(A),'with a spin pole; within 30 deg same sense',(best<30).sum(),'opposite sense',(bn<30).sum()); rng=np.random.default_rng(0); T=[]
P=[np.array(d[q[0]]['pole']) for q in A]
for _ in range(2000):
    pm=rng.permutation(len(A)); c=0
    for i,q in enumerate(A):
        r=sp[q[0]]; w=[v(r[a],r[a+1])@P[pm[i]] for a in (2,7) if r[a]]; c+=max(w)>np.cos(np.radians(30))
    T.append(c)
print('after swapping the orbits between asteroids: mean %.1f, greatest %d'%(np.mean(T),max(T))); b=np.array([x[1] for x in B]); print(len(B),'good; orbit poles: |ecl. lat| over 30:',(abs(b)>30).sum(),'(random: half)','over 60:',(abs(b)>60).sum(),'(random 13%)', 'north',(b>0).sum())
