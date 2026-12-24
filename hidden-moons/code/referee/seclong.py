import json,csv,numpy as np
sec=json.load(open('sec.json')); d={x['n']:x for q in('ps1','ps2') for x in json.load(open('F:/Moons/%s_cv.json'%q))}; o=np.load('resreal.npy'); left={int(x[0]):x[4] for x in o}; sep={int(x[0]):x[9] for x in o}; rel={int(x[0]):x[5] for x in o}
PUB=eval(open('F:/Moons/blindp.py').read().split('PUB=')[1].strip())
P=np.array([d[k]['P'] for k in sec]); print('under 10 d',(P<10).sum(),'over 10 d',(P>10).sum()); 
core=[k for k in sec if d[k]['left']<1.5 and d[k]['rel']<1.2 and k!=5103]; print('with left<1.5 and radius<1.2:',len(core)); c2=[k for k in core if d[k]['P']<10 and sep[k]<60]; print('and P<10 d and separation<60 mas:',len(c2),c2,'known',[k for k in c2 if d[k]['known']])
sp={int(r[0]):r for r in list(csv.reader(open('F:/Yark/dr4spin.csv')))[1:]}; e=np.radians(23.4392911); M=np.array([[1,0,0],[0,np.cos(e),-np.sin(e)],[0,np.sin(e),np.cos(e)]])
def v(l,b): l,b=np.radians(float(l)),np.radians(float(b)); return M@np.array([np.cos(b)*np.cos(l),np.cos(b)*np.sin(l),np.sin(b)])
for nm,w in (('P<10 d',lambda k:d[k]['P']<10),('P>10 d',lambda k:d[k]['P']>10)):
    A=[];n2=[]
    for k in sec:
        if k in sp and w(k) and 2.1<abs(float(sp[k][1]))<4:
            r=sp[k]; s=np.sign(float(r[1])); c=[np.degrees(np.arccos(np.clip(s*v(r[i],r[i+1])@np.array(d[k]['pole'])/np.linalg.norm(d[k]['pole']),-1,1))) for i in (2,7) if r[i]]; A.append(min(c)); n2.append(len(c))
    A=np.array(A); print(nm,'DR4 spin 2.1-4 h:',len(A),'within 30 deg',(A<30).sum(),'chance %.1f'%sum(1-(1-.067)**q for q in n2),'within 40',(A<40).sum(),np.round(np.sort(A)))
