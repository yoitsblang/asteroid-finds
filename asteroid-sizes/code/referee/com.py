import numpy as np,json,csv,collections
M=np.load('F:/Rulers/referee/mine.npy'); 
n,S,sS,S_nc,S8,s90,S90,k,f2,th,ph,phlo,phhi,D,dD,al,G,a,H,ncl=M.T; n=n.astype(int)
R={int(r[0]):r for r in list(csv.reader(open('F:/Yark/dr4spin.csv')))[1:]}
g=lambda i,j:(float(R[i][j]) if i in R and R[i][j] not in ('','nan') else np.nan)
per=np.array([abs(g(i,1)) for i in n]); ba=np.array([g(i,5) for i in n]); ca=np.array([g(i,6) for i in n]); npt=np.array([g(i,11) for i in n]); flag=np.array([g(i,10) for i in n]); perr=np.array([g(i,4) for i in n]); arc=np.array([g(i,14) for i in n])
sg=np.array([np.sign(g(i,1)) for i in n])
O={int(r[0]):r[1:4] for r in np.load('F:/Yark/normal.npy')}; e_=np.radians(23.4392911); ob=np.full(len(n),np.nan); incl_ecl=np.full(len(n),np.nan)
for i,m in enumerate(n):
    if m in O and np.isfinite(g(m,3)):
        l,b=np.radians(g(m,2)),np.radians(g(m,3)); v=np.array([np.cos(b)*np.cos(l),np.cos(b)*np.sin(l),np.sin(b)]); incl_ecl[i]=90-abs(g(m,3)); v=np.array([v[0],v[1]*np.cos(e_)-v[2]*np.sin(e_),v[1]*np.sin(e_)+v[2]*np.cos(e_)]); ob[i]=np.degrees(np.arccos(np.clip(v@O[m],-1,1)))
obf=np.minimum(ob,180-ob)
K={int(q):v for q,v in json.load(open('F:/Rulers/cloud.json')).items()}
tx=[ (json.loads('null')) ]
belt=a<3.6
def Q(sel,Dx=None,sc=.14):
    d=D if Dx is None else Dx; s=sel&np.isfinite(d)&(d>0)&np.isfinite(S); q=S[s]/d[s]; e=sS[s]/d[s]; w=1/(e**2+(sc*.83)**2)
    for _ in range(3):
        m=(w*q).sum()/w.sum(); w2=np.where(abs(q-m)<5*np.sqrt(e**2+(sc*.83)**2),1/(e**2+(sc*.83)**2),0); m=(w2*q).sum()/w2.sum(); w=w2
    r=(q-m)*w; return m,np.sqrt((r**2).sum())/w.sum(),int(s.sum())
f=lambda x:'%.3f+-%.3f (%d)'%x
def rat(x,y): return '%.3f+-%.3f'%(x[0]/y[0],x[0]/y[0]*np.hypot(x[1]/x[0],y[1]/y[0]))
