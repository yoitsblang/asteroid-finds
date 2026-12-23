"""Hungaria slope from each group of telescopes alone with Gaia."""
import glob,pickle,os,sys,numpy as np; from comb import ground,sol
import hun4 as h4; from hun4 import line,P
c=lambda s:ord(s[0])*65536+ord(s[1])*256+ord(s[2]); GR={'LINEAR 704':['704'],'Catalina 703 G96 E12':['703','G96','E12','V06','I52'],'Spacewatch':['691','291'],'Pan-STARRS':['F51','F52'],'ATLAS':['T05','T08','M22','W68'],'ZTF I41':['I41'],'NEAT LONEOS Sloan':['644','608','566','699','645'],'Lemmon-Bok V00 G45 X05 W84':['V00','G45','W84','X05']}; GR={k:np.array([c(x) for x in v]) for k,v in GR.items()}; ALLG=np.concatenate(list(GR.values())); GR['all other telescopes']=None
want=set(P[:,0].astype(int).tolist()); rows={k:[] for k in GR}
for f in sorted(glob.glob('night/[hsy][0-9]*.pkl')):
    Q=pickle.load(open('out/'+os.path.basename(f),'rb')); w=[n for n in Q if n in want]
    if not w: continue
    N=pickle.load(open(f,'rb')); DX={int(r[0]):r[1:] for r in np.load(f[:-4]+'_d.npy')} if os.path.exists(f[:-4]+'_d.npy') else {}
    for n in w:
        q=Q[n]; o=N.get(n)
        if o is None: continue
        R=q['R'].copy(); sc=np.abs(R[:,:6]).max(0); d=np.linalg.lstsq(R[:,:6]/sc,R[:,9]+R[:,6]*q['A2'],rcond=None)[0]/sc+DX.get(n,0); G=R.copy(); G[:,9]=R[:,9]+R[:,6]*q['A2']-R[:,:6]@d
        for k,L in GR.items():
            sel=(lambda o:np.isin(o[:,1].astype(np.int64),L)) if L is not None else (lambda o:~np.isin(o[:,1].astype(np.int64),ALLG)); E=ground(o,np.zeros(9),sel)
            if E: x,s,_=sol([G,E[0]],[0,1,2,3,4,5,6]); rows[k].append((n,x*q['k'],s*q['k']))
pickle.dump(rows,open('hgroups.pkl','wb')); X=h4.X; mm=dict(zip(h4.T[:,0].astype(int).tolist(),h4.mem)); oo=dict(zip(h4.T[:,0].astype(int).tolist(),h4.out)); da=dict(zip(h4.T[:,0].astype(int).tolist(),h4.da)); a=[];b=[]
for k,r in rows.items():
    r=np.array(r); n=r[:,0].astype(int); m=np.array([mm.get(i,False) for i in n]); d=np.array([da.get(i,0.) for i in n]); o=np.array([oo.get(i,False) for i in n]); z,c_=line(d,r[:,1],r[:,2],m); y,c2=line(d,r[:,1],r[:,2],o); print('%-28s members %5d slope %+6.1f +- %5.1f (%.1f), at the centre %+.2f +- %.2f | non-members %4d slope %+6.1f +- %.1f'%(k,c_,z[0],z[1],z[0]/z[1],z[2],z[3],c2,y[0],y[1])); a.append(z[0]);b.append(z[1])
a,b=np.array(a),np.array(b); w=1/b**2; m=(a*w).sum()/w.sum(); print('mean %.1f +- %.1f, chi2 %.1f for %d'%(m,w.sum()**-.5,(((a-m)/b)**2).sum(),len(a)-1))
