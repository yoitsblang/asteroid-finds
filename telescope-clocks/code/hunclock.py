"""Hungaria slope with the telescope clocks taken out, and without ZTF."""
import glob,pickle,os,sys,numpy as np; from comb import ground,sol; from grade import key,yr2; from clock import rates; import hun4 as h4; from hun4 import line,P
O=np.load('clock/all.npy'); CK={(int(r[0]),int(r[1])):r[3] for r in O if abs(r[3])>3*r[4] and abs(r[3])>.25}; print(len(CK),'station-years corrected')
if not os.path.exists('clock/vmean.pkl'):
    D=np.load('clock/rows.npy',mmap_mode='r'); k=np.array(D[:,0]).astype(np.int64); u,i=np.unique(k,return_inverse=True); c=np.bincount(i); pickle.dump({int(a):(x,y) for a,x,y in zip(u,np.bincount(i,np.array(D[:,6]))/c,np.bincount(i,np.array(D[:,7]))/c)},open('clock/vmean.pkl','wb')); del D
VM=pickle.load(open('clock/vmean.pkl','rb')); I41=ord('I')*65536+ord('4')*256+ord('1'); want=set(P[:,0].astype(int).tolist()); al=lambda o:np.ones(len(o),bool); rows={k:[] for k in ('as before','clocks taken out','without ZTF before 2021','without ZTF')}
for f in sorted(glob.glob('night/[hsy][0-9]*.pkl')):
    Q=pickle.load(open('out/'+os.path.basename(f),'rb')); w=[n for n in Q if n in want]
    if not w: continue
    N=pickle.load(open(f,'rb')); DX={int(r[0]):r[1:] for r in np.load(f[:-4]+'_d.npy')} if os.path.exists(f[:-4]+'_d.npy') else {}
    for n in w:
        q=Q[n]; o=N.get(n)
        if o is None: continue
        R=q['R'].copy(); sc=np.abs(R[:,:6]).max(0); d=np.linalg.lstsq(R[:,:6]/sc,R[:,9]+R[:,6]*q['A2'],rcond=None)[0]/sc+DX.get(n,0); G=R.copy(); G[:,9]=R[:,9]+R[:,6]*q['A2']-R[:,:6]@d
        t=o[:,0].astype(float); s_=o[:,1].astype(np.int64); y=np.floor(2000+t/365.25).astype(int); ck=np.array([CK.get((int(a),int(b)),0.) for a,b in zip(s_,y)]); p=o.astype(float).copy(); m=ck!=0
        if m.any():
            va,vd,_,_=rates(q,t[m]); g=key(o)[m]*32+yr2(o[:,0])[m]; vm=np.array([VM.get(int(x),(0.,0.)) for x in g]); p[m,4]+=ck[m]*(va-vm[:,0]); p[m,5]+=ck[m]*(vd-vm[:,1])
        z=s_==I41
        for k,oo,sel in (('as before',o,al),('clocks taken out',p,al),('without ZTF before 2021',o,lambda x:~((x[:,1]==I41)&(x[:,0]<7670))),('without ZTF',o,lambda x:x[:,1]!=I41)):
            E=ground(oo,np.zeros(9),sel)
            if E: x,s,_=sol([G,E[0]],[0,1,2,3,4,5,6]); rows[k].append((n,x*q['k'],s*q['k']))
pickle.dump(rows,open('hclock.pkl','wb')); I=h4.T[:,0].astype(int).tolist(); mm=dict(zip(I,h4.mem)); oo=dict(zip(I,h4.out)); da=dict(zip(I,h4.da))
for k,r in rows.items():
    r=np.array(r); n=r[:,0].astype(int); m=np.array([mm.get(i,False) for i in n]); d=np.array([da.get(i,0.) for i in n]); o=np.array([oo.get(i,False) for i in n]); z,c_=line(d,r[:,1],r[:,2],m); y,c2=line(d,r[:,1],r[:,2],o); print('%-26s members %5d slope %+6.1f +- %4.1f (%.1f), at the centre %+.2f +- %.2f | not members %4d slope %+6.1f +- %.1f'%(k,c_,z[0],z[1],z[0]/z[1],z[2],z[3],c2,y[0],y[1]))
