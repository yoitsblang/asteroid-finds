"""foretell the drops: seal.py N picklekey distance startJD endJD LCS.. (refits TESS+ZTF, then steps through time)"""
import sys,os; N=int(sys.argv[1]); A=sys.argv[2]; j0,j1=float(sys.argv[3]),float(sys.argv[4]); F_=sys.argv[5:]; os.environ['SCAN']='1'; sys.argv=['multi.py',str(N),A,*F_]; exec(open('F:/Lopside/ztf/multi.py',encoding='utf8').read().split("pickle.dump(dict(out=out")[0])
import datetime,csv
u=N; l=W_[u]; S_,H_=SH[src][:2]; sp=spin(S_[(inv[u],l['model'])]); M_=L_.frame(sp['lam'],sp['bet'])
def geom(t):
    ea=earth(t); s=kep(EL[u],t); d=np.linalg.norm(s-ea,axis=1); s=kep(EL[u],t-d*.0057755); e=s-ea; r_=np.linalg.norm(s,axis=1); d=np.linalg.norm(e,axis=1); al=np.degrees(np.arccos(np.clip((s*e).sum(1)/r_/d,-1,1))); el_=np.degrees(np.arccos(np.clip((-(ea)*e).sum(1)/np.linalg.norm(ea,axis=1)/d,-1,1))); s,e=s@E2Q.T,e@E2Q.T; return (-s/r_[:,None])@M_,(-e/d[:,None])@M_,d,r_,al,el_
t=np.arange(j0,j1,10/1440); So,Oo,d,rr,al,elo=geom(t)
# same angle as in one(): taken over from its own points, checked against them
ta=z['jd']; Sa,Oa,da_,*_=geom(ta); print('check of directions (deg)',np.degrees(np.arccos(np.clip((Oa*z['OO']).sum(1),-1,1))).max()); 
ang=lambda T,D:np.radians(sp['phi0'])+2*np.pi*(T-D*.0057755-sp['jd0'])/(sp['P']/24)
off=np.angle(np.exp(1j*(z['ang']-ang(ta,da_)))); print('check of angles (deg)',np.degrees(off).min(),np.degrees(off).max())
best=min(out,key=lambda k:out[k][0] if k!='one' else 9e9); be=out[best]; p,v=be[1],be[3][:2]; k,a,el,sh=p; ph=ang(t,d)+2*np.pi*(v[0]+v[1]*TTf(t)); L=-2.5*np.log10(np.maximum(pts(ph-sh,So,Oo,k,a,el,30),1e-9)/np.maximum(pts(ph-sh,So,Oo,k,1e4,el,30),1e-9))
g=L>.03; i=np.where(g)[0]; G_=np.split(i,np.where(np.diff(i)>3)[0]+1); R=[]; ut=lambda x:(datetime.datetime(2000,1,1,12)+datetime.timedelta(days=float(x)-2451545)).strftime('%Y-%m-%d %H:%M')
for h in G_:
    if len(h)<3: continue
    w=L[h]; R.append((N,ut((t[h]*w).sum()/w.sum()),ut(t[h[0]]),ut(t[h[-1]]),round(float(w.max()),2),round(float(np.degrees(np.arcsin(Oo[h[0],2]))),1),round(float(elo[h[0]]))))
print('distance used',best,'ratio %.2f'%k,len(R),'drops'); [print(r) for r in R[:6]+R[-2:]]
with open(f'F:/Lopside/seal_{N}.csv','w',newline='') as f: c=csv.writer(f); c.writerow(['number','middle_UT','start_UT','end_UT','deepest_loss_mag','degrees_off_edge','degrees_from_Sun']); c.writerows(R)
