"""fit the pair to TESS alone (free shape x covers), then foretell every ZTF point; ZTF only gets a zero point per season and filter and one slope with phase angle. blind.py N dist file .."""
import sys,os; os.environ['NOZTF']='1'; N=int(sys.argv[1]); A=sys.argv[2]; F_=sys.argv[3:]; sys.argv=['multi.py',str(N),A,*F_]; exec(open('F:/Lopside/ztf/multi.py',encoding='utf8').read().split("pickle.dump(dict(out=out")[0])
be=out[A]; p,v=be[1],be[3][:2]; e2=np.hypot(.65*z['sg'],.025); GR=np.unique(np.c_[z['sea'],z['fid']],axis=0); X2=np.c_[np.array([((z['sea']==a)&(z['fid']==b)).astype(float) for a,b in GR]).T,np.radians(z['al'])]
Sz,Oz=z['SS'],z['OO']; TZ=TTf(jd); x=be[2][1]; k,a,el,sh=p
def pred(turn,x_):
    ph=z['ang']+2*np.pi*(v[0]+v[1]*TZ)+turn; l=-2.5*np.log10(np.maximum(pts(ph-sh,Sz,Oz,k,a,el,30),1e-9)/np.maximum(pts(ph-sh,Sz,Oz,k,1e4,el,30),1e-9)); m=-2.5*np.log10(mat(Sz,Oz,ph,G)@x_); return l,m
def strength(l,m,W0=1/e2):
    y=z['red']-m; XX=np.c_[X2,l]; W=W0
    for _ in range(8): c=np.linalg.lstsq(XX*W[:,None],y*W,rcond=None)[0]; r=y-XX@c; W=W0/np.sqrt(1+(r/.15)**2)
    sc=1.4826*np.median(abs(r)); C=np.linalg.inv((XX*W[:,None]).T@(XX*W[:,None])); f=max(1,np.sqrt(((r*W)**2).sum()/(len(y)-XX.shape[1]))); y0=y-X2@c[:-1]; return c[-1],np.sqrt(C[-1,-1])*f,sc,y0
l,m=pred(0,x); s,es,sc,y0=strength(l,m); g=l>.05; print('BLIND',N,'at %.2f R, ratio %.2f'%(a,k),'strength of the losses in ZTF %.2f +- %.2f | points %d nights %d | scatter %.3f'%(s,es,g.sum(),len(np.unique(np.floor(jd[g]))),sc))
B0=[strength(*pred(t,x))[0]/1 for t in np.radians(np.r_[25:156:5])]; print('   turned 25 to 155 degrees: strengths from %.2f to %.2f'%(min(B0),max(B0)))
import datetime
for sn in np.unique(z['sea'][g]):
    i=g&(z['sea']==sn); d0=datetime.datetime(2000,1,1,12)+datetime.timedelta(days=float(jd[i].min())-2451545); print('   season from',d0.strftime('%Y-%m-%d'),'points',i.sum(),'foretold',np.round(l[i],2),'measured',np.round(y0[i],2))
pickle.dump(dict(jd=jd,l=l,y0=y0,fid=z['fid'],la=np.degrees(np.arcsin(Oz[:,2])),ls=np.degrees(np.arcsin(Sz[:,2])),s=s,es=es,p=p),open(f'F:/Lopside/ztf/blind_{N}.pkl','wb'))
