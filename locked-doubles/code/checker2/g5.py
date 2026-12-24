import sys; sys.path.insert(0,'F:/Lopside/referee2'); import g4; from g4 import *; from phot import do; from geom import pole,ang
q=np.load('F:/Lopside/referee2/g4q.npy'); D=raw(('46_2','46_3'),0); f,k,s=clean(D); D=D[k]; D[:,2]*=s; g4.T0=np.median(D[:,0]); P=P0+q[2]*.1; T=D[:,0]; all_=np.ones(13,bool); noP=all_.copy(); noP[2]=False; noP[7:9]=False
E={}; S={}
for tg in ('46_2','46_3','45_3','32_4'): o=pickle.load(open(f'F:/Lopside/referee2/lc_1722_{tg}.pkl','rb')); E[tg]=(o['t']-2460000,o['E'],o['S'])
def pred(Tk,tags,pl):
    t=np.concatenate([E[g][0] for g in tags]); e=np.vstack([E[g][1] for g in tags]); s_=np.vstack([E[g][2] for g in tags]); p=pole(*pl); d=(ang(p,s_)[1]-ang(p,e)[1]+180)%360-180; i=np.argsort(t); return np.interp(Tk,t[i],d[i])
phi=lambda c:wr(T*24/P-(g4.T0*24/P-g4.T0*24/P0)-c)
cyc=np.floor(T*24/P-(g4.T0*24/P-g4.T0*24/P0)-q[0]+.25).astype(int); half=T<g4.T0
print('r=1; predicted gap = Sun-observer longitude on the equator, mean over points inside the drops')
for lab,k in (('all',half|~half),('first half',half),('second half',~half),('even turns',cyc%2==0),('odd turns',cyc%2==1)):
    a=fit(D[k],True,4,q,noP,nstart=2); b=fit(D[k],False,4,np.r_[q[:3],0,0,.06,.06,.03,.03,.35,0,.35,0],np.array([1,1,0,0,0,1,1,1,1,1,0,1,0],bool),nstart=3); z=k&((abs(phi(q[0]))<.06)|(abs(phi(q[1]))<.06)); g=a[1][3:5]*360; dg=a[2][3:5]*360; w=1/dg**2
    print(f'{lab:12s} n {k.sum()} gaps',g.round(1),'+-',dg.round(1),'mean %.2f+-%.2f'%((g*w).sum()/w.sum(),w.sum()**-.5),'two dips %.0f one flat %.0f'%(a[0],b[0]),'depths',a[1][9:].round(2),'+-%.2f'%a[2][9:].mean(),'| predicted (280,-60) %.2f (110,-66) %.2f'%(pred(T[z],('46_2','46_3'),(280,-60)).mean(),pred(T[z],('46_2','46_3'),(110,-66)).mean()),flush=True)
# common gap
def common(D,q,fr,nh=4):
    best=[]
    for g in np.arange(12,28.1,1.)/360:
        q1=q.copy(); q1[3]=q1[4]=g; fr2=fr.copy(); fr2[3]=fr2[4]=False; a=fit(D,True,nh,q1,fr2); best.append((g*360,a[0]))
    B=np.array(best); i=B[:,1].argmin(); i=min(max(i,2),len(B)-3); c=np.polyfit(B[i-2:i+3,0],B[i-2:i+3,1],2); return -c[1]/2/c[0],c[0]**-.5 if c[0]>0 else np.nan,B[:,1].min(),B
g,dg,c,B=common(D,q,noP); print('one common gap for both drops, r=1: %.2f +- %.2f'%(g,dg),'chi2 %.0f'%c,'profile',B.round(0).tolist())
