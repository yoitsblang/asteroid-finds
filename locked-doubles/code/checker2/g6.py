import sys; sys.path.insert(0,'F:/Lopside/referee2'); import g4; from g4 import *; exec(open('F:/Lopside/referee2/g5.py').read().split("q=np.load")[0].split('\n',1)[1]); 
from geom import pole,ang
src=open('F:/Lopside/referee2/g5.py').read(); 
D=raw(('46_2','46_3'),0); f,k,s=clean(D); D=D[k]; D[:,2]*=s; g4.T0=np.median(D[:,0]); q=np.load('F:/Lopside/referee2/g4q.npy'); q46=fit(D,True,4,q,np.ones(13,bool))[1]
exec('E={}'+src.split('E={}')[1].split('phi=lambda')[0].replace("P=P0+q[2]*.1; T=D[:,0];",""))
for lab,tags,ap,deg,nh in (('45 r=1',('45_3',),0,1,2),('45 r=2',('45_3',),2,1,2),('32 r=2',('32_4',),2,2,4),('32 r=3',('32_4',),4,2,4)):
    D=raw(tags,ap); f,k,s=clean(D,deg=deg,nh=8 if deg==1 else 14); D=D[k]; D[:,2]*=s; T=D[:,0]; g4.T0=np.median(T); p=(T*24/P0)%1
    # centre of the drops: scan
    v=[]
    base=q46.copy(); base[2]=0
    if lab[:2]=='32': base[3:5]=0; base[5:7]=.03; base[7:9]=.002; base[9:]=.07
    for c in np.arange(0,.5,.02): b=base.copy(); b[0]=c; b[1]=c+.5; v.append((fit(D,True,nh,b,np.array([1,0,0,0,0,0,0,0,0,0,0,0,0],bool),deg=deg)[0],c))
    c=min(v)[1]; base[0]=c; base[1]=c+.5; fr=np.array([1,1,0,0,0,0,0,0,0,1,1,1,1],bool) if lab[:2]=='45' else np.array([1,1,1,0,0,1,0,0,0,1,0,1,0],bool); G=np.arange(0,30.1,2.) if lab[:2]=='45' else np.arange(0,12.1,1.); R=[]
    if lab[:2]=='32':
        def mk(b,g): b=b.copy(); b[3]=b[4]=g; return b
        # equal depth of both dips, common width: tie by param trick -> loop
        for g in G/360:
            def res(z):
                b=np.array([z[0],z[1],z[2],g,g,z[3],z[3],.002,.002,z[4],z[4],z[5],z[5]]); L,ph=dips(b,T,True); H=np.column_stack([lin(D,P0,1,deg)[0]]+[fn(2*np.pi*j*ph) for j in range(1,nh+1) for fn in(np.cos,np.sin)]); M=H*(1-L)[:,None]; w=1/D[:,2]; cc=np.linalg.lstsq(M*w[:,None],D[:,1]*w,rcond=None)[0]; return np.clip((M@cc-D[:,1])*w,-5,5)
            r=least_squares(res,[c,c+.5,0,.03,.07,.07],x_scale=[.01,.01,.3,.01,.03,.03],bounds=([c-.05,c+.45,-3,.01,0,0],[c+.05,c+.55,3,.1,.6,.6]),diff_step=1e-3); R.append((g*360,2*r.cost,*r.x))
        R=np.array(R); i=R[:,1].argmin(); print(lab,'n',len(T),'chi2 by gap',[(int(a),round(b)) for a,b in R[:,:2]]); print('   best gap %.0f'%R[i,0],'centres',R[i,2:4].round(4),'half width %.4f'%R[i,5],'depth each',R[i,6:8].round(3)); g_=fit(D,True,nh,np.r_[c,c+.5,0,0,0,.03,.03,.002,.002,0,0,0,0],np.array([1]+[0]*12,bool),deg=deg)[0]; print('   no dips at all: chi2 %.0f'%g_)
    else:
        for g in G/360: b=base.copy(); b[3]=b[4]=g; a=fit(D,True,nh,b,fr,deg=deg); R.append((g*360,a[0]))
        R=np.array(R); i=min(max(R[:,1].argmin(),2),len(R)-3); cc=np.polyfit(R[i-2:i+3,0],R[i-2:i+3,1],2); print(lab,'n',len(T),'gap %.1f +- %.1f'%(-cc[1]/2/cc[0],max(cc[0],1e-9)**-.5),'chi2 by gap',[(int(a),round(b)) for a,b in R])
    print('   predicted, start/middle/end: (280,-60)',pred(np.percentile(T,[1,50,99]),tags,(280,-60)).round(1),'(110,-66)',pred(np.percentile(T,[1,50,99]),tags,(110,-66)).round(1),flush=True)
