"""pictures from the axis-free fits (pf_N_0_touch.pkl): TESS curves and the forecast for Gaia"""
import sys,pickle,glob,numpy as np; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'Segoe UI','font.size':12,'axes.spines.top':False,'axes.spines.right':False}); BL,RD,DK='#2f7fc1','#b23a4b','#3a4252'
code=open('F:/Lopside/ztf/polefree.py',encoding='utf8').read().split("x1=o['one'][1][1]")[0]
def load(N):
    sys.argv=['polefree.py',str(N),'0','touch']; ns={'__name__':'x'}; exec(code,ns); ns['OUT']=pickle.load(open(f'F:/Lopside/ztf/pf_{N}_0_touch.pkl','rb')); return ns
def best(ns): O=ns['OUT']; return min((k for k in O if k not in('one','touch')),key=lambda k:O[k][2][0])
def curve(ns,i,key): # model and data of TESS block i, on turn 0..1
    np_=np; F=ns['F']; u,p,r=ns['OUT'][key]; R=ns['Rm'](u[2:4]); s=F['blk']==i; ph0=np.linspace(0,2*np.pi,241); n=len(ph0); S=np.tile((F['S'][s]@R)[0],(n,1)); O=np.tile((F['O'][s]@R)[0],(n,1)); ph=ph0+2*np.pi*(u[0]+u[1]*F['tt'][s][0]); L=np.log(ns['mat'](S,O,ph,ns['G'])@r[1])
    if p is not None: k,a,el,sh=p; L=L+np.log(np.maximum(ns['pts'](ph-sh,S,O,k,a,el,36),1e-9)/np.maximum(ns['pts'](ph-sh,S,O,k,1e4,el,36),1e-9))
    lat=np.degrees(np.arcsin(O[0,2])),np.degrees(np.arcsin(S[0,2])); return ph0/2/np.pi,np.exp(L+r[2][i]),lat
def panel(x,ns,i,title,P):
    F=ns['F']; s=F['blk']==i; t,yb,lat=curve(ns,i,best(ns)); _,y1,_=curve(ns,i,'one'); m=yb.max(); q0=t[np.argmin(yb)]; z=lambda q:(q-q0+.25)%1; a=np.argsort(z(t[:-1])); d=np.exp(F['ly'][s])/m; 
    x.plot(z(t[:-1])[a],100*y1[a]/m,color=BL,lw=2,label='best single rounded body'); x.plot(z(t[:-1])[a],100*yb[a]/m,color=RD,lw=2.2,label='two bodies apart'); x.plot(z(F['ph0'][s]/2/np.pi),100*d,'o',color=DK,ms=4,label='TESS'); x.set_title(title,loc='left',fontsize=12.5); x.set_xlim(0,1); x.grid(axis='y',alpha=.25); x.set_xlabel(f'one turn, {P} hours'); print(title,'seen from %.1f, Sun %.1f deg off'%lat,'lowest data %.0f %%'%(100*d.min()),'one %.0f two %.0f'%(100*y1.min()/m,100*yb.min()/m))
if __name__=='__main__':
    H=load(1365); fig,ax=plt.subplots(2,2,figsize=(11,8.4),sharey=True); T=['September and October 2023, from the side','November 2023, from the side','early April 2025, from 25° off','mid April 2025, from 26° off']
    for i,(x,t) in enumerate(zip(ax.flat,T)): panel(x,H,i,t,'31.5')
    for x in ax[:,0]: x.set_ylabel('brightness, %')
    ax[1,0].legend(frameon=False,loc='lower left',fontsize=11); ax[0,0].set_ylim(25,108); fig.tight_layout(); fig.savefig('F:/Lopside/henyey2.png',dpi=100)
    C,M,X=load(6674),load(9670),load(49938); fig,ax=plt.subplots(1,3,figsize=(15,4.8),sharey=True); panel(ax[0],C,0,'(6674) Cezanne, April 2025','36.6'); panel(ax[1],M,0,'(9670) Magni, February 2021','22.4'); panel(ax[2],X,0,'(49938), July and August 2023','25.1'); ax[0].set_ylabel('brightness, %'); ax[0].legend(frameon=False,loc='lower center',fontsize=10.5); ax[0].set_ylim(25,108); fig.tight_layout(); fig.savefig('F:/Lopside/pairs2.png',dpi=100)
    fig,ax=plt.subplots(1,4,figsize=(15,4.3),sharex=True,sharey=True)
    for x,ns,nm in zip(ax,(H,C,M,X),('(1365) Henyey','(6674) Cezanne','(9670) Magni','(49938)')):
        u,p,r=ns['OUT'][best(ns)]; e,b=ns['gaia'](u,r[1],p); g=b>.03; c0=np.median(e[~g]); y=b-(e-c0); s=(y[g]*b[g]).sum()/(b[g]**2).sum(); x.plot([-.05,.75],[-.05,.75],color='#999',lw=1); x.plot(b[~g],y[~g],'o',color='#c5cad3',ms=4); x.plot(b[g],y[g],'o',color=RD,ms=6); x.set_title(f'{nm}: {g.sum()} points, {s:.2f}',loc='left',fontsize=12.5); x.set_xlabel('loss foretold, magnitudes'); x.grid(alpha=.2); print(nm,best(ns),'n',g.sum(),'strength %.3f'%s,'scatter elsewhere %.3f'%np.std(e[~g]))
    ax[0].set_ylabel('loss measured by Gaia'); fig.tight_layout(); fig.savefig('F:/Lopside/gaia.png',dpi=100)
