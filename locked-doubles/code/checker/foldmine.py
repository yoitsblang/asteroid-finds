import sys,pickle,numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
def prep(O,key='main'):
    t=O['t']-O['dist']*499.004784/86400; y=O[key]*10**(.4*(O['V']-np.nanmedian(O['V']))); g=np.isfinite(y)&(O[key+'_S']<np.nanpercentile(O[key+'_S'],85))&(O[key+'_R']<3*np.nanmedian(O[key+'_R'])); return t[g],y[g]/np.nanmedian(y[g]),np.where(g)[0]
def pdm(t,y,P,nb=50):
    b=((t/P)%1*nb).astype(int); o=0
    for k in range(nb):
        z=y[b==k]
        if len(z)>2: o+=np.minimum((z-np.median(z))**2,.1).sum()
    return o
def folded(q,y,nb): 
    b=(q*nb).astype(int)%nb; m=np.array([np.median(y[b==k]) if (b==k).sum()>1 else np.nan for k in range(nb)]); s=np.array([1.4826*np.median(abs(y[b==k]-m[k]))*1.25/np.sqrt((b==k).sum()) if (b==k).sum()>1 else np.nan for k in range(nb)]); return m,s,np.bincount(b,minlength=nb)
if __name__=='__main__':
    tag,Pm=sys.argv[1],float(sys.argv[2]); O=pickle.load(open(f'lc_{tag}.pkl','rb')); t,y,ix=prep(O); Pg=np.linspace(Pm*.97,Pm*1.03,601)/24; v=np.array([pdm(t,y,p) for p in Pg]); P=Pg[v.argmin()]; print(tag,'points',len(t),'best period near the spin %.3f h (model sidereal %.3f)'%(24*P,Pm)); T0=t[0]; q=((t-T0)/P)%1; m,s,n=folded(q,y,50); i0=np.nanargmin(m); c=(i0+.5)/50; T0+=c*P; q=((t-T0)/P)%1
    fig,ax=plt.subplots(2,2,figsize=(15,9)); nb=100
    for a,key,col in ((ax[0,0],'main','k'),(ax[0,0],'small','tab:blue'),(ax[0,0],'noring','tab:orange')):
        t2,y2,_=prep(O,key); m,s,n=folded(((t2-T0)/P)%1,y2,nb); x=(np.arange(nb)+.5)/nb; a.errorbar(np.r_[x,x+1],np.r_[m,m],np.r_[s,s],fmt='.',c=col,label=key,ms=5)
    ax[0,0].legend(); ax[0,0].set_title(tag+' folded, own photometry'); med=np.nanmedian(O['main'])
    for key,col in (('ghost1','tab:red'),('ghost2','tab:green')):
        g=np.isfinite(O[key])&(O[key+'_S']<np.nanpercentile(O[key+'_S'],85)); tt=(O['t']-O['dist']*499.004784/86400)[g]; m,s,n=folded(((tt-T0)/P)%1,O[key][g]/med,nb); ax[0,1].errorbar(x,m,s,fmt='.',c=col,label=key); print(key,'folded scatter of blank aperture %.3f of the asteroid light, extreme bins %.3f %.3f'%(np.nanstd(m),np.nanmin(m),np.nanmax(m)))
    ax[0,1].legend(); ax[0,1].set_title('blank apertures beside the track, same fold'); ax[1,0].plot(t-t[0],y,'k.',ms=2); [ax[1,0].axvline(T0+k*P/2-t[0],c='r',lw=.3) for k in range(int(np.floor((t[0]-T0)/P*2)),int((t[-1]-T0)/P*2)+2)]; ax[1,0].set_title('unfolded; red = expected dips'); ax[1,0].set_ylim(-.2,2)
    qq=(q+.5)%1-.5; k=abs(qq)<.12; ax[1,1].plot(qq[k],y[k],'k.',ms=3); q3=(q)%1-.5; k=abs(q3)<.12; ax[1,1].plot(q3[k]+.3,y[k],'b.',ms=3); ax[1,1].set_title('dip 1 (black) and dip 2 (blue, moved by .3), all points'); fig.tight_layout(); fig.savefig(f'fold_{tag}.png',dpi=70)
    # each dip on its own
    L=[]; tot=int((t[-1]-t[0])/P*2)+2; det=[]
    for k in range(int(np.floor((t[0]-T0)/P*2)),int((t[-1]-T0)/P*2)+2):
        a=(t-T0)/P*2-k; a=a/2; i=abs(a)<.02; w=(abs(a)>.07)&(abs(a)<.12)
        if i.sum()>=1 and w.sum()>=2: L.append((k%2,np.median(y[i])/np.median(y[w])))
    L=np.array(L); print('single dips %d; ratio inside/beside: median %.2f, highest %.2f; even %.2f odd %.2f'%(len(L),np.median(L[:,1]),L[:,1].max(),np.median(L[L[:,0]==0,1]),np.median(L[L[:,0]==1,1])))
    C=[]                                                        # the same count at a wrong place, a quarter turn away
    for k in range(int(np.floor((t[0]-T0)/P*2)),int((t[-1]-T0)/P*2)+2):
        a=((t-T0)/P*2-k-.5)/2; i=abs(a)<.02; w=(abs(a)>.07)&(abs(a)<.12)
        if i.sum()>=1 and w.sum()>=2: C.append(np.median(y[i])/np.median(y[w]))
    print('the same a quarter turn away: median %.2f, lowest %.2f'%(np.median(C),np.min(C)))
    pickle.dump(dict(t=t,y=y,P=P,T0=T0,q=q),open(f'my_{tag}.pkl','wb')); m,s,n=folded(q,y,nb); k=list(range(92,100))+list(range(0,9)); print('dip 1:',' '.join('%.2f'%m[z] for z in k)); print('dip 2:',' '.join('%.2f'%m[z] for z in range(42,59))); print('n per bin',np.median(n),'error %.3f'%np.nanmedian(s),'maxima %.2f %.2f'%(np.nanmax(m[10:40]),np.nanmax(m[60:90])))
