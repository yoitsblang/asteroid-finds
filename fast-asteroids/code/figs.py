"""Charts for the fast spinners page."""
import json,csv,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, sys
sys.path.insert(0,'F:/AsteroidPairs/fast'); from confirm import *
O='fast-asteroids/'; bg='#fcfcfb'; ink,mut,grid,blue,org='#0b0b0b','#52514e','#e4e3df','#2a78d6','#eb6834'
plt.rcParams.update({'font.family':'Segoe UI','font.size':11,'text.color':ink,'axes.labelcolor':mut,'xtick.color':mut,'ytick.color':mut,'axes.edgecolor':'#c3c2b7'})
import glob
T=[d for d in json.load(open('final.json')) if d['bar']]; B=json.load(open('bft_spin.json')); R=np.concatenate([np.load(f) for f in sorted(glob.glob(OUT+'real_*.npy'))])
import glob as G
R=np.concatenate([np.load(f) for f in sorted(G.glob(OUT+'real_*.npy'))]); H=dict(zip(R['n'].tolist(),R['H'].tolist()))
def ax0(q): q.set_facecolor(bg); q.grid(color=grid,lw=.8); q.set_axisbelow(True); [q.spines[s].set_visible(False) for s in ('top','right')]
fig,a=plt.subplots(figsize=(11,7),facecolor=bg); ax0(a)
P=np.array([[H[int(k)],v[0][0]] for k,v in B.items() if int(k) in H and v]); a.plot(P[:,0],P[:,1],'.',color='#c3c2b7',ms=2,mec='none',alpha=.6,rasterized=True)
l=[d for d in T if not d['sec']]; s=[d for d in T if d['sec']]
a.plot([d['H'] for d in l],[d['P'] for d in l],'o',color=blue,ms=5,alpha=.45,mec='none'); a.plot([d['H'] for d in s],[d['P'] for d in s],'o',color=org,ms=9,mec=bg,mew=1.5)
a.axhline(2.2,color=ink,lw=1.2,ls='--'); a.text(12.05,2.27,'2.2 hours: a loose pile of rock flies apart below this line',va='bottom',fontsize=11,color=ink)
a.set_yscale('log'); a.set_ylim(.25,60); a.set_xlim(12,19.5); a.set_yticks([.3,.5,1,2,5,10,20,50],['18 min','30 min','1 h','2 h','5 h','10 h','20 h','50 h']); a.minorticks_off(); D=lambda h,p:1329/p**.5*10**(-h/5)
a.set_xticks(range(12,20),['%.1f to %.1f km'%(D(h,.24),D(h,.06)) for h in range(12,20)],fontsize=9); a.set_xlabel('Likely size, from the brightness (bright rock to dark rock)'); a.set_ylabel('Time for one spin')
for d in s:
    if d['n'] in (748706,225120,53470,61977,338238): a.annotate(str(d['n']),(d['H'],d['P']),(9,-4) if d['n']!=41770 else (-6,14),textcoords='offset points',fontsize=10,color=ink)
h=[plt.Line2D([],[],marker='o',ls='',color=org,ms=9),plt.Line2D([],[],marker='o',ls='',color=blue,ms=5,alpha=.6),plt.Line2D([],[],marker='o',ls='',color='#c3c2b7',ms=4)]
a.legend(h,['Secure in this search (%d)'%len(s),'Likely fast, exact spin or shape unsure (%d)'%len(l),'Spins published before, %s asteroids'%format(len(P),',')],frameon=False,loc='upper right',fontsize=11); a.set_title('Asteroids that spin too fast for a loose pile of rock',loc='left',fontsize=15,color=ink); fig.tight_layout(); fig.savefig(O+'spin_vs_size.png',dpi=130,facecolor=bg)
fig,ax=plt.subplots(2,2,figsize=(12,8),facecolor=bg)
for q,n in zip(ax.flat,(53470,225120,61977,748706)):
    d=[x for x in s if x['n']==n][0]; a_,z=ground(n); g=one(*z[:4]); t,y,so,ws,ns,sea=g; best=None
    for w in range(sea):
        i0,i1=so[:-1][ws==w].min(),so[1:][ws==w].max(); tt,yy=t[i0:i1],y[i0:i1]; A=np.stack([np.ones(len(tt)),np.cos(2*np.pi*d['f']*tt),np.sin(2*np.pi*d['f']*tt)],1); c,r,_,_=np.linalg.lstsq(A,yy,rcond=None); gain=len(tt)/2*np.log(((yy-yy.mean())**2).sum()/((yy-A@c)**2).sum())
        if best is None or gain>best[0]: best=(gain,tt,yy,c)
    _,tt,yy,c=best; f=d['f']/2; t0=np.arctan2(c[2],c[1])/(2*np.pi*d['f'])+.5/d['f']; ph=((tt-t0)*f)%1; ax0(q); q.plot(ph*d['P']*60,yy,'o',color=blue,ms=4,alpha=.5,mec='none'); b=np.arange(12); m=[np.median(yy[(ph*12).astype(int)==k]) if ((ph*12).astype(int)==k).sum()>2 else np.nan for k in b]; q.plot((b+.5)/12*d['P']*60,m,'o-',color=org,lw=2,ms=8,mec=bg,mew=1.5)
    q.set_ylim(.75,-.75); q.set_title('%d (%s): one spin in %s'%(n,d['name'],'%.1f minutes'%(d['P']*60) if d['P']<1 else '%.3f hours'%d['P']),loc='left',fontsize=12.5,color=ink); q.text(.01,.03,'%d pictures from its best single year'%len(tt),transform=q.transAxes,color=mut,fontsize=10); q.set_xlabel('Minutes into the spin'); q.set_ylabel('Brightness (magnitudes, up = brighter)')
ax[0,0].legend([plt.Line2D([],[],marker='o',ls='',color=blue,ms=5,alpha=.6),plt.Line2D([],[],marker='o',color=org,ms=8)],['one picture','middle value'],frameon=False,loc='upper right',fontsize=10,ncol=2); fig.tight_layout(); fig.savefig(O+'curves.png',dpi=120,facecolor=bg)
