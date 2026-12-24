import sys; sys.path[:0]=['F:/Moons/tess','F:/AsteroidPairs/tess']; import os,json,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
os.chdir('F:/Moons/tess'); from ecl import *; from dips import res; os.chdir('F:/Moons')
plt.rcParams.update({'font.family':'Segoe UI','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#c3c2b7','xtick.color':'#52514e','ytick.color':'#52514e','axes.labelcolor':'#52514e','text.color':'#0b0b0b'}); BL,OR,GR='#2a78d6','#eb6834','#898781'
fig,A=plt.subplots(2,2,figsize=(11.6,9),facecolor='#fcfcfb'); (a,b),(c,d_)=A
for q in A.ravel(): q.set_facecolor('#fcfcfb'); q.grid(axis='y',color='#e1e0d9',lw=.8); q.set_axisbelow(True); q.tick_params(length=0,which='both')
T=lambda x,s:x.set_title(s,loc='left',fontsize=12,fontweight='semibold')
o=np.load('jit.npy'); J=json.load(open('johnston.json')); n=o[:,0].astype(int); N,D,G,ax=o[:,1],o[:,3],o[:,4],o[:,5]; ch=o[:,2]/(N-7); kn=np.isin(n,[int(k) for k in J]); w=(ax>1.7)&(ax<4.2)&(G<18)&(D<40); q=[0,1.3,1.8,2.5,4,99]; lab=['under 1.3','1.3 to 1.8','1.8 to 2.5','2.5 to 4','over 4']; v=[100*kn[w&(ch>=x)&(ch<y)].mean() for x,y in zip(q[:-1],q[1:])]; m=[((w&kn&(ch>=x)&(ch<y)).sum(),(w&(ch>=x)&(ch<y)).sum()) for x,y in zip(q[:-1],q[1:])]; print(v,m)
a.bar(range(5),v,width=.62,color=BL); a.set_xticks(range(5)); a.set_xticklabels(lab); a.set_xlabel('How much the light centre jitters (1 = only measuring errors)'); a.set_ylabel('Already known to have a moon, %'); T(a,'The more jitter, the more known moons')
for i,(x,z) in enumerate(zip(v,m)): a.text(i,x+.5,'%.1f%%'%x if x<9.95 else '%.0f%%'%x,ha='center',fontsize=11); a.text(i,x+.5+max(v)*.055,'%d of %s'%(z[0],format(z[1],',')),ha='center',fontsize=9,color='#52514e')
a.set_ylim(0,max(v)*1.18)
from lc import LC
import re
def per(k):
    try: return float(re.sub('[<>]','',LC[k]['P'])) if LC[k]['U'][:1] in('2','3') else np.nan
    except Exception: return np.nan
fl=np.array([LC[k]['bin'] if k in LC else '' for k in n]); kk=kn|(fl=='B')|(fl=='M')|(fl=='?'); P=np.array([per(k) if k in LC else np.nan for k in n]); f=(P>2.1)&(P<4); cls=[(2,5),(5,10),(10,20)]; H=[[],[],[]]
for lo,hi in cls:
    s=(ax>1.7)&(ax<4.2)&(G<18.5)&np.isfinite(P)&(D>=lo)&(D<hi)
    for i,x in enumerate((s&~kk&(ch<1.3),s&~kk&(ch>2.5),s&kk&(ch>1.8))): H[i].append((100*f[x].mean(),x.sum()))
print(H)
for i,(h,cc,l) in enumerate(zip(H,(GR,OR,BL),('Quiet','Jittery, no moon listed','Known moon, jittery'))):
    x=np.arange(3)+(i-1)*.27; b.bar(x,[z[0] for z in h],width=.25,color=cc,label=l)
    for u,z in zip(x,h): b.text(u,z[0]+1.2,'%.0f%%'%z[0],ha='center',fontsize=10)
b.set_xticks(range(3)); b.set_xticklabels(['2 to 5 km','5 to 10 km','10 to 20 km']); b.set_ylabel('Spin once in 2.1 to 4 hours, %'); b.set_ylim(0,115); b.legend(frameon=False,loc='upper left',fontsize=10,ncol=3,columnspacing=1,handlelength=1); T(b,'They spin like asteroids with moons')
t,e,w_,L,fb=res('2786_48_1_4',2.911); g=(abs(e)*np.sqrt(w_)<9)&(t>2459609.7); t,e,w_=t[g]-2459600,e[g],w_[g]; B=np.arange(t[0],t[-1],.06); k=np.digitize(t,B); u=np.unique(k); W=np.array([w_[k==i].sum() for i in u]); c.plot([(w_*t)[k==i].sum()/x for i,x in zip(u,W)],[100+100*(w_*e)[k==i].sum()/x for i,x in zip(u,W)],'o',ms=3.6,color=BL,mew=0); c.set_ylim(90,106)
for x,l in ((10.547,1),(16.863,1),(23.19,0),(29.511,1)): c.plot([x,x],[91.2,92],color=OR,lw=2); 
for x in (14.976,21.312,27.63): c.plot([x,x],[91.2,92],color='#0b0b0b',lw=2)
c.annotate('',(16.863,91),(10.547,91),arrowprops=dict(arrowstyle='<->',color='#52514e',lw=1)); c.text(13.7,90.2,'6.32 days',ha='center',fontsize=10,color='#52514e'); c.text(24,103.6,'no data',ha='center',fontsize=10,color='#52514e'); c.set_xlabel('Days (TESS, February 2022)'); c.set_ylabel('Brightness, % (spin taken out)'); T(c,'(2786) Grinevia: dips every 6.32 days')
t,e,w_,L,fb=res('6905_13_1_2',2.7418); P0=2.7550; ph=((t-t[0])/P0)%1; C=np.c_[np.cos(4*np.pi*ph),np.sin(4*np.pi*ph)]; z=np.linalg.lstsq(C*np.sqrt(w_)[:,None],e*np.sqrt(w_),rcond=None)[0]; s0=np.arctan2(z[1],z[0])/4/np.pi; ph=(ph-s0+.25)%1; k=(ph*30).astype(int); y=np.array([100+100*(w_*e)[k==i].sum()/w_[k==i].sum() for i in range(30)]); er=np.array([100/np.sqrt(w_[k==i].sum()) for i in range(30)]); xx=(np.arange(30)+.5)/30; d_.errorbar(xx,y,er,fmt='o',ms=6,color=BL,ecolor='#a9c8ee',elinewidth=1.6,mec='#fcfcfb',mew=.8); pp=np.linspace(0,1,200); d_.plot(pp,100+100*np.hypot(*z)*np.cos(4*np.pi*(pp-.25)),color=OR,lw=2,zorder=1); d_.set_xlabel('One orbit of the moon (2.755 days, from Gaia positions)'); d_.set_ylabel('Brightness, % (spin taken out)'); d_.set_xticks([0,.25,.5,.75,1]); T(d_,'(6905) Miyazaki: brightness keeps the same time')
fig.tight_layout(w_pad=3,h_pad=2.5); fig.savefig('pub/moons.png',dpi=125)
