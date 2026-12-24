import sys; sys.argv=['x']; sys.path[:0]=['F:/Moons/tess','F:/AsteroidPairs/tess','F:/Moons']; import os,json,pickle,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
os.chdir('F:/Moons/tess'); from geo import *; from ecl import prep,despin,LC,sp; from dips import res
F={z['number']:z for z in json.load(open('F:/Moons/final.json'))}; FC='F:/Moons/tess/figdata.pkl'
def clean(k,cut):
    n=int(k.split('_')[0]); z=F[n]; L_=dict(pickle.load(open('lc/'+k+'.pkl','rb'))); N_,B_=np.array(L_['N'],float),np.array(L_['B'],float); F_=np.array(L_['F'],float); F_[((N_>1.5*np.nanmedian(N_))|(B_>3*np.nanmedian(B_)))&(n==6364)]=np.nan; L_['F']=F_; t,y,w=prep(L_)[:3]; off=2450000 if 9000<t[0]<1e5 else 2457000 if t[0]<9000 else 2400000 if t[0]<1e6 else 0; T=np.ptp(t); h=None
    try: h=float(LC[n]['P'])
    except Exception: h=sp.get(n)
    c,fb,e,x=despin(t,y,w,24/h+np.linspace(-1.5/T,1.5/T,31),step=2.) if h and h<16 else despin(t,y,w,[1.],nh=0,step=2.)
    w=w/(np.median((e*np.sqrt(w))**2)/.4549); g=abs(e)*np.sqrt(w)<cut; return t[g]+off,e[g],w[g]
def fold(ks,cut,nb):
    n=int(ks[0].split('_')[0]); o=orbit(n); X=[clean(k,cut) for k in ks]; ph=[]; 
    for t,e,w in X:
        pr=pred(o,t[0]-1.5*o['P'],t[-1]+1.5*o['P']); s=np.array([p[0] for p in pr if p[1]=='line of sight' and p[2]=='moon in front']); ph.append(np.interp(t,s,np.arange(len(s)))%1)
    p,e,w=np.concatenate(ph),np.concatenate([x[1] for x in X]),np.concatenate([x[2] for x in X]); b=np.minimum(((p+.25)%1*nb).astype(int),nb-1); W=np.bincount(b,w,nb); return (np.arange(nb)+.5)/nb-.25,100+100*np.bincount(b,w*e,nb)/W,100/np.sqrt(W)
if not os.path.exists(FC): pickle.dump({'4350':fold(['4350_91_1_3'],40,60),'6364':fold(['6364_46_3_4','6364_46_4_1'],4.5,28),'x':0},open(FC,'wb'))
Z=pickle.load(open(FC,'rb')); os.chdir('F:/Moons')
plt.rcParams.update({'font.family':'Segoe UI','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#c3c2b7','xtick.color':'#52514e','ytick.color':'#52514e','axes.labelcolor':'#52514e','text.color':'#0b0b0b'}); BL,OR,GR='#2a78d6','#eb6834','#898781'
fig,A=plt.subplots(3,2,figsize=(11.6,13.2),facecolor='#fcfcfb'); (a,c),(b,d_),(e_,f_)=A
for q in A.ravel(): q.set_facecolor('#fcfcfb'); q.grid(axis='y',color='#e1e0d9',lw=.8); q.set_axisbelow(True); q.tick_params(length=0,which='both')
T=lambda x,s:x.set_title(s,loc='left',fontsize=12,fontweight='semibold')
o=np.load('jit.npy'); J=json.load(open('johnston.json')); n=o[:,0].astype(int); N,D,G,ax=o[:,1],o[:,3],o[:,4],o[:,5]; ch=o[:,2]/(N-7); kn=np.isin(n,[int(k) for k in J]); w=(ax>1.7)&(ax<4.2)&(G<18)&(D<40); q=[0,1.3,1.8,2.5,4,99]; lab=['under 1.3','1.3 to 1.8','1.8 to 2.5','2.5 to 4','over 4']; v=[100*kn[w&(ch>=x)&(ch<y)].mean() for x,y in zip(q[:-1],q[1:])]; m=[((w&kn&(ch>=x)&(ch<y)).sum(),(w&(ch>=x)&(ch<y)).sum()) for x,y in zip(q[:-1],q[1:])]; print(v,m)
a.bar(range(5),v,width=.62,color=BL); a.set_xticks(range(5)); a.set_xticklabels(lab); a.set_xlabel('How much the light centre jitters (1 = only measuring errors)'); a.set_ylabel('Already known to have a moon, %'); T(a,'The more jitter, the more known moons')
for i,(x,z) in enumerate(zip(v,m)): a.text(i,x+.5,'%.1f%%'%x if x<9.95 else '%.0f%%'%x,ha='center',fontsize=11); a.text(i,x+.5+max(v)*.055,'%d of %s'%(z[0],format(z[1],',')),ha='center',fontsize=9,color='#52514e')
a.set_ylim(0,max(v)*1.18)
PS=np.load('tess/alone6364.npy'); b.plot(PS[:,0],PS[:,1],color=BL,lw=1.6); b.axvline(2.3041,color=OR,lw=2,zorder=0); b.text(2.36,7.9,'2.304 days: Gaia orbit',fontsize=10,color='#52514e',va='center'); b.text(4.6,6.0,'double',fontsize=10,color='#52514e',ha='center'); b.set_ylim(0,8.6); b.set_xlim(1.05,5.05); b.set_xlabel('Period, days'); b.set_ylabel('Strength of the dips in TESS alone, sigma'); T(b,'(6364): TESS alone finds the same period')
for x,k,t_ in ((c,'4350','(4350) Shibecha, a known double: the control'),(d_,'6364','(6364), not known as a double: 20 crossings')):
    p,y,s=Z[k]; er_={'4350':.078/1.0413,'6364':.076/2.3042}[k]; x.errorbar(p,y,s,fmt='o',ms=6,color=BL,ecolor='#a9c8ee',elinewidth=1.6,mec='#fcfcfb',mew=.8); [(x.axvspan(u-er_,u+er_,color=OR,alpha=.13,lw=0,zorder=0),x.axvline(u,color=OR,lw=1.5,zorder=0)) for u in (0,.5)]; x.set_xticks([-.25,0,.25,.5,.75]); x.set_xlim(-.27,.77); x.set_xlabel('One orbit. Orange: crossings predicted from Gaia, with error'); x.set_ylabel('Brightness, % (spin taken out)'); T(x,t_)
t,e,w_,L,fb=res('2786_48_1_4',2.911) if os.chdir('F:/Moons/tess') is None else 0; os.chdir('F:/Moons'); g=(abs(e)*np.sqrt(w_)<9)&(t>2459609.7); t,e,w_=t[g]-2459600,e[g],w_[g]; B=np.arange(t[0],t[-1],.06); k=np.digitize(t,B); u=np.unique(k); W=np.array([w_[k==i].sum() for i in u]); e_.plot([(w_*t)[k==i].sum()/x for i,x in zip(u,W)],[100+100*(w_*e)[k==i].sum()/x for i,x in zip(u,W)],'o',ms=3.6,color=BL,mew=0); e_.set_ylim(90,106)
for x in (10.547,16.863,29.511): e_.plot([x,x],[91.2,92],color=OR,lw=2)
for x in (14.976,21.312): e_.plot([x,x],[91.2,92],color='#0b0b0b',lw=2)
e_.annotate('',(16.863,91),(10.547,91),arrowprops=dict(arrowstyle='<->',color='#52514e',lw=1)); e_.text(13.7,90.2,'6.32 days',ha='center',fontsize=10,color='#52514e'); e_.text(24,103.6,'no data',ha='center',fontsize=10,color='#52514e'); e_.set_xlabel('Days (TESS, February 2022)'); e_.set_ylabel('Brightness, % (spin taken out)'); T(e_,'(2786) Grinevia: dips, not yet understood')
os.chdir('F:/Moons/tess'); t,e,w_,L,fb=res('6905_13_1_2',2.7418); os.chdir('F:/Moons'); P0=2.7550; ph=((t-t[0])/P0)%1; C=np.c_[np.cos(4*np.pi*ph),np.sin(4*np.pi*ph)]; z=np.linalg.lstsq(C*np.sqrt(w_)[:,None],e*np.sqrt(w_),rcond=None)[0]; s0=np.arctan2(z[1],z[0])/4/np.pi; ph=(ph-s0+.25)%1; k=(ph*30).astype(int); y=np.array([100+100*(w_*e)[k==i].sum()/w_[k==i].sum() for i in range(30)]); er=np.array([100/np.sqrt(w_[k==i].sum()) for i in range(30)]); xx=(np.arange(30)+.5)/30; f_.errorbar(xx,y,er,fmt='o',ms=6,color=BL,ecolor='#a9c8ee',elinewidth=1.6,mec='#fcfcfb',mew=.8); pp=np.linspace(0,1,200); f_.plot(pp,100+100*np.hypot(*z)*np.cos(4*np.pi*(pp-.25)),color=OR,lw=2,zorder=1); f_.set_xlabel('One orbit of the moon (2.755 days, from Gaia positions)'); f_.set_ylabel('Brightness, % (spin taken out)'); f_.set_xticks([0,.25,.5,.75,1]); T(f_,'(6905) Miyazaki: brightness keeps the same time')
fig.tight_layout(w_pad=3,h_pad=2.5); fig.savefig('pub/moons.png',dpi=115)
