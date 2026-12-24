import json,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, contextlib,io
plt.rcParams.update({'font.family':'Segoe UI','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#c3c2b7','xtick.color':'#52514e','ytick.color':'#52514e','axes.labelcolor':'#52514e','text.color':'#0b0b0b'})
M=json.load(open('clock/monthly.json')); from neaclock import ST; N=np.load('clock/nea.npy'); fig,ax=plt.subplots(1,3,figsize=(12,4.7),facecolor='#fcfcfb',gridspec_kw=dict(width_ratios=[1.7,1,1]))
for z in ax: z.set_facecolor('#fcfcfb'); z.set_axisbelow(True); z.tick_params(length=0); z.grid(axis='y',color='#e1e0d9',lw=.8); z.axhline(0,color='#898781',lw=1)
def pts(z,s,c,l=None): r=np.array(M[s]); z.errorbar(r[:,0],r[:,1],r[:,2],fmt='o',ms=5.5,color=c,elinewidth=1.4,mec='#fcfcfb',mew=.8,label=l)
z=ax[0]; pts(z,'T05','#b5b3a9','ATLAS Haleakala, for comparison'); pts(z,'I41','#2a78d6','ZTF, slow asteroids, month by month')
w=(N[:,1]==ST.index('I41')); q=N[w]; sp=np.hypot(q[:,5],q[:,6]); dt_=-(q[:,3]*q[:,5]+q[:,4]*q[:,6])/sp**2; nt=np.floor(q[:,2]); P=[]
for n,k in sorted(set(zip(q[:,0],nt))):
    g=(q[:,0]==n)&(nt==k)&(sp>.05)&(sp<.2)
    if g.any(): P.append([2000+(k-2451545)/365.25,np.median(dt_[g]),.12/np.median(sp[g])/np.sqrt(g.sum())])
P=np.array(P); P=P[P[:,0]>2017.5]; z.errorbar(P[:,0],P[:,1],P[:,2],fmt='D',ms=6.5,color='#eb6834',elinewidth=1.4,mec='#fcfcfb',mew=1,label="Asteroids near Earth, against NASA's orbits"); z.set_xlim(2017.7,2023); z.set_ylim(-23,9); z.set_xticks(range(2018,2024)); z.set_ylabel('Clock error, seconds (minus = reported too early)'); z.set_title('ZTF, California (I41)',loc='left',fontsize=12,fontweight='semibold'); z.legend(frameon=False,loc='upper left',fontsize=9.5,ncol=1)
z=ax[1]; pts(z,'P07','#2a78d6'); z.set_ylim(-23,9); z.set_xticks(range(2020,2027,2)); z.set_title('Space Surveillance Telescope,\nAustralia (P07)',loc='left',fontsize=12,fontweight='semibold')
z=ax[2]; pts(z,'327','#2a78d6'); z.set_ylim(-23,9); z.set_xticks([2025,2025.5,2026]); z.set_xticklabels(['Jan 2025','Jul 2025','Jan 2026']); z.set_title('Xinglong Station,\nChina (327)',loc='left',fontsize=12,fontweight='semibold')
fig.tight_layout(w_pad=2); fig.savefig('pub/telescope_clocks.png',dpi=130); print(len(P),P[:,0].min())
