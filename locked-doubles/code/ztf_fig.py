import numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'Segoe UI','font.size':12}); INK,GR,RED='#1d2733','#b9c1cc','#b23a4b'
fig,ax=plt.subplots(1,2,figsize=(11,4.6),sharey=True)
for x,u,n in zip(ax,(16941,6916),('(16941) 1998 GR7','(6916) Lewispearce')):
    z=np.load(f'F:/Lopside/ztf/zp_{u}.npz'); q=z['q']*180; y=100*10**(-.4*z['r']); e=abs(z['la'])<8; o=abs(z['la'])>25; ok=z['r']<.9
    x.plot(q[o&ok],y[o&ok],'o',ms=4,color=GR,mew=0,label=f'seen from more than 25° off ({(o&ok).sum()} points)'); x.plot(q[e],y[e],'o',ms=6.5,color=RED,mec='white',mew=.7,label=f'seen from the side, under 8° off ({e.sum()} points)'); x.axhline(100,color=INK,lw=.8); x.set_xlim(-90,90); x.set_ylim(48,128); x.set_xticks([-90,-45,0,45,90],['90°','45°','in line','45°','90°']); x.set_yticks([60,80,100,120],['60%','80%','100%','120%']); x.grid(axis='y',color='#e6e9ee'); x.set_axisbelow(True); x.set_title(n,loc='left',color=INK,weight='bold',fontsize=14); x.legend(loc='lower left',frameon=False,fontsize=10,handletextpad=.2); x.tick_params(axis='y',length=0)
    for s in('top','right','left'): x.spines[s].set_visible(False)
    x.set_xlabel('angle between the long axis and the line of sight',color='#5b6675')
    print(u,'edge-on and within 10 deg:',np.round(np.sort(y[e&(abs(q)<10)]),0),'dropped',(~ok).sum())
ax[0].set_ylabel('light, against the published one-body shape',color='#5b6675'); fig.tight_layout(); fig.savefig('F:/Lopside/ztf.png',dpi=140)
