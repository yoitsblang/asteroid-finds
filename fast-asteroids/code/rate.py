"""How common fast spinners are, per size, inner belt and whole belt. Chart for the page."""
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.stats import chi2
O='fast-asteroids/'; bg='#fcfcfb'; ink,mut,grid,blue,org='#0b0b0b','#52514e','#e4e3df','#2a78d6','#eb6834'; plt.rcParams.update({'font.family':'Segoe UI','font.size':12,'text.color':ink,'axes.labelcolor':mut,'xtick.color':mut,'ytick.color':mut,'axes.edgecolor':'#c3c2b7'})
D=lambda h,p:1329/p**.5*10**(-h/5); W=[(2,4.6),(7,9.4),(25,31.9),(32,95.9)]; N=[(2,26.5),(5,37.8),(13,83.6),(21,124.9)]
fig,a=plt.subplots(figsize=(10,6),facecolor=bg); a.set_facecolor(bg); a.grid(color=grid,lw=.8,axis='y'); a.set_axisbelow(True); [a.spines[s].set_visible(False) for s in ('top','right')]
for V,c,dx,nm in ((N,org,-.07,'Inner belt only (closer than 2.5 times Earth\'s distance)'),(W,blue,.07,'Whole belt')):
    x=[i+dx for i in range(4)]; a.plot(x,[r for _,r in V],color=c,lw=2,alpha=.55); a.plot(x,[r for _,r in V],'o',color=c,ms=11,mec=bg,mew=2,label=nm)
    for i,(n,r) in zip(x,V):
        lo,hi=r*chi2.ppf(.025,2*n)/2/n,r*chi2.ppf(.975,2*n+2)/2/n; a.plot([i,i],[lo,hi],color=c,lw=2,alpha=.4); a.annotate('%d'%round(r),(i,r),(-12,8) if c==org else (12,-16),textcoords='offset points',ha='right' if c==org else 'left',color=ink,fontsize=11)
a.set_yscale('log'); a.set_ylim(.4,300); a.set_yticks([1,10,100],['1','10','100']); a.minorticks_off(); a.set_xlim(-.4,3.4); a.set_xticks(range(4),['%.1f to %.1f km'%(D(h,.24),D(h,.06)) for h in (14.5,15.5,16.5,17.5)]); a.set_xlabel('Likely size, from the brightness (bright rock to dark rock)'); a.set_ylabel('Fast spinners per 100,000 asteroids'); a.set_title('Smaller asteroids break the 2.2 hour limit more often',loc='left',fontsize=15,color=ink); a.legend(frameon=False,loc='lower right',fontsize=11); fig.tight_layout(); fig.savefig(O+'how_common.png',dpi=120,facecolor=bg)
