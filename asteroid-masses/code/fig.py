import csv,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'Segoe UI','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#c3c2b7','xtick.color':'#52514e','ytick.color':'#52514e','axes.labelcolor':'#52514e','text.color':'#0b0b0b'})
R=list(csv.DictReader(open('pub/masses.csv',encoding='utf8'))); F=lambda r,k:float(r[k]) if r[k] else np.nan
fig,(a,b)=plt.subplots(1,2,figsize=(11.4,4.9),facecolor='#fcfcfb')
for q in (a,b): q.set_facecolor('#fcfcfb'); q.grid(axis='y',color='#e1e0d9',lw=.8); q.set_axisbelow(True); q.tick_params(length=0,which='both')
S=[r for r in R if r['GM_JPL_2025']]; x=np.array([F(r,'mass_1e18kg') for r in S]); y=np.array([100*(F(r,'GM_km3_s2')/F(r,'GM_JPL_2025')-1) for r in S]); e=np.array([100*np.hypot(F(r,'GM_error'),F(r,'error_JPL_2025'))/F(r,'GM_JPL_2025') for r in S])
a.axhline(0,color='#898781',lw=1); a.errorbar(x,y,e,fmt='o',ms=4.5,color='#a9c8ee',ecolor='#dbe7f6',elinewidth=1,mec='#5b95dc',mew=.6,label='NASA/JPL list 2025',zorder=2)
M={4:(259.076,.001),1:(938.35,.02),21:(1.7,.02),22:(7.7,.4),31:(16.5,2.6),41:(6.1,.9),45:(5.8,.1),87:(14.3,.5),130:(6.4,.2),216:(3.0,.3)}; D={int(r['number']):r for r in R}
X=np.array([F(D[n],'mass_1e18kg') for n in M]); Y=np.array([100*(F(D[n],'mass_1e18kg')/M[n][0]-1) for n in M]); EY=np.array([100*np.hypot(F(D[n],'mass_error'),M[n][1]*F(D[n],'mass_1e18kg')/M[n][0])/M[n][0] for n in M]); print(np.round(Y,2),np.round(EY,2))
a.errorbar(X,Y,EY,fmt='D',ms=7,color='#eb6834',ecolor='#eb6834',elinewidth=2,mec='#fcfcfb',mew=1.2,label='Weighed by a moon or a spacecraft',zorder=4); a.set_xscale('log'); a.set_ylim(-60,75); a.set_xlabel('Mass, billion billion kg'); a.set_ylabel('Mine against theirs, %'); a.set_title('The masses agree with the outside checks',loc='left',fontsize=12,fontweight='semibold'); a.legend(frameon=False,loc='upper right',fontsize=10)
for n in (1,4): a.annotate(D[n]['name'],(F(D[n],'mass_1e18kg'),0),xytext=(0,-18),textcoords='offset points',ha='center',color='#52514e',fontsize=10)
G=[('P and D',('P','D')),('C',('C','Ch','B','Cb','Cgh')),('S',('S','K','L','Q')),('M',('M',))]; rng=np.random.default_rng(2)
for i,(nm,t) in enumerate(G):
    d=[(F(r,'density_g_cm3'),F(r,'density_error')) for r in R if r['type'] in t and F(r,'times_error')>8 and F(r,'density_error')/F(r,'density_g_cm3')<.2]; v=np.array([p for p,_ in d]); j=i+rng.uniform(-.24,.24,len(v)); b.plot(j,v,'o',ms=7,color='#2a78d6',mec='#fcfcfb',mew=1,alpha=.85); m=np.median(v); b.plot([i-.32,i+.32],[m,m],color='#0b0b0b',lw=2); b.text(i+.36,m,'%.1f'%m,va='center',fontsize=11); print(nm,len(v),round(m,2))
b.axhline(1,color='#898781',lw=1,ls=(0,(4,3))); b.text(3.45,1.04,'water',ha='right',color='#52514e',fontsize=10); b.set_xticks(range(4)); b.set_xticklabels(['P, D\n(dark, icy?)','C\n(dark, clay)','S\n(stony)','M\n(metal-rich?)']); b.set_xlim(-.6,3.7); b.set_ylim(0,6); b.set_ylabel('Density, g per cubic cm'); b.set_title('Weight shows what they are made of',loc='left',fontsize=12,fontweight='semibold')
fig.tight_layout(w_pad=3); fig.savefig('pub/masses.png',dpi=130)
