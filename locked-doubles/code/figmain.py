import sys; sys.argv=['x','none']; exec(open('F:/Lopside/tess/two.py',encoding='utf8').read().split("if __name__")[0]); import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'Segoe UI','font.size':11}); fig,ax=plt.subplots(2,2,figsize=(10.4,7.2),sharey=True); INK='#1d2733'; G='#5b6675'; RED='#b23a4b'; BL='#2f6fb0'
for x,(f,t,s) in zip(ax.flat,(('16941_21_1_3','(16941) seen edge-on, early 2020','new'),('6916_58_1_1','(6916) Lewispearce, 7° from edge-on, 2022','new'),('16941_2_1_1','(16941) again, seen 21° from edge-on, 2018',''),('761_46_2_3','(761) Brendelia, a known double, edge-on, 2021',''))):
    p=f'F:/Lopside/tess/two_{f}.pkl'; d=pickle.load(open(p,'rb'))['d'] if os.path.exists(p) else fold(f); ok=np.isfinite(d['F']); q=d['q'][ok]; j=json.load(open(f'F:/Lopside/tess/{f}.json')); m=np.array(j['mod']); 
    # convex curve: shift so that it fits best (its period has few decimals)
    qm=(np.arange(40)+.5)/40; sh=min(np.arange(-.12,.121,.005),key=lambda z:np.sum(np.minimum(((d['F'][ok]-np.interp((q+z)%1,qm,m,period=1)*np.median(d['F'][ok]))/.05)**2,6))); fit=pickle.load(open(p,'rb'))['fit'] if os.path.exists(p) else None
    if fit is not None: c0=q[np.argmin(fit)]
    else: qq=(np.arange(200)+.5)/200; c0=qq[np.argmin(np.interp((qq+sh)%1,qm,m,period=1))]
    X=(q-c0+.25)%1; o=np.argsort(X); med=np.median(d['F'][ok]); xx=np.linspace(0,1,300); x.plot(xx,100*np.interp((xx+c0-.25+sh)%1,qm,m,period=1),color=BL,lw=1.6,zorder=2); 
    if fit is not None: x.plot(X[o],100*fit[o]/med,color=RED,lw=1.6,zorder=3)
    x.errorbar(X,100*d['F'][ok]/med,100*d['e'][ok]/med,fmt='o',ms=3.4,color=G,lw=.7,zorder=1); x.set_title(t,loc='left',weight='bold',color=INK,fontsize=11.5); x.set_xlim(0,1); x.set_xticks([0,.25,.5,.75,1],['0','¼ turn','½','¾','1']); x.grid(axis='y',color='#e6e9ee',lw=.8); x.set_axisbelow(True)
    for z in('top','right','left'): x.spines[z].set_visible(False)
    x.tick_params(axis='y',length=0)
for x in ax[:,0]: x.set_ylabel('brightness, % of usual')
ax[0,0].text(.31,47,'two bodies',color=RED,weight='bold'); ax[0,0].text(.345,62,'one body,\npublished shape',color=BL,weight='bold'); fig.tight_layout(h_pad=1.6); fig.savefig('F:/Lopside/eclipses.png',dpi=170)
