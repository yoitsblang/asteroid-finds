import sys; F_=sys.argv[2:]; OUT=sys.argv[1]; sys.argv=['x','none']; exec(open('F:/Lopside/tess/two.py',encoding='utf8').read().split("if __name__")[0]); import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig,ax=plt.subplots(1,len(F_),figsize=(6.5*len(F_),4.5),squeeze=False)
for x,f in zip(ax[0],F_):
    d=fold(f); t,q,y,W=d['raw']; m=np.nanpercentile(d['F'],95); h=t<np.median(t); 
    for s,c in ((h,'#2f7fc1'),(~h,'#b23a4b')):
        b=(q[s]*70).astype(int); Y=np.array([np.median(y[s][b==k]) if (b==k).sum()>1 else np.nan for k in range(70)]); x.plot((np.arange(70)+.5)/70,100*Y/m,'o-',ms=3.5,lw=.8,color=c)
    x.set_title(f+' halves of the month'); x.grid(alpha=.3)
fig.tight_layout(); fig.savefig(OUT,dpi=75)
