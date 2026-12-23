"""ZTF brightness around the start. usage: datefig.py OUTDIR"""
import sys,io,contextlib; sys.path.insert(0,'F:/AsteroidPairs/comet')
with contextlib.redirect_stdout(io.StringIO()): import onset
import numpy as np,datetime as dt,csv,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt,matplotlib.dates as md
O=sys.argv[1]; T1,T2,B,G='#191919','#666666','#257de0','#a8a8a8'; plt.rcParams.update({'font.family':'Segoe UI','font.size':11,'text.color':T1,'axes.edgecolor':'#cccccc','xtick.color':T2,'ytick.color':T2,'axes.labelcolor':T2})
D=np.array([dt.datetime.fromisoformat(d) for d in onset.D]); X=onset.X; k=(X[:,1]<.5)&(D<dt.datetime(2024,10,31)); s=D<dt.datetime(2024,8,1)
fig,a=plt.subplots(figsize=(10,4.8)); a.axvspan(dt.datetime(2024,7,18),dt.datetime(2024,8,8),color='#eef4fc',lw=0,zorder=0); a.axhline(1,color='#cccccc',lw=1,zorder=1)
for q,c in ((k&s,G),(k&~s,B)): a.errorbar(D[q],X[q,0],X[q,1],fmt='o',ms=7,color=c,mec='w',mew=1,elinewidth=1.4,ecolor=c,alpha=.95,zorder=3)
t0=dt.datetime(2024,7,30); a.plot([dt.datetime(2024,7,1),t0,t0+dt.timedelta(5),dt.datetime(2024,9,14)],[.83,.83,1.74,1.74],color=T1,lw=1.5,zorder=2)
a.set_ylim(0,2.75); a.set_xlim(dt.datetime(2024,6,28),dt.datetime(2024,10,29)); a.set_yticks([0,.5,1,1.5,2,2.5],['0','0.5','1 = normal','1.5 times','2 times','2.5 times']); a.xaxis.set_major_locator(md.MonthLocator()); a.xaxis.set_major_formatter(md.DateFormatter('%B')); a.grid(axis='y',color='#eeeeee',lw=.8); a.set_axisbelow(True); a.tick_params(length=0); [a.spines[x].set_visible(False) for x in ('top','right')]
a.text(dt.datetime(2024,8,9),2.6,'shaded: when the tail directions say the dust came off',color=T2,fontsize=10,va='center'); a.set_ylabel('Light compared with a normal year'); a.set_title('Palomar (ZTF), night by night in 2024: the jump comes at the same time',loc='left',fontsize=12.5); plt.tight_layout(); plt.savefig(O+'/date.png',dpi=130,facecolor='w')
w=csv.writer(open(O+'/ztf_by_night.csv','w',newline='')); w.writerow(['date_utc','light_vs_normal_year','error']); [w.writerow([d.date(),'%.2f'%m,'%.2f'%e]) for d,(m,e) in zip(D,X)]
