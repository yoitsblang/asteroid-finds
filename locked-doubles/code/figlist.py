"""page pictures: twelve new pairs seen from the side; share of pairs by length of the turn"""
import sys,os,json; exec(open('F:/Lopside/sheet.py',encoding='utf8').read().split("P=[]\n")[0].replace("out=sys.argv[1]; NN=[int(x) for x in sys.argv[2].split(',')]; ",""))
NM=json.load(open('F:/Lopside/names.json')); APP='C:/Users/HP-Omen/Documents/Discoveries/page/img/'
T=[46998,29866,44951,16720,20647,32487,37287,34873,24171,15321,27483,11211]; Q=[]
for N in T:
    ns=load(N); L=ns['LCS']; c=min((abs(curve(ns,i,best(ns))[2][0])+abs(curve(ns,i,best(ns))[2][1]),i) for i in range(len(L))); Q.append((N,ns,c[1]))
def draw(nr,nc,size,fs,out,Q,dpi):
    plt.rcParams.update({'font.size':fs}); fig,ax=plt.subplots(nr,nc,figsize=size,sharex=True)
    for x,(N,ns,i) in zip(ax.flat,Q):
        panel(x,ns,i,NM[str(N)]['name'],'%.1f'%ns['sp']['P']); x.set_xlabel(''); x.set_ylim(28,112); x.set_yticks([40,60,80,100],['40%','60%','80%','100%']); x.set_xticks([0,.5,1],['0','½ turn','1 turn']); x.set_title(NM[str(N)]['name']+', %.1f h'%ns['sp']['P'],loc='left',fontsize=fs); x.spines['left'].set_visible(False); x.tick_params(axis='y',length=0)
    h,l=ax.flat[0].get_legend_handles_labels(); fig.legend(h,['best single rounded body','two bodies','TESS'],loc='lower center',ncol=3,frameon=False,fontsize=fs); fig.tight_layout(rect=(0,.04 if nr<5 else .025,1,1)); fig.savefig(out,dpi=dpi); plt.close(fig)
draw(4,3,(12,12.5),13,'F:/Lopside/new-pairs.png',Q,90); draw(4,2,(6.4,11),11.5,APP+'double_list.png',Q[:8],120)
