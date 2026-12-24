"""TESS curve seen most from the side, with both fits, for a list of asteroids. sheet.py OUT.png n,n,n"""
import sys,os; out=sys.argv[1]; NN=[int(x) for x in sys.argv[2].split(',')]; exec(open('F:/Lopside/figpf.py',encoding='utf8').read().split("def load(N):")[0])
def load(N): sys.argv=['polefree.py',str(N),'1','touch']; ns={'__name__':'x'}; exec(code,ns); ns['OUT']=pickle.load(open(f'F:/Lopside/ztf/pf_{N}_1_touch.pkl','rb')); return ns
s=open('F:/Lopside/figpf.py',encoding='utf8').read(); exec(s[s.index('def best('):s.index("if __name__=='__main__':")])
P=[]
for N in NN:
    if not os.path.exists(f'F:/Lopside/ztf/pf_{N}_1_touch.pkl'): continue
    ns=load(N); L=ns['LCS']
    if not L: continue
    c=[]
    for i in range(len(L)):
        try: t,y,lat=curve(ns,i,best(ns)); c.append((abs(lat[0])+abs(lat[1]),i,L[i],lat))
        except Exception as e: print(N,L[i],repr(e)[:80])
    if c: c.sort(); P.append((N,ns,c[0]))
nc=4; nr=-(-len(P)//nc); fig,ax=plt.subplots(nr,nc,figsize=(15,2.9*nr),squeeze=False)
for x in ax.flat[len(P):]: x.axis('off')
for x,(N,ns,c) in zip(ax.flat,P): panel(x,ns,c[1],f'({N}) s{c[2].split("_")[1]}  {c[3][0]:.0f}°, Sun {c[3][1]:.0f}°','%.1f'%ns['sp']['P']); x.set_xlabel('')
fig.tight_layout(); fig.savefig(out,dpi=75)
