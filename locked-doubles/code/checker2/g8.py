import sys; sys.path.insert(0,'F:/Lopside/referee2'); sys.argv=['x','1722','0']; src=open('F:/Lopside/referee2/t11.py').read().split("B=pickle.load")[0].replace("TM=float(sys.argv[2])","TM=0"); exec(src)
from phot import do; from g3 import raw,clean,P0; import g4
c,x=pickle.load(open('t11_1722.pkl','rb')); s,rr=report(d,x,sh); print('freer pair',[(int(g),'n %d chi2 %.0f'%((d.g==g).sum(),np.minimum((rr[d.g==g]/d.e[d.g==g])**2,25).sum())) for g in np.unique(d.g)]); C,A,R=sh(x); o=pickle.load(open('obj_1722.pkl','rb'))
for lab,y in (('plain pair A',o['two'][0][1]),('plain pair B',o['two'][1][1])): s,rr=report(d,y,two); print(lab,[(int(g),'chi2 %.0f'%np.minimum((rr[d.g==g]/d.e[d.g==g])**2,25).sum()) for g in np.unique(d.g)])
# controls
P=29.058; T0=np.median(raw(('46_2','46_3'),0)[:,0]); off=T0*24/P-T0*24/P0; q=np.load('g4q.npy')
from g3 import WW
for dx,dy in ((0,0),(7,0),(-7,0)):
    F=[];Q=[];CC=[];SK=[]
    for ccd in (2,): 
        o=do(1722,46,4,ccd,dx,dy,Wd=1.,rin=5. if dx==0 else 12.); T=o['t']-2460000; k=np.isfinite(o['A'][:,2]); g=np.zeros(len(T),bool)
        for a,b in WW['46_2']: g|=(T>a)&(T<b)
        k&=g; F.append(o['A'][k,2]); Q.append((T[k]*24/P-off)%1); CC.append(o['C'][k]); SK.append(o['SK'][k,0])
    f,p,cc,sk=np.concatenate(F),np.concatenate(Q),np.vstack(CC),np.concatenate(SK); w=lambda x:(x+.5)%1-.5; dip=np.zeros(len(p),bool); mid=dip.copy()
    for c0,g_ in zip(q[:2],q[3:5]): dip|=(abs(w(p-c0+g_/2))<.012)|(abs(w(p-c0-g_/2))<.012); mid|=abs(w(p-c0))<.010
    m=lambda v,k:np.median(v[k]); er=lambda v,k:1.25*1.48*np.median(abs(v[k]-np.median(v[k])))/k.sum()**.5; out=~dip&~mid
    print('offset',(dx,dy),'flux in dips %.2f+-%.2f, between them %.2f+-%.2f, elsewhere %.2f+-%.2f'%(m(f,dip),er(f,dip),m(f,mid),er(f,mid),m(f,out),er(f,out)),'| star background %.0f %.0f %.0f'%(m(cc[:,2],dip),m(cc[:,2],mid),m(cc[:,2],out)),'local sky %.3f %.3f %.3f'%(m(sk,dip),m(sk,mid),m(sk,out)),'centroid x %.2f %.2f %.2f y %.2f %.2f %.2f'%(m(cc[:,0],dip),m(cc[:,0],mid),m(cc[:,0],out),m(cc[:,1],dip),m(cc[:,1],mid),m(cc[:,1],out)) if dx==0 else '')
# period of the double dip: template with free period, forced near daily and 13.7 d/n rhythm
D=raw(('46_2','46_3'),0); f,k,s=clean(D); print('longest daily / turn commensurability: turns per day %.4f'%(24/P))
