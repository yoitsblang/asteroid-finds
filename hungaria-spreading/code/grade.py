"""Grades of every telescope, star catalogue and two-year stretch from the nightly means against drift-free Gaia orbits: years the stars lag, constant offsets, scatter of a night by number of pictures, and the lasting error of one asteroid in one year. grade.pkl"""
import glob,pickle,numpy as np,sys; sys.path[:0]=['F:/Masses']; import os; os.chdir('F:/Masses'); from pmtest import ang2pix_nest; M_=np.genfromtxt('pmbig_14_18.csv',delimiter=',',names=True); os.chdir('F:/Yark'); PMB=np.zeros((3072,2)); PMB[M_['hp'].astype(int)]=np.c_[M_['a'],M_['d']]
nm=lambda x:chr(int(x)//65536)+chr(int(x)//256%256)+chr(int(x)%256)
def key(o): return o[:,1].astype(np.int64)*256+o[:,2].astype(np.int64)
def yr2(t): return np.floor((t+2451545-2449353.5)/730.5).astype(np.int64)   # two-year bins from 1994.0
def kbin(k): return np.select([k<1.5,k<2.5,k<4.5],[0,1,2],3)
if __name__=='__main__':
    Q={}; F=sorted(glob.glob('night/[syz]*.pkl'))[:int(sys.argv[1]) if len(sys.argv)>1 else 25]; D=[];U=[]
    for f in F:
        P=pickle.load(open('out/'+os.path.basename(f),'rb'))
        for n,o in pickle.load(open(f,'rb')).items():
            if P[n]['sv']<8e-3: g=np.isfinite(o[:,4]); D.append(o[g][:,:6]); U.append(np.full(g.sum(),n)); 
    D=np.concatenate(D); U=np.concatenate(U); sky=None
    print(len(np.unique(U)),'asteroids',len(D),'nights')
    G=key(D)*32+yr2(D[:,0]); o=np.argsort(G,kind='stable'); D,U,G=D[o],U[o],G[o]; g,i=np.unique(G,return_index=True); C={}
    for q,a,b in zip(g,i,np.r_[i[1:],len(G)]):
        if b-a<60: continue
        d,u=D[a:b],U[a:b]; r=d[:,4:6].astype(float); m=np.median(r,0); s=np.percentile(abs(r-m),68,axis=0); w=(abs(r-m)<4*s).all(1); m=r[w].mean(0); e=np.clip(r-m,-4*s,4*s); kb=kbin(d[:,3]); sb=[]
        for k in range(4): x=e[kb==k]; sb.append(np.sqrt((x**2).mean(0)) if len(x)>30 else [np.nan]*2)
        sb=np.array(sb); 
        for k in range(1,4): sb[k]=np.where(np.isfinite(sb[k]),sb[k],sb[k-1])
        for k in range(2,-1,-1): sb[k]=np.where(np.isfinite(sb[k]),sb[k],sb[k+1])
        y=u.astype(np.int64)*100+np.floor(d[:,0]/365.25).astype(np.int64)%100; v,ix=np.unique(y,return_inverse=True); c=np.bincount(ix); last=[]
        for j in (0,1): z=e[:,j]; me=np.bincount(ix,z)/c; h=c>=3; vv=(np.bincount(ix,(z-me[ix])**2)[h]).sum()/max((c[h]-1).sum(),1); last.append(np.sqrt(max((me[h]**2-vv/c[h]).mean(),25.)) if h.sum()>15 else .3*s[j])
        C[int(q)]=dict(n=b-a,m=m*(b-a)/(b-a+50.),s=np.maximum(sb,15.),b=np.array(last))
    pickle.dump(C,open('grade.pkl','wb')); print(len(C),'grades')
    for q in sorted(C,key=lambda q:-C[q]['n'])[:45]: c=C[q]; k=q//32; print(nm(k//256),chr(k%256),1994+2*(q%32),'nights %6d offset %4.0f %4.0f'%(c['n'],*c['m']),'one night by pictures 1,2,3-4,5+: RA',np.round(c['s'][:,0]),'Dec',np.round(c['s'][:,1]),'lasting %.0f %.0f'%tuple(c['b']))
