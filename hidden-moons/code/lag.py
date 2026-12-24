from lc import *
R=np.load('ctrl.npy'); J={int(k) for k in json.load(open('johnston.json'))}; B=[0.04,.12,.2,.3,.45,.6,.8,1.05,1.3,1.6,2.1,2.6,3.3,4.2,5.5,7.5,11,16,25]; n=R[:,0].astype(int); fl={k for k,v in LC.items() if v['bin'] in('B','M')}; u,s=np.unique(n,return_index=True); 
def per(k):
    try: return float(LC[k]['P'])
    except Exception: return np.nan
def run(K,nm):
    S=np.zeros(len(B)-1); C=np.zeros(len(B)-1); V=0; M=0
    for k in K:
        r=R[n==k]; r=r[np.argsort(r[:,1])]; t,y=r[:,1],r[:,2]; v=max((y**2).mean()-1,.3); y=np.clip(y,-6,6)/np.sqrt(v); i,j=np.triu_indices(len(t),1); d=t[j]-t[i]; q=np.digitize(d,B)-1; ok=(q>=0)&(q<len(S)); np.add.at(S,q[ok],(y[i]*y[j])[ok]); np.add.at(C,q[ok],1)
    print(nm,len(K),' '.join('%.2f:%+.2f'%(np.sqrt(a*b),x/c) if c>20 else '-' for a,b,x,c in zip(B[:-1],B[1:],S,C)))
o=np.load('jit.npy'); cc=dict(zip(o[:,0].astype(int),o[:,2]/(o[:,1]-7))); jt=[k for k in u if cc[k]>2.5]; kn=[k for k in jt if k in J or k in fl]; un=[k for k in jt if k not in kn]; run(kn,'known doubles'); run(un,'unlisted'); run([k for k in un if 2.1<per(k)<4],'unlisted, fast spin'); run([k for k in un if 5<per(k)<30],'unlisted, 5-30 h'); run([k for k in un if per(k)>=30],'unlisted, over 30 h'); run([k for k in u if cc[k]<1.3],'quiet')
