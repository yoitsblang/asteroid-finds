import pickle,numpy as np
def load(n,s,ap=2,bin_h=1/3.,snr=True):
    o=pickle.load(open(f'F:/Lopside/referee2/lc_{n}_{s}.pkl','rb')); F=o['A'][:,ap]; k=np.isfinite(F)&(o['SK'][:,1]<4*np.nanmedian(o['SK'][:,1])); w=o['radii'][ap]
    b=np.floor((o['t']-o['t'][k][0])*24/bin_h).astype(int); R=[]
    for u in np.unique(b[k]):
        j=np.where(k&(b==u))[0]; f=F[j]
        if len(j)<2: continue
        m=np.median(f); s=1.4826*np.median(abs(f-m)) if len(j)>3 else 9e9; g=abs(f-m)<4*s+1e-9; f=f[g]; jj=j[g]; q=int(np.median(jj)); d=np.nanmedian(np.abs(np.diff(F[k])))/.6745/np.sqrt(2)
        R.append([o['t'][jj].mean(),f.mean(),d/np.sqrt(len(jj)),o['red'][q],o['al'][q],*o['E'][q],*o['S'][q],np.median(o['C'][jj,0]),np.median(o['C'][jj,1]),np.median(o['C'][jj,2]),o['SK'][jj,0].mean(),np.median(o['A'][jj,4]),np.median(o['A'][jj,0])])
    return np.array(R)
