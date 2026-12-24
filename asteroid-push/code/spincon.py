"""per family: share of forward spinners on the outer side minus the inner side, joined over families (a one-sided or lopsided family cannot fake it)"""
import numpy as np
L=np.load('spinq.npy'); x,g,nt,ba=L[:,2],L[:,3],L[:,4],L[:,5]; fam=L[:,1]; w0=abs(g)>.2
def con(w):
    a=b=0.
    for f in np.unique(fam[w]):
        o=w&(fam==f)&(x>0); i=w&(fam==f)&(x<0); no,ni=o.sum(),i.sum()
        if no<4 or ni<4: continue
        po,pi=(g[o]>0).mean(),(g[i]>0).mean(); W=no*ni/(no+ni); a+=W*(po-pi); b+=W
    return (a/b,np.sqrt(.25/b),b) if b>5 else (np.nan,np.nan,b)
for lab,xx in (('0.3<|x|<0.6',(abs(x)>.3)&(abs(x)<.6)),('0.6<|x|<1',abs(x)>=.6)):
    print(lab); 
    for a_,b_ in ((0,30),(30,40),(40,50),(50,65),(65,300)): print('  points %3d-%3d'%(a_,b_),' | '.join('%s %.2f+-%.2f'%(l,*con(w0&xx&(nt>=a_)&(nt<b_)&m)[:2]) for l,m in (('b/a<.55',ba<.55),('.55-.7',(ba>=.55)&(ba<.7)),('.7-.85',(ba>=.7)&(ba<.85)),('>.85',ba>=.85),('all',ba>0))))
