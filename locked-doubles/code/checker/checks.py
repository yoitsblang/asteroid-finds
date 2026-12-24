import pickle,numpy as np; from foldmine import *
for tag,Pm in (('16941_21_1_3',25.348),('6916_58_1_1',23.478)):
    O=pickle.load(open(f'lc_{tag}.pkl','rb')); D=pickle.load(open(f'my_{tag}.pkl','rb')); P,T0=D['P'],D['T0']; med=np.nanmedian(O['main'])
    print(tag)
    # star background level under the asteroid and ring noise, in dips against outside
    t=O['t']-O['dist']*499.004784/86400; q=((t-T0)/P)%1; k=np.isfinite(O['main']); ind=k&((q<.03)|(q>.97)|(abs(q-.5)<.03)); outd=k&~ind
    for key in ('main_S','main_R'): print('  %s in dips %.1f outside %.1f'%(key,np.nanmedian(O[key][ind]),np.nanmedian(O[key][outd])))
    # full cycle or half: does the true turn beat half a turn; first/second half of the month; author's flux on the same frames
    y=D['y']; tt=D['t']; h=tt<np.median(tt); 
    for nm,kk in (('first half',h),('second half',~h)):
        m,s,n=folded(D['q'][kk],y[kk],50); print('  %s dip1 %.2f dip2 %.2f shoulders %.2f'%(nm,np.nanmin(np.r_[m[:3],m[-3:]]),np.nanmin(m[22:28]),np.nanmedian(np.r_[m[4:7],m[43:46]])))
    L=pickle.load(open(f'F:/Lopside/tess/lc/{tag}.pkl','rb')); a=np.interp(tt,L['t'],L['F']*10**(.4*(L['V']-np.nanmedian(L['V'])))/np.nanmedian(L['F'])); near=np.array([np.min(abs(L['t'][np.isfinite(L['F'])]-z)) for z in tt]) if len(tt)<3000 else None; k2=np.isfinite(a)&(near<.01); print('  against the author\'s curve on %d common frames: correlation %.3f, median ratio scatter %.3f'%(k2.sum(),np.corrcoef(y[k2],a[k2])[0,1],1.4826*np.median(abs(y[k2]-a[k2]-np.median(y[k2]-a[k2])))))
    # moments: dip times drift? fit each half's dip centre
    c=[]
    for kk in (h,~h):
        for c0 in (0.,.5):
            dq=(D['q'][kk]-c0+.5)%1-.5; i=abs(dq)<.06; w=np.clip(.85-y[kk][i],0,1); c.append((w*dq[i]).sum()/w.sum())
    print('  dip centres (turns) first half %.4f %.4f second half %.4f %.4f'%tuple(np.array(c)))
