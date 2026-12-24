"""extra loss: how much darker than the best single body, foretold by the pair and measured. Gaia (fits without Gaia) and ATLAS (fits without ATLAS), all likely new pairs together"""
import sys,os; src=open('F:/Lopside/atlas/grade.py',encoding='utf8').read().split("if __name__=='__main__':\n    LST")[0]; sys.argv=['x','90','1','0']; exec(src); FP='F:/Lopside/atlas/extra.pkl'; T0=time.time(); s0=open('F:/Lopside/figpf.py',encoding='utf8').read(); G0={}; exec(s0.split("if __name__=='__main__':")[0],G0)
exec(open('F:/Lopside/final.py',encoding='utf8').read().split("if __name__=='__main__':\n    from coll")[0]); K={} if not os.path.exists(FP) else pickle.load(open(FP,'rb')); LL=[o['u'] for o in O if o['grp']!='x']
for u_ in LL:
    if u_ in K or time.time()-T0>80: continue
    ns=load(u_); t,red,X,ok,Y,g=model(ns,u_); b=best(ns); e={k:resid((red-Y[k][0]-Y[k][1])[ok],X[ok]) for k in ('one','touch',b)}; r=dict(a=(e['one'][0]-e[b][0],e['one'][0],e['touch'][0]-e[b][0],e['touch'][0],e[b][1],np.floor(t[ok])))
    if os.path.exists(f'F:/Lopside/ztf/pf_{u_}_0_touch.pkl'):
        n0=G0['load'](u_)
        if not n0.get('NOG'): b0=best(n0); eg={k:n0['gaia'](n0['OUT'][k][0],n0['OUT'][k][2][1],n0['OUT'][k][1])[0] for k in('one','touch',b0)}; r['g']=(eg['one']-eg[b0],eg['one'],eg['touch']-eg[b0],eg['touch'])
    K[u_]=r; pickle.dump(K,open(FP,'wb'))
print(len(K),'of',len(LL))
