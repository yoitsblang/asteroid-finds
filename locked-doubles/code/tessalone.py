"""does TESS by itself show the hiding? misfit of the TESS points alone in the final joint fits, one / touching / apart (checker's advice of 24 Dec)"""
import pickle,json,os,numpy as np; exec(open('F:/Lopside/final.py',encoding='utf8').read().split("if __name__=='__main__':\n    from coll")[0]); R={}
for o in O:
    u=o['u']; D=pickle.load(open(f'F:/Lopside/ztf/multi_{u}_touch.pkl','rb')); f=next((p for p in(f'F:/Lopside/ztf/pf_{u}_1_touch.pkl',f'F:/Lopside/ztf/pf_{u}_0_touch.pkl') if os.path.exists(p)),None)
    if not f: print(u,'no fit file'); continue
    T=pickle.load(open(f,'rb')); b=np.asarray(D['blk']); L=len(D['LCS']); s=b<L; k=min((k for k in T if k not in('one','touch')),key=lambda k:T[k][2][0]); e={q:(T[q][2][3][:len(b)][s]**2).sum() for q in('one','touch',k)}; n=int(s.sum()); R[u]=dict(n=n,months=L,one=float(e['one']),touch=float(e['touch']),apart=float(e[k]),tot=float(T[k][2][0]))
    if n: m=(min(e['one'],e['touch'])-e[k])/max(1,e[k]/n); R[u]['m']=float(m); print(o['grp'],'known' if o['known'] else '',u,'months',L,'points',n,'one %.0f touching %.0f apart %.0f'%(e['one'],e['touch'],e[k]),'TESS margin %.0f'%m,'all %.0f'%o['m'])
json.dump(R,open('F:/Lopside/tessalone.json','w'))
