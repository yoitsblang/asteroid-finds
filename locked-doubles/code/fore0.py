"""frozen forecast for Gaia, all pairs: strength = measured loss / foretold loss, on points where the frozen pair foretells a loss over .03 mag"""
import sys,os,json,re,glob; exec(open('F:/Lopside/figpf.py',encoding='utf8').read().split("if __name__=='__main__':")[0]); F='F:/Lopside/fore0.json'; R=json.load(open(F)) if os.path.exists(F) else {}
for f in sorted(glob.glob('F:/Lopside/ztf/pf_*_0_touch.pkl')):
    N=int(re.search(r'pf_(\d+)_0',f)[1]); 
    if str(N) in R: continue
    try:
        ns=load(N)
        if ns.get('NOG'): R[str(N)]=None; continue
        o={}
        for k in ('one','touch',best(ns)):
            u,p,r=ns['OUT'][k]; e,b=ns['gaia'](u,r[1],p); o['apart' if k not in('one','touch') else k]=float(np.sqrt(np.mean(np.minimum(abs(e),.3)**2)))
        g=b>.03; y=b-(e-np.median(e[~g])); s=1.4826*np.median(abs(e[~g]-np.median(e[~g]))); o.update(n=int(len(b)),loss=int(g.sum()),strength=float((y[g]*b[g]).sum()/(b[g]**2).sum()) if g.any() else None,err=float(s/np.sqrt((b[g]**2).sum())) if g.any() else None,pred=b[g].tolist(),meas=y[g].tolist()); R[str(N)]=o; print(N,{k:(round(v,3) if isinstance(v,float) else v) for k,v in o.items() if k not in('pred','meas')},flush=True)
    except Exception as x: print(N,repr(x)[:100])
json.dump(R,open(F,'w'))
