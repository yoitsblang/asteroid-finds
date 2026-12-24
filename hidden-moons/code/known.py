from search import *
W=[317,1509,3749,4674,379,1717,17246,22899,1313,1727,2131,3673,5905,4868,2478,762,702,45,87,93,107,121,130,243,283] if len(sys.argv)<2 else [int(x) for x in sys.argv[1:]]
import mrows as M
F=M.files(); idx={}
for f in F:
    a=np.load(f,mmap_mode='r')[:,0]; a=np.array(a).astype(int); h=[n for n in W if n not in idx and (a==n).any()]
    if h:
        A=np.load(f); T=np.load(f.replace('.npy','_t.npy')); o=np.lexsort((A[:,1],A[:,0])); A,T=A[o],T[o]
        for n in h: w=A[:,0]==n; idx[n]=M.rows(n,A[w],T[w])
for n in W:
    if idx.get(n) is None: print(n,'no data'); continue
    q=report(n,idx[n]); print('%6d D %.1f G %.1f N %d chi2/dof %.2f | best P %.3f d, drop %.0f, amplitude %.1f km | after %.2f | next %s'%(n,q['D'],q['G'],q['N'],q['chi0']/q['dof'],q['P'],q['drop'],q['amp'],q['chi1']/(q['dof']-7),q['alt']),flush=True)
