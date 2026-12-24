import pickle,glob,sys,numpy as np; sys.path.insert(0,'F:/Lopside/referee2'); from geom import pole,ang
S=[1313,9607,15321,27483,34873,35618,11511]; z=pickle.load(open('F:/Lopside/wide/zbig.pkl','rb')); A={u:[(r['model'],r['src'],r['P'],r['lam'],r['bet']) for r in z if r['u']==u] for u in S}
import json; C={c['u']:c for c in json.load(open('F:/Lopside/cat.json'))}
f=sorted(glob.glob('F:/Lopside/tess/lc/1313_*.pkl'))[0]; o=pickle.load(open(f,'rb')); print({k:(np.shape(v) if not np.isscalar(v) else v) for k,v in o.items()} if isinstance(o,dict) else type(o))
for u in S: print(u,'P',C[u]['P'],'axes',A[u], [x.split('\\')[-1].split('/')[-1] for x in glob.glob(f'F:/Lopside/tess/lc/{u}_*.pkl')])
print(C[11511])
