"""index of the ground files: number -> file, first row, end row (folders ground and ground_s)"""
import numpy as np,glob,json
F=[f.replace('\\','/') for f in sorted(glob.glob('ground/*.npy'))+sorted(glob.glob('ground_s/*.npy'))+sorted(glob.glob('ground_n/*.npy'))+sorted(glob.glob('ground_z/*.npy'))]; L=[]
for k,f in enumerate(F):
    n=np.array(np.load(f,mmap_mode='r')['n']); assert (np.diff(n.astype(np.int64))>=0).all(); u,i=np.unique(n,return_index=True); L.append(np.c_[u,np.full(len(u),k),i,np.r_[i[1:],len(n)]])
L=np.concatenate(L); L=L[np.unique(L[:,0],return_index=True)[1]]; np.save('gidx.npy',L); json.dump(F,open('gidx.json','w')); print(len(L),'asteroids',len(F),'files')
