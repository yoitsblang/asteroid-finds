import numpy as np,sys; sys.path.insert(0,'F:/AsteroidPairs/comet')
P='F:/AsteroidPairs/bulk/phot/'; O='F:/AsteroidPairs/comet/p1/'; S=['T05','T08','M22','W68','R17','I41','F51','F52','G96','703','V06','I52','X05','C57']; day=lambda t:str(np.datetime64('1858-11-17')+np.timedelta64(int(t-2400000.5),'D'))
def get(n):
    c=n//50000; A=np.load(P+f'{c:03d}.npy',mmap_mode='r'); Z=np.load(O+f'{c:03d}.npy',mmap_mode='r'); g=np.nonzero(np.asarray(Z['e'])!=-32000)[0]; k=np.asarray(A['n'][g])==n; g2=g[k]; e=np.load(O+f'e3_{c:03d}.npy',mmap_mode='r')[np.nonzero(k)[0]]/1000.; return np.array(A[g2]),np.array(Z[g2]),e
if __name__=='__main__':
    for n in map(int,sys.argv[1:]):
        A,Z,e=get(n); t=A['t']; o=np.argsort(t); A,Z,e,t=A[o],Z[o],e[o],t[o]; s=np.r_[0,np.cumsum(np.diff(t)>70)]; print('##',n)
        for q in range(s[-1]+1):
            i=s==q; b=((t-t[i][0])//30).astype(int); L=[]
            for z in np.unique(b[i]):
                w=i&(b==z); c=[]
                for x in np.unique(A['s'][w].astype(int)*256+A['b'][w]):
                    v=w&(A['s'].astype(int)*256+A['b']==x)
                    if v.sum()>=2: c.append('%s%s %+.2f(%d)'%(S[x//256],chr(x%256),np.median(e[v]),v.sum()))
                if c: L.append(day(t[w].mean())+' r%.2f: '%Z['r'][w].mean()+' '.join(c))
            print('\n'.join(L))
