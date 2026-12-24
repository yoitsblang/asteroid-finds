from search import *
import csv
o=np.load('jit.npy'); J={int(k):v for k,v in json.load(open('johnston.json')).items()}; P={int(r['number_mp']) for r in csv.DictReader(open('lit/dr4phys.csv'))}; n=o[:,0].astype(int); N,D,G,a=o[:,1],o[:,3],o[:,4],o[:,5]; c=o[:,2]/(N-7); coh=o[:,10]/np.maximum(o[:,11],1e-9); kn=np.isin(n,list(J)); dr=np.isin(n,list(P)); belt=(a>1.7)&(a<4.2)&(D<40); print('DR4 candidates',len(P),'in my sample',dr.sum(),'known among them',len(P&set(J)))
for lo,hi in ((8,15),(15,16),(16,17),(17,18),(18,19),(19,20),(20,21.5)):
    w=belt&(G>=lo)&(G<hi); print('G %d-%d'%(lo,hi),' | '.join('jitter %.1f-%.1f: %d, known %d, DR4 list %d, neither %d'%(x,y,(w&(c>=x)&(c<y)).sum(),(w&kn&(c>=x)&(c<y)).sum(),(w&dr&(c>=x)&(c<y)).sum(),(w&~dr&~kn&(c>=x)&(c<y)).sum()) for x,y in ((0,1.3),(1.8,2.5),(2.5,4),(4,99))))
w=belt&(G<18); print('median jitter of DR4 list, G<18: %.2f (%d); known not in DR4 list %.2f (%d)'%(np.median(c[w&dr]),(w&dr).sum(),np.median(c[w&kn&~dr]),(w&kn&~dr).sum()))
print('known pairs G<18 (%d): in the DR4 list %d; jitter over 2.5: %d; the DR4 list has %d with G<18, over 2.5 are %d'%((w&kn).sum(),(w&kn&dr).sum(),(w&kn&(c>2.5)).sum(),(w&dr).sum(),(w&(c>2.5)).sum()))
