import re,json,numpy as np
L=open('F:/Moons/lit/lcdb/lc_summary_pub.txt',encoding='latin-1').read().splitlines(); h=[l for l in L if l.startswith('NUMBER')][0]; p=lambda k:h.index(k); LC={}
for l in L[5:]:
    s=l[:7].strip()
    if not s.isdigit(): continue
    u=l[p(' U ')+1-1:p('NOTES')-1].strip(); u=re.sub('[^0-9+-]','',l[p('AMAX')+5:p('NOTES')]); LC[int(s)]=dict(P=l[p('PERIOD'):p('P DESC')].strip(),U=u,amp=l[p('AMAX')-1:p('AMAX')+4].strip(),bin=l[p('BIN'):p('BIN')+3].strip(),notes=l[p('NOTES'):p('BIN')].strip())
if __name__=='__main__':
    import collections; print(len(LC),collections.Counter(v['bin'] for v in LC.values()),collections.Counter(v['U'] for v in LC.values()).most_common(12)); print(LC[1830],LC[1770],LC[1509])
    o=np.load('jit.npy'); J={int(k):v for k,v in json.load(open('johnston.json')).items()}; n=o[:,0].astype(int); N,D,G,a=o[:,1],o[:,3],o[:,4],o[:,5]; c=o[:,2]/(N-7); belt=(a>1.7)&(a<4.2)&(D<40)&(D>2)
    g=np.array([k in LC and LC[k]['U'][:1] in('2','3') for k in n]); g3=np.array([k in LC and LC[k]['U'][:1]=='3' for k in n]); fl=np.array([LC[k]['bin'] if k in LC else '' for k in n]); kn=np.isin(n,list(J)); B=kn|(fl=='B')|(fl=='M')
    for nm,s in (('period known well (U=3)',g3),('period known (U>=2)',g),('no good light curve',~g)):
        for lo,hi in ((14,17),(17,18),(18,19)):
            w=belt&s&(G>=lo)&(G<hi); print(nm,'G %d-%d'%(lo,hi),' | '.join('%.1f-%.1f: %d of %d known or flagged double (%.0f%%), %d with a question mark'%(x,y,(w&B&(c>=x)&(c<y)).sum(),(w&(c>=x)&(c<y)).sum(),100*(w&B&(c>=x)&(c<y)).sum()/max(1,(w&(c>=x)&(c<y)).sum()),(w&~B&(fl=='?')&(c>=x)&(c<y)).sum()) for x,y in ((0,1.3),(1.3,1.8),(1.8,2.5),(2.5,4),(4,99))))
