import json,random,collections
SEED=20261224
C=json.load(open('F:/Lopside/cat.json')); C=C if isinstance(C,list) else list(C.values()) if isinstance(C,dict) and not 'rows' in C else C
print('entries',len(C),'classes',collections.Counter(str(c.get('cls')) for c in C),'fields',list(C[0].keys()))
ban={1365,1722,9670,6674,49938,9557,66770,16941}
nt=lambda v:len(v) if isinstance(v,(list,tuple,dict)) else (v or 0)
pool=sorted(c['u'] for c in C if c.get('cls')=='probable' and nt(c.get('tess'))>=1 and not c.get('known') and c['u'] not in ban)
s=sorted(random.Random(SEED).sample(pool,6)); open('sample.txt','w').write(f'seed {SEED} python random.Random(seed).sample(sorted pool,6); pool size {len(pool)}\nsample {s}\npool {pool}\n'); print('pool size',len(pool)); print('SEED',SEED,'SAMPLE',s)
