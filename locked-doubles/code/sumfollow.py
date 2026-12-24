"""one table of all followed-up hits: fair test on ZTF + TESS"""
import pickle,re,glob,json
R={}
for f in glob.glob('F:/Lopside/ztf/farm*.pkl'):
    try: R.update({k:v for k,v in pickle.load(open(f,'rb')).items() if isinstance(v,dict)})
    except Exception as e: pass
jo=set(int(x) for x in re.findall(r'\((\d+)\)',open('F:/Moons/lit/jo.html',encoding='utf8',errors='replace').read())); dr=open('F:/Moons/lit/dr4det.csv').read()
D=pickle.load(open('F:/Lopside/ztf/follow_done.pkl','rb')); O=[]
for u,x in D.items():
    if not isinstance(x,tuple): continue
    f,t=x; m=re.search(r'ONE free rounded shape all (\d+) of (\d+) \| (.*?)\s+\d+ s',t)
    if not m: continue
    one,n=int(m[1]),int(m[2]); A=[(int(b),a.strip(),float(k),float(r),float(d)) for a,r,k,d,b in re.findall(r'distance\s+(\S+) = ([\d.]+) R ratio ([\d.]+) long/short [\d.]+ density ([\d.]+) \| all (\d+) of',t)]
    to=[a for a in A if a[1]=='touch']; ap=[a for a in A if a[1]!='touch']
    if not to or not ap: continue
    b=min(ap); v=R.get(u,{}); O.append(dict(u=u,P=v.get('P',0),gain=v.get('gain',0),wrong=v.get('wrong',0),nights=v.get('nights',0),n=n,one=one,touch=to[0][0],apart=b[0],r=b[3],k=b[2],dens=b[4],tess=len(f),known=u in jo,gaia=f',{u},' in dr,first=m[3][:60]))
json.dump(O,open('F:/Lopside/sumfollow.json','w'))
if __name__=='__main__':
    G=[o for o in O if o['apart']<o['one']-40 and o['apart']<o['touch']-25 and o['apart']<1.8*o['n']]
    print(len(O),'followed;',len(G),'where apart wins clearly')
    for o in sorted(G,key=lambda o:-(min(o['one'],o['touch'])-o['apart'])): print(o['u'],'P %.1f'%o['P'],'one %d touch %d apart %d of %d'%(o['one'],o['touch'],o['apart'],o['n']),'%.1f R k %.2f d %.1f'%(o['r'],o['k'],o['dens']),'nights',o['nights'],'TESS',o['tess'],'KNOWN' if o['known'] else '','GAIA' if o['gaia'] else '')
