import numpy as np,json,csv,os
O=np.load('clock/all.npy'); ok=np.load('clock/ok.npy'); N=json.load(open('clock/names.json')); nm=lambda s:chr(int(s)//65536)+chr(int(s)//256%256)+chr(int(s)%256); P='C:/Users/HP-Omen/Documents/Sky Hunt/release/telescope-clocks'; os.makedirs(P+'/code',exist_ok=True)
with open(P+'/clocks_by_year.csv','w',newline='',encoding='utf-8') as f:
    w=csv.writer(f); w.writerow(['station','name','year','nights','clock_s','error_s','from_east_west_s','error','from_north_south_s','error','even_asteroids_s','error','odd_asteroids_s','error','clearly_off'])
    for r,k in sorted(zip(O.tolist(),ok.tolist()),key=lambda x:(nm(x[0][0]),x[0][1])): s=nm(r[0]); w.writerow([s,N[s]['name'].strip(),int(r[1]),int(r[2])]+['%.2f'%x for x in r[3:13]]+['yes' if k else ''])
M=json.load(open('clock/monthly.json'))
with open(P+'/by_month.csv','w',newline='') as f:
    w=csv.writer(f); w.writerow(['station','month','clock_s','error_s','nights'])
    for s in ('I41','P07','327','T05'):
        for t,c,e,n in M[s]: m=int(round((t-1990)*12-.5)); w.writerow([s,'%d-%02d'%(1990+m//12,m%12+1),'%.2f'%c,'%.2f'%e,int(n)])
R=[]
for s in np.unique(O[ok,0]):
    w=ok&(O[:,0]==s); q=O[w]; y=q[:,1].astype(int); a=O[O[:,0]==s]; R.append((q[:,2].sum(),nm(s),N[nm(s)]['name'].strip(),y,q[:,3],int(a[:,1].min()),int(a[:,1].max()),len(a)))
R.sort(key=lambda r:-r[0])
def yrs(y):
    o=[];i=0; y=sorted(y)
    while i<len(y):
        j=i
        while j+1<len(y) and y[j+1]==y[j]+1: j+=1
        o.append(str(y[i]) if i==j else f'{y[i]} to {y[j]}' if j>i+1 else f'{y[i]}, {y[j]}'); i=j+1
    return ', '.join(o)
for n,s,t,y,c,a,b,k in R: print(f"| {s} | {t} | {yrs(y)} | "+(f"{c.min():+.1f} to {c.max():+.1f}" if len(c)>1 else f"{c[0]:+.1f}")+f" | {int(n):,} |")
w=np.array([nm(s) for s in O[:,0]]); 
for s in ('F51','F52','G96','703','T05','T08','M22','W68','R17','X05','691','V00'): q=O[w==s]; print(s,'; '.join('%d %+.2f'%(r[1],r[3]) for r in q[-12:]))
i=[x for x in M['I41']]; b=[x[1] for x in i if x[0]<2020.99]; a=[x[1] for x in i if x[0]>2021]; print('I41 months',len(b),min(b),max(b),len(a),min(a),max(a)); p=[x[1] for x in M['P07']]; print('P07',len(p),sum(x<0 for x in p),min(p),max(p))
