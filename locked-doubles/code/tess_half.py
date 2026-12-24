import sys; f=sys.argv[1]; sys.argv=['x','none']; src=open('F:/Lopside/tess/two.py',encoding='utf8').read().split("if __name__")[0].replace("f0=sys.argv[1];",""); exec(src); d=fold(f); t,q,z,W=d['raw']; Z=pickle.load(open(f'F:/Lopside/tess/two_{f}.pkl','rb')); p=Z['best'][0][1:]; c1=(p[3]/2/np.pi)%1; cs=[c1,(c1+.5)%1]; tm=np.median(t); n=np.floor((t-t[0])/(d['P']/24)); P=d['P']/24
for nm,k in (('first half',t<tm),('second half',t>=tm),('even turns',n%2==0),('odd turns',n%2==1)):
    o=[]
    for c in cs: a=abs((q-c+.5)%1-.5); i=k&(a<.02)&(W>.05); u=k&(a>.07)&(a<.1); o.append('%.2f +- %.2f against %.2f beside it'%(np.median(z[i]),1.25*1.4826*np.median(abs(z[i]-np.median(z[i])))/np.sqrt(max(1,i.sum())),np.median(z[u])))
    print(f,nm,'| light in the dips:',' ; '.join(o))
L=[]
for j in range(int(n.max())+1):
    for c in cs:
        a=(q-c+.5)%1-.5; i=(n==j)&(abs(a)<.02); u=(n==j)&(abs(a)>.07)&(abs(a)<.11)
        if i.sum()>=1 and u.sum()>=1: L.append(np.median(z[i])/np.median(z[u]))
L=np.array(L); print(f,'single dips seen: %d, deeper than 15%%: %d, median depth %.0f %%, shallowest %.0f %%'%(len(L),(L<.85).sum(),100*(1-np.median(L)),100*(1-L.max())))
# search the period in TESS alone
Pg=1/np.linspace(1/3.2,1/.45,2600); 
def pdm(Pd): b=((t/Pd)%1*50).astype(int); nn=np.bincount(b,minlength=50); s=np.bincount(b,z,minlength=50); s2=np.bincount(b,z*z,minlength=50); return (s2-s*s/np.maximum(nn,1)).sum()/((z-z.mean())**2).sum()
v=np.array([pdm(x) for x in Pg]); i=v.argmin(); print(f,'period from TESS alone (0.45 to 3.2 d): %.3f h, scatter left %.3f; shape model %.3f h'%(24*Pg[i],v[i],d['P']))
