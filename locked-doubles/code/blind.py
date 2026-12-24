"""H3: positions only, axis from the shape model, spin rate free from 3 to 400 h. Where does the known spin rank?"""
import sys; sys.argv=[sys.argv[0]]+sys.argv[1:]; exec(open('F:/Lopside/hard.py').read().split("R=np.concatenate")[0]); 
R=np.concatenate([np.load(f) for f in sorted(glob.glob('F:/Lopside/rows/*.npy'))])
for u in sorted(want):
    r=R[R[:,0].astype(int)==u]; _,ix=np.unique(np.round(r[:,1],4),return_index=True); r=r[ix]; D=dia(u); d=dict(r=r,D=D); T=r[:,1].max()-r[:,1].min()
    for mid,(s,h,src) in M[u].items():
        sp=spin(s); Mx=frame(sp['lam'],sp['bet']); a=angle(sp,r[:,1],r[:,24]); m=dict(ell=np.zeros((24,len(r))),B=np.stack([back(Mx,a,np.tile(e,(len(r),1))) for e in np.eye(3)],2))
        v,f_,ax=parts.ell(facets(h)); g2=shape((v,f_)); m['ell']=np.array([np.einsum('ni,ni->n',back(Mx,a+2*np.pi*j/24,light(*g2,turn(Mx,a+2*np.pi*j/24,r[:,18:21]),turn(Mx,a+2*np.pi*j/24,r[:,21:24]),.1)[1]),r[:,15:18]) for j in range(24)])
        q=prep(d,m); f0=24/sp['P']; fr=np.arange(24/400,24/3,.2/T); c=np.concatenate([fit(*q[:5],off=(z-f0)*T)[0] for z in np.array_split(fr,60)]); z=fit(*q[:5],off=np.linspace(-.5,.5,11))[0].max(); o=np.argsort(-c); pk=[]
        for i in o:
            if all(abs(fr[i]-x)>2/T for x,_ in pk): pk.append((fr[i],c[i]))
            if len(pk)==5: break
        print('%6d model %d spin %.4f h chi2 %.1f | rates tried %d, better than the spin: %d separate peaks | best: %s'%(u,mid,sp['P'],z,len(fr)//5,sum(1 for x,y in pk if y>z and abs(x-f0)>1/T),' '.join('%.3fh %.1f'%(24/x,y) for x,y in pk)))
