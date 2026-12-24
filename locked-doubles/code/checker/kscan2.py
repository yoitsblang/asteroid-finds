"""which side is the small body on, and which Gaia offset does each size ratio foretell (light curves only; positions not used)"""
import sys,time; from pairfit import *
def gaia_offset(n,m,p):
    txt,h,src=models(n)[m]; F=Fit(n,txt,h); r=F.r; ph=F.sp.phase(r[:,1],r[:,24]); D=[dict(S=r[:,18:21]@F.sp.M,O=r[:,21:24]@F.sp.M,ph=ph)]; k,g,e1,f1,e2,f2,sh,t1,t2=p; Ce,A,B,C=pair(k,1.,e1,e2,f1,f2); a=g*(A[0]+A[1]); m1=1/(1+k**3); Ce=np.array([-a*(1-m1),a*m1]); c,s=np.cos(sh),np.sin(sh); T=np.array([[c,s,0],[-s,c,0],[0,0,1.]]); O=rot(D[0]['O'],ph)@T.T; S=rot(D[0]['S'],ph)@T.T; L,X,Y,Z=lcv(O,S,Ce,A,B,C,40,.1); al=rot(r[:,15:18]@F.sp.M,ph)@T.T; y=(X*al[:,0]+Y*al[:,1]+Z*al[:,2])*F.k*F.w; y=y-F.Q@(F.Q.T@y); q=scan(F.B[:,0],F.B[:,1],F.w,F.Q,y,F.tt,np.zeros(1))[0]; o=F.at()[0]
    # with scale 1 and no freedom: how much chi2 does the foretold wobble itself take away
    gain=(F.e**2).sum()-((F.e-y)**2).sum(); return 100*np.array(q[1:]),100*np.array(o[1:]),gain,o[0]
if __name__=='__main__':
    n,m=int(sys.argv[1]),int(sys.argv[2]); _,edge,obl=CASES[n]; sp,h,D=sets(n,m,edge,obl); b0=pickle.load(open(f'pf_{n}_{m}_b.pkl','rb'))[0][1]
    for turn in (0,) if n==16941 else (np.pi,):
        for k in ((.55,.65,.72,.8,.88) if n==16941 else (.35,.65,.75,.85)):
            x0=np.array(b0); x0[6]+=turn; 
            if turn: x0[[2,3,4,5]]=x0[[4,5,2,3]]
            x0[0]=k; f=lambda z:chi(np.r_[k,z],D,16); 
            for it in range(2): r=minimize(f,x0[1:],method='Nelder-Mead',options=dict(maxfev=330,initial_simplex=np.r_[[x0[1:]],[x0[1:]+np.eye(8)[j]*z for j,z in enumerate((.2,-.07,-.07,-.07,-.07,.05,2.,2.))]])); x0=np.r_[k,r.x]
            ch,_=chi(x0,D,30,None,True); q,o,gain,free=gaia_offset(n,m,x0); a=light(x0,D,6)[1][0]; print('%d small body at %4.0f deg k %.2f chi2 %.0f (%s) a %.2f R density %.2f | foretold offset (%.0f,%.0f)%% measured (%.0f,%.0f)%% | position chi2 taken away by the forecast %.1f (free fit %.1f)'%(n,np.degrees(x0[6])%360,k,sum(ch),' '.join('%.0f'%c for c in ch),a,3*np.pi*a**3/(6.674e-11*(sp.P*3600)**2)/1000,*q,*o,gain,free),flush=True)
