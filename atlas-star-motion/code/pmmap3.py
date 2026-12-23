import sys; sys.path.insert(0,'F:/GaiaDR4/tools'); from getsso import job,wait,get; import concurrent.futures as cf
def one(a):
    nm,lo,hi,c,ri=a; Q=f"select floor(source_id/2251799813685248) as hp, avg(pmra) as a, avg(pmdec) as d, count(*) as n from gaiadr3.gaia_source where random_index between 1000000 and {ri} and phot_g_mean_mag between {lo} and {hi} and pmra between -{c} and {c} and pmdec between -{c} and {c} group by hp"
    u=job(Q); p=wait(u); x=get(u+('/results/result' if p=='COMPLETED' else '/error')).read()
    if p=='COMPLETED': open(f'F:/Masses/pmbig_{nm}.csv','wb').write(x)
    print(a,p,x.count(b'\n'),x[-120:],flush=True)
with cf.ThreadPoolExecutor(2) as e: list(e.map(one,(('14_18',14,18,60,61000000),('12_15',12,15,60,181000000),('14_18half',14,18,60,31000000),('15_17',15,17,100,91000000))))
