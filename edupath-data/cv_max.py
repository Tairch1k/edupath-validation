exec(open('extra.py').read().split('# max(pi_t')[0].replace('print(','(lambda *a,**k:None)('))
from scipy.optimize import minimize_scalar
ok=~np.isnan(MN);base_max=np.where(ok,np.maximum(P1,MN),P1)
def fit(dd):
    r=minimize_scalar(lambda ls:-(tdist.logpdf(dd/math.exp(ls),4)-ls).sum(),bounds=(0,4),method='bounded');return math.exp(r.x)
res={}
for seed in range(20):
    rng=np.random.default_rng(seed);ug=np.unique(G);fold=dict(zip(ug,rng.integers(0,5,len(ug))))
    F=np.array([fold[g] for g in G])
    for nm,base in (('pi',P1),('max',base_max)):
        pr=[];ob=[]
        for f in range(5):
            tr=F!=f;te=F==f;sc=fit((P2-base)[tr])
            for k in ks:
                s=P1[te]+k;pr.append(np.clip(tdist.cdf((s-base[te])/sc,4),0,.97));ob.append((s>=P2[te]).astype(float))
        pr=np.concatenate(pr);ob=np.concatenate(ob);res.setdefault(nm,[]).append((brier(pr,ob),ece(pr,ob)))
for nm,v in res.items():
    v=np.array(v);print(nm,'CV Brier %.4f (sd %.4f) ECE %.4f'%(v[:,0].mean(),v[:,0].std(),v[:,1].mean()))
