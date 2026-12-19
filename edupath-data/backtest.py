#!/usr/bin/env python3
"""EduPath retrospective backtest of the grant-chance model.

Input CSV columns: gop,univ,quota,year,passing,grants   (one row per gop x univ x quota x year,
passing score and number of grants from OFFICIAL NCT/MNVO publications).
Usage: python3 backtest.py data.csv [--train-last 2024] [--out results.json] [--fig reliability.pdf]

Model under test:  P(s >= pi_next) = Phi((s - pi_prev - mu) / sigma_g),  sigma_g = a + b/sqrt(g)
Steps: (1) standardised errors z=(pi_{t+1}-pi_t)/sigma_g; (2) fit (a,b[,mu]) by maximum likelihood on
transitions up to --train-last (normal and Student-t); (3) Brier score + reliability on later transitions for
heuristic (a=3,b=10), fitted, and the hard-threshold baseline (p=1 if s>=pi_t else 0).
"""
import csv,sys,json,math,argparse,collections
import numpy as np
from scipy.optimize import minimize
from scipy.stats import norm,t as tdist

GOPS=[]
def load(path):
    R=collections.defaultdict(dict)
    for r in csv.DictReader(open(path,encoding='utf-8')):
        R[(r['gop'],r['univ'],r['quota'])][int(r['year'])]=(float(r['passing']),max(float(r['grants']),1))
    pairs=[]
    for k,y in R.items():
        for yr in y:
            if yr+1 in y: pairs.append((yr,y[yr][0],y[yr+1][0],y[yr][1])); GOPS.append(k[0])   # year_t, pi_t, pi_t+1, grants_t
    return np.array(pairs)

def sig(a,b,g): return a+b/np.sqrt(g)

def fit(P,family='normal',trend=True,nu=4.0):
    d=P[:,2]-P[:,1]; g=P[:,3]
    def nll(th):
        a,b=math.exp(th[0]),math.exp(th[1]); mu=th[2] if trend else 0.0
        s=sig(a,b,g)
        if family=='normal': return -norm.logpdf(d,mu,s).sum()
        return -tdist.logpdf((d-mu)/s,nu).sum()+np.log(s).sum()
    best=None
    for a0 in (1,3,8):
        r=minimize(nll,[math.log(a0),math.log(5),0.0],method='Nelder-Mead',options=dict(maxiter=4000,xatol=1e-4,fatol=1e-6))
        if best is None or r.fun<best.fun: best=r
    return dict(a=math.exp(best.x[0]),b=math.exp(best.x[1]),mu=best.x[2] if trend else 0.0,nll=best.fun,n=len(d))

def prob(P,s_off,model):
    pi,g=P[:,1],P[:,3]; s=pi+s_off
    if model=='baseline': return (s>=pi).astype(float)
    sg=sig(model['a'],model['b'],g)
    if model.get('family')=='t': return tdist.cdf((s-pi-model['mu'])/sg,4.0)
    return norm.cdf((s-pi-model['mu'])/sg)

def predictions(P,model,grid=range(-20,21,2)):
    pr=[];ob=[]
    for off in grid:
        pr.append(np.clip(prob(P,off,model),0,0.97 if model!='baseline' else 1)); ob.append((P[:,1]+off>=P[:,2]).astype(float))
    return np.concatenate(pr),np.concatenate(ob)

def metrics(pr,ob,bins=10):
    brier=float(np.mean((pr-ob)**2));edges=np.linspace(0,1,bins+1);rel=[]
    for i in range(bins):
        m=(pr>=edges[i])&((pr<edges[i+1])|(i==bins-1))
        if m.sum(): rel.append((float(pr[m].mean()),float(ob[m].mean()),int(m.sum())))
    ece=sum(n*abs(p-o) for p,o,n in rel)/len(pr)
    return dict(brier=brier,ece=float(ece),reliability=rel)

def evaluate(P,model,grid=range(-20,21,2),bins=10):
    pr=[];ob=[]
    for off in grid:
        pr.append(np.clip(prob(P,off,model),0,0.97 if model!='baseline' else 1)); ob.append((P[:,1]+off>=P[:,2]).astype(float))
    pr=np.concatenate(pr);ob=np.concatenate(ob)
    brier=float(np.mean((pr-ob)**2))
    edges=np.linspace(0,1,bins+1);rel=[]
    for i in range(bins):
        m=(pr>=edges[i])&((pr<edges[i+1])|(i==bins-1))
        if m.sum(): rel.append((float(pr[m].mean()),float(ob[m].mean()),int(m.sum())))
    ece=sum(n*abs(p-o) for p,o,n in rel)/len(pr)
    return dict(brier=brier,ece=float(ece),reliability=rel)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('csv');ap.add_argument('--train-last',type=int,default=2024)
    ap.add_argument('--cv-by-gop',type=int,default=0,help='k-fold cross-validation by GOP (use when only one year transition is available)')
    ap.add_argument('--out',default='results.json');ap.add_argument('--fig',default='reliability.pdf');A=ap.parse_args()
    P=load(A.csv)
    if A.cv_by_gop: return cv(P,A)
    tr=P[P[:,0]+1<=A.train_last];te=P[P[:,0]+1>A.train_last]
    print('transitions: train',len(tr),'test',len(te))
    heur=dict(a=3.0,b=10.0,mu=0.0,family='normal')
    z=(tr[:,2]-tr[:,1])/sig(3,10,tr[:,3]);print('standardised errors under heuristic: mean %.2f sd %.2f (want 0 / 1)'%(z.mean(),z.std()))
    fn=fit(tr,'normal');fn['family']='normal';ft=fit(tr,'t');ft['family']='t'
    res=dict(n_train=len(tr),n_test=len(te),z_mean=float(z.mean()),z_sd=float(z.std()),fit_normal=fn,fit_t=ft,
             test={'baseline':evaluate(te,'baseline'),'heuristic':evaluate(te,heur),'fitted_normal':evaluate(te,fn),'fitted_t4':evaluate(te,ft)})
    for k,v in res['test'].items(): print('%-14s Brier %.4f  ECE %.4f'%(k,v['brier'],v['ece']))
    json.dump(res,open(A.out,'w'),indent=1)
    try:
        import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
        fig,ax=plt.subplots(figsize=(3.4,3));ax.plot([0,1],[0,1],'k:',lw=.6)
        for k,m in (('baseline','x'),('heuristic','s'),('fitted_normal','o'),('fitted_t4','^')):
            r=res['test'][k]['reliability'];ax.plot([a for a,_,_ in r],[b for _,b,_ in r],marker=m,ms=3,lw=.8,label=k)
        ax.set_xlabel('Predicted chance');ax.set_ylabel('Observed frequency');ax.legend(fontsize=6,frameon=False);fig.tight_layout();fig.savefig(A.fig)
    except Exception as e: print('figure skipped',e)
def cv(P,A):
    gops=np.array(GOPS);ug=sorted(set(gops));rng=np.random.default_rng(2026);rng.shuffle(ug);fold={g:i%A.cv_by_gop for i,g in enumerate(ug)}
    f=np.array([fold[g] for g in gops]);heur=dict(a=3.0,b=10.0,mu=0.0,family='normal')
    z=(P[:,2]-P[:,1])/sig(3,10,P[:,3]);print('rows',len(P),'groups',len(ug))
    print('standardised errors under heuristic: mean %.2f sd %.2f rms %.2f (want 0 / 1 / 1)'%(z.mean(),z.std(),np.sqrt((z**2).mean())))
    store={k:([],[]) for k in ('baseline','heuristic','fitted_normal','fitted_t4')};fits=[]
    for k in range(A.cv_by_gop):
        tr=P[f!=k];te=P[f==k];fn=fit(tr,'normal');fn['family']='normal';ft=fit(tr,'t');ft['family']='t';fits.append((fn,ft))
        for name,mod in (('baseline','baseline'),('heuristic',heur),('fitted_normal',fn),('fitted_t4',ft)):
            pr,ob=predictions(te,mod);store[name][0].append(pr);store[name][1].append(ob)
    res=dict(n=len(P),groups=len(ug),z_mean=float(z.mean()),z_sd=float(z.std()),z_rms=float(np.sqrt((z**2).mean())),
             fits=[dict(normal=a,t4=b) for a,b in fits],cv={})
    for name,(a,b) in store.items():
        res['cv'][name]=metrics(np.concatenate(a),np.concatenate(b));print('%-14s Brier %.4f  ECE %.4f'%(name,res['cv'][name]['brier'],res['cv'][name]['ece']))
    full_n=fit(P,'normal');full_t=fit(P,'t');res['full_fit_normal']=full_n;res['full_fit_t4']=full_t
    print('full-sample fit normal a=%.2f b=%.2f drift=%.2f ; t4 a=%.2f b=%.2f drift=%.2f'%(full_n['a'],full_n['b'],full_n['mu'],full_t['a'],full_t['b'],full_t['mu']))
    json.dump(res,open(A.out,'w'),indent=1)
    try:
        import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
        fig,ax=plt.subplots(figsize=(3.2,2.8));ax.plot([0,1],[0,1],'k:',lw=.6)
        for k,m in (('baseline','x'),('heuristic','s'),('fitted_normal','o'),('fitted_t4','^')):
            r=res['cv'][k]['reliability'];ax.plot([a for a,_,_ in r],[b for _,b,_ in r],marker=m,ms=3,lw=.8,label=k)
        ax.set_xlabel('Predicted chance');ax.set_ylabel('Observed frequency');ax.legend(fontsize=6,frameon=False);fig.tight_layout();fig.savefig(A.fig)
    except Exception as e: print('figure skipped',e)

if __name__=='__main__': main()
