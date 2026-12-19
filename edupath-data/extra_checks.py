import csv,json,collections,math,numpy as np
from scipy.stats import norm,t as tdist
B='./'
R=collections.defaultdict(dict)
for r in csv.DictReader(open(B+'data/transitions_2025_2026.csv',encoding='utf-8')):
    R[(r['gop'],r['univ'],r['quota'])][int(r['year'])]=(float(r['passing']),max(float(r['grants']),1))
mp=json.load(open(B+'data/map_accepted.json'));M=json.load(open(B+'data/min_scores_2026_by_gop_uid.json'))
rows=[]
for (g,u,q),y in R.items():
    mn=M.get(g,{}).get(str(mp[u]['uid']))
    rows.append((g,y[2025][0],y[2026][0],y[2025][1],mn,q))
G=np.array([r[0] for r in rows]);P1=np.array([r[1] for r in rows]);P2=np.array([r[2] for r in rows]);GR=np.array([r[3] for r in rows])
MN=np.array([np.nan if r[4] is None else r[4] for r in rows])
print('rows',len(rows),'with 2026 min',np.sum(~np.isnan(MN)))
d=P2-P1;print('mean',d.mean(),'sd',d.std(ddof=1),'rms',math.sqrt((d**2).mean()))
ks=np.arange(-20,21,2)
def p_v1(base,s,g): return np.clip(norm.cdf((s-base)/(3+10/np.sqrt(g))),0,.97)
def p_v2(base,s,g=None): return np.clip(tdist.cdf((s-base)/8.4,4),0,.97)
def p_norm12(base,s,g=None): return np.clip(norm.cdf((s-base)/12.0),0,.97)
def grid(f,base=None,mask=None,kset=ks):
    base=P1 if base is None else base
    pr=[];ob=[];ri=[]
    idx=np.arange(len(P1)) if mask is None else np.where(mask)[0]
    for k in kset:
        s=P1[idx]+k
        pr.append(f(base[idx],s,GR[idx]));ob.append((s>=P2[idx]).astype(float));ri.append(idx)
    return np.concatenate(pr),np.concatenate(ob),np.concatenate(ri)
def brier(pr,ob): return float(np.mean((pr-ob)**2))
def ece(pr,ob,bins=10):
    e=np.linspace(0,1,bins+1);t=0
    for i in range(bins):
        m=(pr>=e[i])&((pr<e[i+1])|(i==bins-1))
        if m.sum(): t+=m.sum()*abs(pr[m].mean()-ob[m].mean())
    return t/len(pr)
out={}
for name,f in (('v1',p_v1),('v2',p_v2),('norm12',p_norm12)):
    pr,ob,_=grid(f);out[name]=(brier(pr,ob),ece(pr,ob));print(name,'all',out[name])
hard=lambda base,s,g:(s>=base).astype(float)
pr,ob,_=grid(hard);print('hard all',brier(pr,ob),ece(pr,ob))
# |k|<=10
k10=np.arange(-10,11,2)
for name,f in (('hard',hard),('v1',p_v1),('v2',p_v2)):
    pr,ob,_=grid(f,kset=k10);print(name,'|k|<=10',round(brier(pr,ob),4),round(ece(pr,ob),4))
# paired bootstrap by GOP: Brier v1 - v2 (all k and |k|<=10)
rng=np.random.default_rng(1)
gops=np.unique(G);per={}
for tag,kset in (('all',ks),('k10',k10)):
    sq1=np.zeros(len(P1));sq2=np.zeros(len(P1));n=0
    for k in kset:
        s=P1+k;o=(s>=P2).astype(float)
        sq1+=(p_v1(P1,s,GR)-o)**2;sq2+=(p_v2(P1,s)-o)**2;n+=1
    sq1/=n;sq2/=n
    diff=[]
    ix={g:np.where(G==g)[0] for g in gops}
    for b in range(5000):
        samp=rng.choice(gops,len(gops));idx=np.concatenate([ix[g] for g in samp])
        diff.append(sq1[idx].mean()-sq2[idx].mean())
    print(tag,'Brier v1-v2 =',round(sq1.mean()-sq2.mean(),4),'95%CI',np.percentile(diff,[2.5,97.5]).round(4),'share>0',np.mean(np.array(diff)>0))
# max(pi_t, m_{t+1}) rule
ok=~np.isnan(MN);base=np.where(ok,np.maximum(P1,MN),P1)
d2=P2-base
print('forecast pi_t: mean err %.2f sd %.2f rms %.2f'%(d[ok].mean(),d[ok].std(ddof=1),math.sqrt((d[ok]**2).mean())))
print('forecast max(pi,m): mean err %.2f sd %.2f rms %.2f'%(d2[ok].mean(),d2[ok].std(ddof=1),math.sqrt((d2[ok]**2).mean())),'share min binding',np.mean(MN[ok]>P1[ok]))
mask=ok
pr,ob,_=grid(p_v2,mask=mask);print('v2 on rows with min, base pi_t',round(brier(pr,ob),4),round(ece(pr,ob),4))
pr,ob,_=grid(p_v2,base=base,mask=mask);print('v2 base max(pi,m)',round(brier(pr,ob),4),round(ece(pr,ob),4))
# refit scale for new base? ML scale of t4 for d2
from scipy.optimize import minimize_scalar
for nm,dd in (('pi_t',d[ok]),('max',d2[ok])):
    r=minimize_scalar(lambda ls:-(tdist.logpdf(dd/math.exp(ls),4)-ls).sum(),bounds=(0,4),method='bounded');print(nm,'t4 ML scale',math.exp(r.x))
# bucket table v2 (and v1)
for name,f in (('v2',p_v2),('v1',p_v1)):
    pr,ob,_=grid(f);pc=np.round(pr*100)
    print(name,'buckets')
    for lab,lo,hi in (('safe',80,100),('medium',50,79.5),('reach',1,49.5),('zero',0,0.5)):
        m=(pc>=lo)&(pc<=hi) if lab!='zero' else (pc<1)
        print(' ',lab,m.sum(),round(pr[m].mean()*100,1) if m.sum() else None,round(ob[m].mean()*100,1) if m.sum() else None)
# Delta bucket at margin 0 (k=0) only: share with 2026 cutoff <= 2025
print('k=0 share reached',np.mean(P1>=P2),'k=+8',np.mean(P1+8>=P2),'k=+10',np.mean(P1+10>=P2))
