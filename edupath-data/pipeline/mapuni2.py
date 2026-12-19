import json,csv,collections,statistics as st
d=json.load(open('ieee/db.json'));leg=json.load(open('ntc/legend.json'))
U={u[0]:u for u in d['U']}
g25=collections.defaultdict(dict)  # uni -> gop -> (pass,grants) general
for k,l in d['C'].items():
    for uid,q,p,g in l:
        if q==1 and p is not None: g25[uid][k]=(p,g)
g26=collections.defaultdict(dict)
for r in csv.DictReader(open('ntc/ntc2026_agg.csv')):
    if r['form']=='full' and r['quota']=='general' and r['uni_code']:
        g26[r['uni_code']][r['gop']]=(int(r['passing_min']),int(r['grants']))
out={}
for code,gs in g26.items():
    cands=[]
    for uid,hs in g25.items():
        com=set(gs)&set(hs)
        if not com: continue
        jac=len(com)/len(set(gs)|set(hs))
        mad=st.mean(abs(gs[k][0]-hs[k][0]) for k in com)
        cands.append((jac,jac,mad,len(com),uid))
    cands.sort(reverse=True)
    out[code]=cands[:3]
res={}
for code in sorted(out):
    c=out[code]
    if not c: print(code,'no cands',len(g26[code]));continue
    a=c[0];b=c[1] if len(c)>1 else None
    nm=(U[a[4]][2] or U[a[4]][1])[:30]
    print(code,leg.get(code,['?','?'])[1][:12].ljust(12),'->',a[4],nm.ljust(30),'jac %.2f mad %.1f n=%d'%(a[1],a[2],a[3]),'| 2nd',(round(b[0],2) if b else None),'| top margin %.2f'%(a[0]-(b[0] if b else 0)))
    res[code]=dict(uid=a[4],jac=a[1],mad=a[2],n=a[3],margin=a[0]-(b[0] if b else 0))
json.dump(res,open('ntc/map_data.json','w'))
