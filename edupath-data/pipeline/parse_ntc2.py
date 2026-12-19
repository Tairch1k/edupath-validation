import re,sys,json,collections,csv
src,outdir=sys.argv[1],sys.argv[2]
L=open(src,encoding='utf-8').read().split('\n')
ROW=re.compile(r'^\s*(\d{1,5})\s+(\d{9})\s+(?:.*?\s)?(\d{1,3})\s+(\d{3})\s*$')
ROW2=re.compile(r'^\s*(\d{1,5})\s+(\d{9})\s+(?:.*?\s)?(\d{1,3})\s*$')
GOP=re.compile(r'^\s*(B\d{3})\s*-\s*(.+?)\s*$')
CODE=re.compile(r'^\s*(\d{3})\s*-\s*(\D.+?)\s*$')
lastrow=max(i for i,l in enumerate(L) if re.match(r'^\s*\d+\s+\d{9}',l))
# legend
leg={};cur=None
for l in L[lastrow+1:]:
    m=re.match(r'^\s*(\d{3})\s+(\S.*?)\s{2,}(\S.*)$',l)
    if m: cur=m[1];leg[cur]=[m[2],m[3].strip()]
    elif cur and l.strip() and re.match(r'^\s{4,}\S',l) and not re.match(r'^\s*\d{3,4}\s*$',l):
        s=l.strip()
        # continuation of full name (maybe with short-name tail)
        leg[cur][0]+=' '+re.split(r'\s{3,}',s)[0]
form='full';quota='general';gop=None;funder='mnvo';uni=None;rows=[];secs=collections.defaultdict(list)
for l in L[:lastrow+1]:
    s=l.strip()
    if not s: continue
    m=ROW.match(l); m2=None
    if m: n,score,code=int(m[1]),int(m[3]),m[4]
    else:
        m2=ROW2.match(l)
        if m2: n,score,code=int(m2[1]),int(m2[3]),uni
    if m or m2:
        rows.append((form,funder,gop,quota,score,code,n)); secs[(form,funder,gop,quota,uni if m2 else 'row')].append(n); continue
    if re.search(r'\d{9}',s): continue
    if 'ҚЫСҚАРТЫЛҒАН ОҚУ' in s: form='short'
    elif 'ТОЛЫҚ ОҚУ' in s: form='full'
    mg=GOP.match(s)
    if mg:
        if mg[1]!=gop: uni=None
        gop=mg[1];continue
    mc=CODE.match(s)
    if mc and not s.startswith('№') and mc[1] in leg: uni=mc[1];continue
    if s=='ЖАЛПЫ КОНКУРС': quota='general';continue
    if s=='АУЫЛ КВОТАСЫ': quota='rural';continue
    low=s.lower()
    if 'квота' in low or 'конкурстан тыс' in low: quota='other'
prev=0;anom=0;ex=[]
for f,fu,g,q,sc,code,n in rows:
    if n==prev+1 or n==1: pass
    else: anom+=1; ex.append((g,q,prev,n))
    prev=n
print('continuity anomalies',anom,ex[:8])
print('rows',len(rows),'legend',len(leg),'no-code rows',sum(1 for r in rows if r[5] is None))
bad=sum(1 for v in secs.values() if len(v)!=max(v));print('sections',len(secs),'count!=max n:',bad)
agg=collections.defaultdict(lambda:[999,0,0])
for f,fu,g,q,sc,code,n in rows:
    a=agg[(f,fu,g,q,code)];a[0]=min(a[0],sc);a[1]+=1;a[2]=max(a[2],sc)
with open(outdir+'/ntc2026_agg.csv','w',newline='',encoding='utf-8') as fh:
    w=csv.writer(fh);w.writerow(['form','funder','gop','quota','uni_code','passing_min','grants','max_score'])
    for k,v in sorted(agg.items(),key=lambda kv:str(kv[0])): w.writerow([*k,v[0],v[1],v[2]])
json.dump(leg,open(outdir+'/legend.json','w'),ensure_ascii=False,indent=0)
c=collections.Counter();[c.update({(r[0],r[3]):1}) for r in rows];print(c)
print('general full rows',sum(1 for r in rows if r[0]=='full' and r[3]=='general'),'distinct gop',len({r[2] for r in rows}),'distinct uni',len({r[5] for r in rows}))
