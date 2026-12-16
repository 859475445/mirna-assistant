"""Read only the frozen, synthetic stage-04 snapshot. Never execute source HTML."""
import json,hashlib,sys,re,csv,argparse
from pathlib import Path
A=Path(__file__).resolve().parents[1]/'assets'
def encode(x):return json.dumps(x,ensure_ascii=False,sort_keys=True,separators=(',',':'))
def hashof(x):return hashlib.sha256(encode(x).encode()).hexdigest()
def load(f):return Path(f).read_text(encoding='utf8')
def read():
 z=json.loads(load(A/'snapshot.json'));return z['data'],z['catalog']
def book():return json.loads(load(A/'nafld.json'))
def profile(topic,focus):
 if not isinstance(topic,str) or not isinstance(focus,list) or any(not isinstance(x,str) or not x.strip() for x in focus):raise ValueError('invalid preferences')
 return dict(topic=topic.strip(),focus=focus,stage='after_GO_KEGG',upstream='unchanged')
def match(d,c,p,b):
 clean,base=read()
 if d!=clean or c!=base:raise ValueError('必须使用完整且未改动的演示快照')
 if p!=profile(p['topic'],p['focus']):raise ValueError('偏好不得设置分析参数')
 terms=d['terms'];catalog={x[1]:x for x in c['rows']};hits={t['id']:t for t in terms}
 groups=[];links=[];refs=b['references'];f={i.casefold() for i in p['focus']}
 known=bool(p['topic']) and p['topic'].casefold() in [x.casefold() for x in b['topics']]
 for k,v in refs.items():
  if not re.fullmatch('[A-Z0-9]+',k) or len(v)!=3 or not re.fullmatch(r'(PMC)?[0-9]+',v[2]):raise ValueError('文献编号无效')
 if known:
  accepted=set()
  for g in b['groups']:
   words={v.casefold() for v in [g['name'],*g['aliases']]};accepted.update(words)
   if f and not f&words:continue
   if not g['refs'] or not set(g['refs'])<=refs.keys() or not g['why'] or not g['query'] or not g['ids']:raise ValueError('缺少文献或解释')
   groups.append(g)
   for i,note in g['ids'].items():
    if i not in catalog:raise ValueError('无有效官方主编号 '+i)
    t=hits.get(i)
    links.append(dict(theme=g['name'],id=i,label=catalog[i][2],reason=note,hit=bool(t and t['k']),status='未纳入检验' if not t else ('有映射' if t['k'] else '已检验零命中'),refs=g['refs']))
  if f-accepted:raise ValueError('未核实方向 '+str(f-accepted))
 r=dict(profile=p,pairs=d["pairs"],search=b["search"] if known else "",terms=terms,groups=groups,links=links,references=refs if known else {},searched=b['searched'] if known else '',source=c['source'],go=c['go'],k=c['k'],baseline=hashof(d),known=known,review=hashof(b))
 r['digest']=hashof([r,load(__file__),load(A/'report.html')])
 return r
def render(r):
 return load(A/'report.html').replace('__REPORT__',encode(r).replace('<',r'\u003c'))
def main():
 p=argparse.ArgumentParser();p.add_argument('action',choices=['profile','preview','report']);p.add_argument('--topic',default='');p.add_argument('--focus',nargs='*',default=[]);p.add_argument('--profile',type=Path);p.add_argument('--out',type=Path);p.add_argument('--review',type=Path)
 a=p.parse_args()
 if a.action=='profile':
  with a.out.open('x',encoding='utf8') as f:f.write(encode(profile(a.topic,a.focus)))
  return
 if a.topic or a.focus:p.error('Use a separate profile')
 d,c=read();pref=json.loads(load(a.profile));b=json.loads(load(a.review)) if a.review else book()
 payload=match(d,c,pref,b)
 print(payload['digest'],len(payload['terms']),len(payload['links']),sum(x['hit'] for x in payload['links']))
 if a.action=='preview':return
 a.out.mkdir(parents=True)
 (a.out/'miRNA-Evidence.html').write_text(render(payload),encoding='utf8')
 (a.out/'miRNA-Evidence.json').write_text(encode(payload),encoding='utf8')
 with (a.out/'miRNA-Matches.csv').open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.writer(f);w.writerow(['主题','主编号','标准词条','匹配理由','模拟检验状态','k','n','BH_P','PMID或PMCID','模拟数据'])
  for x in payload['links']:
   t=next((t for t in d['terms'] if t['id']==x['id']),{})
   row=[x['theme'],x['id'],x['label'],x['reason'],x['status'],t.get('k',''),t.get('n',''),t.get('q',''),' | '.join(b['references'][i][2] for i in x['refs']),'是']
   w.writerow([("'"+v if v.lstrip().startswith(('=','+','-','@')) else v) if isinstance(v,str) else v for v in row])
if __name__=='__main__':main()
