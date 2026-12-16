"""Download public vocabularies only. No sequence, user ID, gene list or query sent."""
import hashlib,json,datetime,time,re,urllib.request,sys,argparse
from pathlib import Path
base=Path(__file__).resolve().parents[1]/'assets'
urls={'go':'https://current.geneontology.org/ontology/go-basic.obo','k':'https://rest.kegg.jp/list/pathway/hsa','info':'https://rest.kegg.jp/info/pathway'}
sha=lambda b:hashlib.sha256(b).hexdigest()
def parse(raw):
 go,k,info=(raw[i].decode() for i in ('go','k','info'))
 version=re.search(r'data-version: (releases/\d+-\d+-\d+)',go).group(1)
 stamp=re.search(r'Last update (\d+/\d+/\d+)',info).group(1)
 rows=[];seen=set();old=0
 def add(db,key,name):
  if not name or key in seen:raise ValueError('invalid term '+key)
  seen.add(key);rows.append([db,key,name])
 for line in k.splitlines():
  key,name=line.split('\t')
  if not re.fullmatch('hsa[0-9]{5}',key):raise ValueError(key)
  add('KEGG',key,name.removesuffix(' - Homo sapiens (human)'))
 ns={'biological_process':'BP','molecular_function':'MF','cellular_component':'CC'}
 for chunk in go.split('[Term]\n')[1:]:
  t=dict(line.split(': ',1) for line in chunk.split('\n\n',1)[0].splitlines() if ': ' in line)
  if t.get('is_obsolete')=='true':old+=1;continue
  if not re.fullmatch('GO:[0-9]{7}',t['id']):raise ValueError(t['id'])
  add(ns[t['namespace']],t['id'],t['name'])
 if len(rows)<30000 or sum(x[0]=='KEGG' for x in rows)<300 or '[Typedef]' not in go:raise ValueError('Incomplete source')
 return dict(go=version,k=stamp,obsolete=old,urls=urls,hashes={i:sha(b) for i,b in raw.items()},rows=rows)
def download():
 raw={}
 for i,url in urls.items():
  if i=='info':time.sleep(.55)
  print(i,flush=True)
  with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Mozilla/5.0 miRNA-Pathways/1.1 (academic ontology client)'}),timeout=100) as resp:raw[i]=resp.read()
 c=parse(raw);c['retrieved']=datetime.datetime.now(datetime.timezone.utc).isoformat()
 return c
def render(page,c):
 if not re.fullmatch(r'releases/\d{4}-\d{2}-\d{2}',c['go']) or not re.fullmatch(r'\d{4}/\d{2}/\d{2}',c['k']) or type(c['obsolete'])!=int:raise ValueError('Invalid metadata')
 db={i:d for d,i,_ in c['rows']}
 if len(db)!=len(c['rows']) or any(not re.fullmatch('hsa[0-9]{5}' if d=='KEGG' else 'GO:[0-9]{7}',i) or d not in ('BP','MF','CC','KEGG') for i,d in db.items()):raise ValueError('Invalid catalogue')
 terms=json.loads(page.split('const D=',1)[1].split(', $=s=>',1)[0])['terms']
 if any(db.get(t['id'])!=t['db'] for t in terms):raise ValueError('Review missing, obsolete or reclassified term')
 block=(base/'catalog.html').read_text(encoding='utf8')
 markup,script=block.split('<!--SCRIPT-->')
 data=json.dumps(c,ensure_ascii=False,separators=(',',':')).replace('<',r'\u003c')
 return page.replace("$('tbody')","$('main + section tbody')").replace('<aside>' ,markup+'<aside>',1).replace('</body>','').replace('</html>',script.replace('__CAT__',data)+'</html>').replace('04 · miRNA 功能图谱 | 模拟演示','KEGG 与 GO 词条库 · miRNA 功能图谱')
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);a=p.parse_args()
 if a.out.exists():sys.exit('Use a fresh path')
 c=download()
 with a.out.open('x',encoding='utf8') as f:json.dump(c,f,ensure_ascii=False)
 print(c['go'],c['k'],len(c['rows']))
