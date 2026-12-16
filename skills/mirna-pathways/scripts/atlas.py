from pathlib import Path
import hashlib,json,csv,argparse,math
root=Path(__file__).resolve().parents[1]
assets=root/'assets'
lock=json.loads((assets/'lock.json').read_text())
def bh(p):
 out=[1.]*len(p); low=1.
 for j,i in reversed(list(enumerate(sorted(range(len(p)),key=p.__getitem__),1))):
  low=min(low,p[i]*len(p)/j);out[i]=low
 return out
def tail(N,K,n,k):
 c=math.comb
 return sum(c(K,i)*c(N-K,n-i) for i in range(k,min(n,K)+1))/c(N,n)
def calc(mode,ids=()):
 if mode not in ('both','union') or set(ids)-{r['miRNA'] for r in lock['mirnas']}:raise ValueError('未知分组或 miRNA')
 pairs=[x for x in lock['pairs'] if (mode=='union' or x['both_gene']=='1') and (not ids or x['miRNA'] in ids)]
 bg=set(lock['background']); genes={x['gene'] for x in pairs}
 if not genes or genes-bg:raise ValueError('无可分析靶基因或超出背景')
 n,N=len(genes),len(bg); rows=[]
 for line in (assets/'demo.tsv').read_text(encoding='utf8').splitlines():
  db,tid,label,nums=line.split('\t'); group={'SIMG%03d'%int(i) for i in nums.split()}
  if group-bg:raise ValueError('注释超出背景')
  hits=sorted(group&genes);k=len(hits);K=len(group)
  rows.append(dict(db=db,id=tid,name=label,k=k,n=n,K=K,N=N,ratio=k/n,fold=k*N/(K*n),p=tail(N,K,n,k) if n<N else None,genes=hits,simulation=True))
 for x,q in zip(rows,bh([r['p'] for r in rows]) if n<N else [None]*len(rows)):x['q']=q
 return pairs,rows
def plan(mode,ids,actor,snapshot=b""):
 h=hashlib.sha256(json.dumps([mode,sorted(set(ids)),actor,'v1']).encode())
 for f in [Path(__file__),*sorted(assets.glob('*'))]:h.update(f.read_bytes())
 h.update((root/'scripts/catalog.py').read_bytes())
 h.update(snapshot)
 return h.hexdigest()
def main():
 p=argparse.ArgumentParser();p.add_argument('--mode',choices=['both','union'],default='both');p.add_argument('--ids',nargs='+',default=[]);p.add_argument('--actor',required=True);p.add_argument('--approved');p.add_argument('--out',type=Path)
 p.add_argument('--catalog',type=Path)
 a=p.parse_args()
 snapshot=a.catalog.read_bytes() if a.catalog else b''
 pairs,terms=calc(a.mode,a.ids);key=plan(a.mode,a.ids,a.actor,snapshot)
 info=dict(simulation=True,source_sha256=lock['sha256'],digest=key,actor=a.actor,mode=a.mode,ids=a.ids,pairs=len(pairs),n=terms[0]['n'],N=18,terms=18,background=lock['background'],test='upper hypergeometric, global BH; disabled if n=N')
 data=dict(mode=a.mode,pairs=pairs,terms=terms,ids=[x['miRNA'] for x in lock['mirnas'] if not a.ids or x['miRNA'] in a.ids])
 page=(assets/'view.html').read_text(encoding='utf8').replace('__DATA__',json.dumps(data,ensure_ascii=False))
 if a.catalog:
  import catalog
  c=json.loads(snapshot)
  info['catalog']=[c['go'],c['k'],len(c['rows']),catalog.sha(snapshot)]
  page=catalog.render(page,c)
 page=page.replace("$('svg').outerHTML","$('#plot svg').outerHTML").replace('</html>',(assets/'figures.html').read_text(encoding='utf8')+'</html>')
 print(json.dumps(info,ensure_ascii=False))
 if not a.approved:return
 if key!=a.approved or not a.out:raise SystemExit('审批摘要不符或无输出目录')
 a.out.mkdir(parents=True)
 (a.out/'miRNA-Pathways.html').write_text(page,encoding='utf8')
 with (a.out/'miRNA-Terms.csv').open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(terms[0]));w.writeheader()
  for r in terms:w.writerow(dict(r,genes='|'.join(r['genes'])))
 (a.out/'manifest.json').write_text(json.dumps(info,indent=2),encoding='utf8')
if __name__=='__main__':main()
