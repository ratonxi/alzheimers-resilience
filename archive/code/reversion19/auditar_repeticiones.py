"""Repeat outer splits for the two panels defined by auditar_ml.
Run once with --jobs 1 or a few parallel workers. Checkpoints are aggregate only.
"""
from auditar_ml import *
from concurrent.futures import ThreadPoolExecutor
from subprocess import run,STDOUT
ROOT=Path(__file__).resolve().parent
MODES=['aleatoria','lotes']
FIVE=['BCKDHB','BDH1','DBT','MRPL47','FASN']
def worker(data,out,idx,njobs,end):
 with threadpool_limits(1):
  u=load(*(get(data,i,False) for i in [0,1,2]))
  for seed in range(43+idx,end+1,njobs):
   for mode in MODES:
    dst=out/f'{mode}_{seed}.json'
    if dst.exists():
     obj=json.loads(dst.read_bytes());assert len(obj['res'])==10 and len(obj['sel'])>0
     continue
    a,b,c=nested(u,mode,seed,full=True)
    sel=c[c.metodo=='rfe']
    h={'res':b.to_dict('records'),'detail':a.to_dict('records'),'sel':sel.groupby(['universo','gen']).size().rename('veces').reset_index().to_dict('records')}
    temp=dst.with_suffix('.tmp')
    temp.write_text(json.dumps(h,ensure_ascii=False,allow_nan=False),encoding='utf8')
    temp.replace(dst)
def summary(data,out,end):
 bucket={k:[] for k in ['res','sel','detail']}
 for s in range(43,end+1):
  for m in MODES:
   h=json.loads((out/f'{m}_{s}.json').read_bytes())
   for key in h:bucket[key].append(pd.DataFrame(h[key]).assign(particion=m,seed=s))
 def write(x,name):
  x.to_csv(out/('ml_rep_'+name+'.tsv'),sep='\t',index=False,float_format='%.12g')
 a,b,c=[pd.concat(bucket[k],ignore_index=True) for k in ['res','sel','detail']]
 assert len(c)==(end-42)*200 and (c.n_total>0).all() and (c.n_select>0).all()
 write(a,'resultados');write(c,'detalle');write(b,'veces')
 cat=['particion','universo']
 st=b.groupby(['gen']+cat).veces.sum().unstack(cat).fillna(0).astype(int)
 st.columns=['_'.join(u) for u in st.columns]
 assert st.shape[1]==4
 k=10*(end-42)
 st['fraccion_total']=st.mean(axis=1)/k
 st['min_frac']=st.iloc[:,:4].min(axis=1)/k
 st['fraccion_ampliado']=(st.aleatoria_ampliado+st.lotes_ampliado)/(k*2)
 st['antes5']=st.index.isin(FIVE)
 st['extra']=~st.index.isin(data['allgenes'])
 st=st.sort_values('fraccion_total',ascending=False)
 write(st.reset_index(),'estabilidad')
 cols=cat+['metodo']
 frec=a.groupby(cols).agg(n=('seed','size'),AUC=('AUC_media','mean'),min=('AUC_media','min'),max=('AUC_media','max'),sd=('AUC_media','std'),acierto=('acierto','mean'),AUC_total=('AUC_global','mean')).reset_index()
 write(frec,'resumen')
 print(frec.query("metodo in ['rfe','rfe_cruda']").round(5).to_string(index=False))
 print(st.head(20).round(4).to_string())
 print(st[st.extra].sort_values('fraccion_ampliado',ascending=False).head(10).round(4).to_string())
def main():
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('folder',type=Path)
 p.add_argument('--out',required=True,type=Path)
 p.add_argument('--jobs',type=int,default=1)
 p.add_argument('--end',type=int,default=62)
 p.add_argument('--worker',type=int,default=-1)
 p.add_argument('--summary',action='store_true')
 a=p.parse_args()
 if not __debug__:raise SystemExit('Run without -O')
 assert 1<=a.jobs<=8 and 43<=a.end<=62
 a.out.mkdir(exist_ok=True,parents=True)
 if a.worker>=0:
  worker(a.folder,a.out,a.worker,a.jobs,a.end);return
 def launch(i):
  env=os.environ.copy()
  for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:env[k]='1'
  cf=(0x08000000|0x00004000) if os.name=='nt' else 0
  with (a.out/f'worker_{i}.log').open('w',encoding='utf8') as f:
   cmd=[sys.executable,'-u',str(Path(__file__).resolve()),str(a.folder),'--out',str(a.out),'--worker',str(i),'--jobs',str(a.jobs),'--end',str(a.end)]
   run(cmd,stdout=f,stderr=STDOUT,creationflags=cf,env=env,check=True)
  print('Completed worker',i,flush=True)
 if not a.summary:
  with ThreadPoolExecutor(max_workers=a.jobs) as pool:list(pool.map(launch,range(a.jobs)))
 with threadpool_limits(1):
  u=load(*(get(a.folder,i,False) for i in [0,1,2]))
  summary(u,a.out,a.end)
if __name__=='__main__':main()
