"""Prueba mínima Bonferroni sobre intervalos de genes. Requiere Python 3.10+, numpy y requests."""
from referencia import base,raw,write,sha
import numpy as np
from collections import Counter,defaultdict
from contextlib import ExitStack
from pathlib import Path
import csv,sys,datetime
src=base.parents[1]/'datos16'/'genetica'
integrado=src.parent/'integrado'
pruebas=('COGRES','COGRES_NC','GLOBALRES','GLOBALRES_NC')
sheets=('S12','S14','S13','S15')
nbp=10**9
chromosomes=[str(i) for i in range(1,23)]+['X','Y','M']
def table(p,sep='\t'):
 with Path(p).open('r',encoding='utf-8-sig',newline='') as h:
  return list(csv.DictReader(h,delimiter=sep))
def files():
 official={r['file_name']:r for r in table(src/'manifiesto.csv',',')}
 with (src/'origen.tsv').open('r',encoding='utf-8-sig') as h:
  origen={Path(r[0]).name:r[2:] for r in csv.reader(h,delimiter='\t') if r}
 paths=[]
 manifest=[['archivo','bytes','SHA256','MD5_NIAGADS','url']]
 for key in pruebas:
  p=src/('Meta_autopsy_pet.'+key+'_b37_p-valueonly.txt')
  digest=sha(p)
  assert digest==origen[p.name][0] and sha(p,'md5')==official[p.name]['md5']
  manifest.append([p.name,p.stat().st_size,digest,official[p.name]['md5'],origen[p.name][1]])
  paths.append(p)
 write('origen_gwas.tsv',manifest)
 return paths
def variants(paths):
 # Se verifica fila a fila el emparejamiento de todas las posiciones y alelos. Fallar si el proveedor reorganiza las tablas.
 length=4840740
 pos=np.empty(length,dtype=np.int64)
 names=np.empty(length,dtype='S24')
 pairs=np.empty(length,dtype='S12')
 pv=np.empty((length,4),dtype=np.float64)
 alt_swaps=Counter()
 with ExitStack() as stack:
  streams=[stack.enter_context(f.open('rb',buffering=2**20)) for f in paths]
  for h in streams:assert h.readline().split()==b'CHR SNP BP EffectAllele AlternateAllele P'.split()
  for i,block in enumerate(zip(*streams,strict=True)):
   header,p0=block[0].rstrip().rsplit(None,1)
   chr0,snp,bp,ref,alt=header.split()
   ch=int(chr0)
   assert 1<=ch<=22 and 0<int(bp)<nbp
   key=min(ref,alt)+b'/'+max(ref,alt)
   assert len(snp)<=24 and len(key)<=12 and ref!=alt
   pos[i]=ch*nbp+int(bp)
   names[i]=snp
   pairs[i]=key
   pv[i,0]=float(p0)
   for j in (1,2,3):
    prefix,p=block[j].rstrip().rsplit(None,1)
    if prefix!=header:
     assert prefix.split()==[chr0,snp,bp,alt,ref],(i,header,prefix)
     alt_swaps[pruebas[j]]+=1
    pv[i,j]=float(p)
   if i%1000000==0:print('filas',i,flush=True)
 assert i+1==length
 assert np.isfinite(pv).all() and (pv>0).all() and (pv<=1).all()
 print('inversiones entre archivos',alt_swaps,flush=True)
 order=np.argsort(pos,kind='stable')
 same=np.flatnonzero(np.diff(pos[order])==0)
 duplicated=defaultdict(list)
 for k in np.unique(np.concatenate([same,same+1])):
  j=order[k]
  duplicated[(int(pos[j]),pairs[j])].append(j)
 # Mismo par alélico y mismos cuatro valores p se considera una sola prueba.
 # Si difieren las p se retienen todas las pruebas distintas como corrección conservadora.
 remove=set()
 conflicts=0
 for group in duplicated.values():
  seen=set()
  for j in sorted(group,key=lambda j:names[j]):
   p=pv[j].tobytes()
   if p in seen:remove.add(j)
   seen.add(p)
  if len(seen)>1:conflicts+=1
 if remove:
  keep=np.ones(len(pos),dtype=bool)
  keep[list(remove)]=False
  order=order[keep[order]]
 qc=[['filas','posiciones_repetidas_exceso','duplicados_identicos_eliminados','claves_con_p_discrepantes','pruebas','cromosomas','version_python','version_numpy'],
     [length,len(same),len(remove),conflicts,len(order),len(np.unique(pos//nbp)),sys.version.split()[0],np.__version__]]
 print(qc[-1],flush=True)
 write('control_variantes.tsv',qc)
 return pos[order],names[order],pv[order]

def check_paper(pos,names,pv):
 # Validación de qué fenotipo corresponde a cada archivo a partir de las tablas S12 a S15.
 paper=table(integrado/'genetica_coeficientes_publicados.tsv')
 counts=Counter()
 for r in paper:
  bp=int(float(r['CHR']))*nbp+int(float(r['BP']))
  i=np.searchsorted(pos,bp)
  assert pos[i]==bp
  for j,key in enumerate(pruebas):
   p=float(r['meta_P'])
   counts[r['tabla'],key]+=int(abs(pv[i,j]-p)<=0.005*max(p,pv[i,j]))
 rows=[['suplemento','N_publicado','muestra','fenotipo',*pruebas]]
 for t,key in zip(sheets,pruebas):
  part=[a for a in paper if a['tabla']==t]
  assert len(part)==counts[t,key] and all(counts[t,k]==0 for k in pruebas if k!=key)
  rows.append([t,len(part),part[0]['muestra'],part[0]['fenotipo'],*[counts[t,k] for k in pruebas]])
 write('control_poblaciones.tsv',rows)
def num(x):return format(float(x),'.12g')
def run():
 pos,names,pv=variants(files())
 check_paper(pos,names,pv)
 ref=table(raw/'genes_grch37.tsv')
 assert len(ref)==len(set(r['ENSG'] for r in ref)) # Propiedad verificada de esta versión, sin intervalos múltiples.
 starts=np.array([nbp*(chromosomes.index(r['chr'])+1)+int(r['inicio']) for r in ref],dtype=np.int64)
 ends=np.array([nbp*(chromosomes.index(r['chr'])+1)+int(r['fin']) for r in ref],dtype=np.int64)
 assert np.all(starts<=ends)
 left=np.searchsorted(pos,starts,side='left')
 right=np.searchsorted(pos,ends,side='right')
 ns=right-left
 tested=int((ns>0).sum())
 ng=4*tested
 print('ENSG con prueba',tested,'sin variante',len(ref)-tested,flush=True)
 cover=np.zeros(len(pos)+1,dtype=np.int32)
 np.add.at(cover,left,1);np.add.at(cover,right,-1)
 cover=np.cumsum(cover[:-1])
 print('variantes con gen',int(np.count_nonzero(cover)),'solapadas',int((cover>1).sum()),'intergenicas',int((cover==0).sum()),flush=True)
 assert int(ns.sum())==int(cover.sum())
 write('cobertura.tsv',[['anotaciones_ENSG','genes_con_variantes','genes_sin_variantes','SNP_en_1_o_mas_genes','SNP_en_multiples_genes','SNP_intergenicos','pares_variante_gen','pruebas_4_fenotipos'],[len(ref),tested,len(ref)-tested,np.count_nonzero(cover),(cover>1).sum(),(cover==0).sum(),ns.sum(),ng]])
 header=['ENSG','gen','n_variantes','p_min','p_bonf_gen','p_bonf_genoma','p_bonf_cuatro','SNP_min','BP_min','n_empates','chr','inicio','fin','biotipo']
 summary=[['archivo','genes_probados','genes_p_bonf_gen_menor_0.05','genes_p_bonf_genoma_menor_0.05','genes_p_bonf_cuatro_menor_0.05','ENSG_primero','gen_primero','p_bonf_gen_primero','p_bonf_genoma_primero','SNP_min_GWAS','p_min_GWAS','SNP_p_menor_5e-8']]
 leaders=[['archivo','puesto',*header]]
 top_snp=[['archivo','SNP','chr','bp','p','n_genes','ENSG','genes']]
 for j,key in enumerate(pruebas):
  p=pv[:,j]
  rows=[];order=[]
  for i,r in enumerate(ref):
   n=int(ns[i])
   if not n:
    result=['']*7
   else:
    sub=p[left[i]:right[i]]
    idx=left[i]+int(sub.argmin()) # posiciones únicas en esta versión y ya ordenadas
    low=float(p[idx])
    p_g=min(1.,low*n)
    p_f=min(1.,p_g*tested)
    p_a=min(1.,p_g*ng)
    result=[num(low),num(p_g),num(p_f),num(p_a),names[idx].decode(),int(pos[idx]%nbp),int(np.count_nonzero(sub==low))]
    order.append((p_g,low,r['ENSG'],i))
   rows.append([r['ENSG'],r['gen'],n,*result,r['chr'],r['inicio'],r['fin'],r['biotipo']])
  write(key+'.tsv',[header]+rows)
  order.sort()
  for rank,(_,_,_,i) in enumerate(order[:50],1):leaders.append([key,rank,*rows[i]])
  first=rows[order[0][-1]]
  m=int(p.argmin())
  summary.append([key,tested,*[sum(g*k<.05 for g,l,ensg,i in order) for k in (1,tested,ng)],first[0],first[1],first[4],first[5],names[m].decode(),num(p[m]),int((p<5e-8).sum())])
  print(summary[-1],flush=True)
  for k in sorted(set(np.flatnonzero(p<5e-8))|{m,int(np.searchsorted(pos,18*nbp+55473651))},key=lambda k:(p[k],int(pos[k]))):
   genes=[ref[u] for u in np.flatnonzero((starts<=pos[k])&(pos[k]<=ends))]
   assert len(genes)==cover[k]
   top_snp.append([key,names[k].decode(),int(pos[k]//nbp),int(pos[k]%nbp),num(p[k]),len(genes),','.join(g['ENSG'] for g in genes),','.join(g['gen'] for g in genes)])
 write('resumen.tsv',summary)
 write('primeros50_genetica.tsv',leaders)
 write('variantes_referencia.tsv',top_snp)
if __name__=='__main__':run()
