from arn_firma import *
from arn_global import holm
from collections import Counter
import itertools
def annotations(src):
 with gzip.open(checked(src,'wgEncodeGencodeAttrsVM29.txt.gz'),'rt',encoding='utf-8') as file:
  rows=[r.split('\t',5)[:5] for r in file]
 v=pd.DataFrame(rows,columns=['ensembl','gen_ref','tipo29','omit','tx'])
 assert v.tx.is_unique
 with tarfile.open(checked(src,'GSE237258_RAW.tar')) as f:
  with gzip.open(f.extractfile(f.getmembers()[0])) as r:ids=list(pd.read_csv(r,sep='\t',usecols=['Name']).Name)
 assert len(ids)==len(set(ids)) and set(ids)<=set(v.tx)
 v['ok']=v.tx.isin(ids)
 ab=v.groupby('ensembl').agg(gen_ref=('gen_ref','first'),tipo29=('tipo29','first'),tx29=('ok','size'),presentes=('ok','sum'))
 return ab
def compare_mice(src,folder):
 t=tsv(folder,'arn_filas')
 mur=t[t.tabla.eq(16)].copy()
 s=annotations(src)
 r=mur.join(s,on='ensembl')
 assert r.gen_ref.notna().all()
 print('ausencias',r.loc[r.presentes.eq(0),'tipo29'].value_counts().to_dict(),flush=True)
 lines=[]
 for version,tag in [(31,'arn'),(29,'arn29')]:
  a=tsv(folder,tag+'_raton').set_index('ensembl')
  v=r.join(a,how='left',on='ensembl',rsuffix='_nuevo')
  h=v.loc[v.b.notna()].copy()
  for name,xx,yy in [('fraccion','sin','sin_nuevo'),('homogenizado','hom','hom_nuevo'),('diferencia','delta','b'),('diferencia_con_longitud','delta','b_longitud'),('diferencia_por_mediana','delta','b_med_norm')]:
   pv=h.p if name=='diferencia' else None
   row=dict(version=version,medida=name,n=len(h),representados=int((r.presentes>0).sum()),coincide=int((h[xx]*h[yy]>0).sum()),
            pearson=h[xx].corr(h[yy]),spearman=h[xx].corr(h[yy],method='spearman'))
   if pv is not None:
    row.update(nominal=int((h.p<.05).sum()),nominal_perm=int((h.perm<.05).sum()),estable=int(h.estable.sum()),
     q_min=h.q.min(),rho_perm_fila=h.perm.corr(h.p_fila,method='spearman'),rho_perm_modelo=h.perm.corr(h.p_modelo,method='spearman'),
     ranking_menor20_perm=int((h.nsmallest(20,'p_modelo').perm<.05).sum()))
   lines.append(row)
  if version==29:
   assert h.presentes.min()>0 and set(h.ensembl)==set(r.ensembl[r.presentes.gt(0)])
   write(v,folder/'arn_ratones_cotejados.tsv')
 out=pd.DataFrame(lines);write(out,folder/'arn_cotejo.tsv')
 print(out.loc[out.medida.eq('diferencia')].round(5).to_string(index=False),flush=True)
def eld(folder):
 x=tsv(folder,'arn_elm_ref').dropna(subset=['gen']).set_index('gen')
 assert x.index.is_unique
 return x
def transfer(folder):
 x=eld(folder)
 q=tsv(folder,'arn_gse_genes').set_index('gen')
 tests={'fraccion12685':q.b}
 for tag,df in humanlists(folder).items():
  for nm in ['hom','sin','delta']:tests[tag+'_'+nm]=df[nm]
 rows=[];dts=[]
 for name,w in tests.items():
  g=x.index.intersection(w.index)
  if len(g)<5:continue
  t=x.loc[g];v=w.loc[g]
  for a in ['S5_b','S6_b','delta_des','delta_val']:
   b=t[a]
   rows.append(dict(origen=name,tejido=a,n=len(t),coinciden=int((b*v>0).sum()),coinciden_centro=int(((b-b.median())*(v-v.median())>0).sum()),
      r=b.corr(v),rs=b.corr(v,method='spearman'),sin_extremos=b.clip(*b.quantile([.05,.95])).corr(v.clip(*v.quantile([.05,.95])))))
  dts.extend(dict(origen=name,gen=g1,b=v[g1],**t.loc[g1].to_dict()) for g1 in g)
 write(rows,folder/'arn_elm.tsv');write(dts,folder/'arn_elm_genes.tsv')
 print(pd.DataFrame(rows).query("origen in ['fraccion12685','S6_delta','S11_delta']").round(4).to_string(index=False))
if __name__=='__main__':
 arg=argparse.ArgumentParser(description=__doc__);arg.add_argument('directorio',type=Path);arg.add_argument('--out',type=Path,default=Path('resultados'))
 opt=arg.parse_args();compare_mice(opt.directorio,opt.out);transfer(opt.out)
