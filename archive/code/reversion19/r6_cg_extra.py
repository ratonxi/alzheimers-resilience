from r6_base import *
from itertools import combinations,product
import json
from scipy import stats
def roles():
 x=srctab('vcell','cellgemma_wakeup_screen.csv')
 s=json.loads((G/'models/vcell/r6_cellgemma/r6_cellgemma_inputs.json').read_text(encoding='utf8'))
 assert len(s['basal_profiles'])==9
 genes=pd.Index(s['genes_19720']);v0=['awake_vs_dormant_sst_vec','l23_resilient_vs_ad_vec']
 records=[]
 for tag in v0+['itg_awake_vs_dormant_vec','mtg_awake_vs_dormant_vec']:
  a=np.asarray(s[tag]);share=(a/np.linalg.norm(a))**2
  for g in 'VGF SST SCG2 SCG3 BDNF GAD1 NTRK2 GRIA4 NPTX2 NRN1 PCSK1 NPAS4 STMN2 SLC25A27 MRPS15 DLG4 SLC32A1'.split():
   if g not in genes:continue
   j=genes.get_loc(g)
   records.append(dict(vector=tag,gen=g,valor=a[j],aporte2=share[j],posicion=1+int((share>share[j]).sum()),similaridad_itg_mtg=np.corrcoef(s['itg_awake_vs_dormant_vec'],s['mtg_awake_vs_dormant_vec'])[0,1]))
 save(records,'r6_gem_extra_vec')
 d=x[x['mode']=='drug'].copy()
 assert set(d.group)=={'Negative_Decoy','R5_Candidate'}
 prot=d.drop_duplicates('pert_id').set_index('pert_id').group.eq('Negative_Decoy')
 assert len(prot)==14 and prot.sum()==4
 sets=np.array(list(combinations(range(14),4)));assert len(sets)==1001
 M=np.zeros((1001,14),bool);M[np.arange(len(sets))[:,None],sets]=True
 assert (M==prot.to_numpy()).all(1).sum()==1
 W=(~M)/10.-M/4.
 cmp=[];rank=[];nu=[]
 for m in ['pure_residual_shift','context_marker_token_score','context_marker_lfc','context_aligned_shift','lfc_SST','lfc_VGF','lfc_NPAS4','lfc_NPTX2','lfc_NRN1']:
  for j,w in list(d.groupby('cell_context'))+[('9_perfiles',d)]:
   z=w.pivot(index='pert_id',columns='cell_id',values=m).loc[prot.index]
   assert z.notna().all().all()
   c=z[prot].to_numpy();t=z[~prot].to_numpy();delta=t.mean()-c.mean()
   a=W@z.to_numpy().mean(axis=1)
   cmp.append(dict(escala=m,contexto=j,perfiles=z.shape[1],donantes=w.donor_id.nunique(),candidatos=t.mean(),controles=c.mean(),d=delta,p=(abs(a)>=abs(delta)-1e-10).mean(),p_pos=(a>=delta-1e-10).mean(),n=len(W),n_variacion=(z.nunique(axis=0)>1).sum()))
   if m in ['pure_residual_shift','context_marker_token_score']:
    for lab,h in z[~prot].iterrows():
     v=h.to_numpy();r=v-c.mean(0)
     ref=np.vstack([v,c]);rr=[(e-(ref.sum(0)-e)*.25).mean()for e in ref]
     rank.append(dict(escala=m,contexto=j,nombre=lab,perfiles=len(v),promedio=v.mean(),d=r.mean(),mayor_max=int((v>c.max(axis=0)+1.e-10).sum()),mayor_media=int((r>1.e-10).sum()),peor=r.min(),mejor=r.max(),posicion=1+int((z.mean(axis=1)>v.mean()+1.e-10).sum()),p_5=np.mean(np.array(rr)>=r.mean()-1e-10)))
   for tag,sub in [('candidatos',w[w.group=='R5_Candidate']),('controles',w[w.group=='Negative_Decoy'])]:
    nu.append(dict(escala=m,contexto=j,grupo=tag,n=len(sub),positivos=int((sub[m]>0).sum()),negativos=int((sub[m]<0).sum()),ceros=int((sub[m]==0).sum()),unicos=sub[m].nunique(),lim_inf=sub[m].min(),lim_sup=sub[m].max()))
 f=pd.DataFrame(cmp)
 p=f.escala.isin(['pure_residual_shift','context_marker_token_score','context_marker_lfc'])
 f.loc[p,'holm12']=holm(f[p].p);f['holm36']=holm(f.p)
 save(f,'r6_gem_grupos');save(rank,'r6_gem_frente');save(nu,'r6_gem_variacion')
 print(report(f[p],'escala contexto d p p_pos holm12 n_variacion',5),flush=True)
 g=x[x['mode']!='drug'].copy()
 g['gen']=g.pert_id.str.split('_').str[0]
 ct=[]
 for target in ['NRN1','NPTX2','SLC25A27']:
  a=g[g.gen.eq(target)].copy();b=a.pivot(index='cell_id',columns='mode',values='lfc_'+target)
  v=b.iloc[:,b.columns.get_loc('gene_kd')]
  y=b.drop(columns='gene_kd').iloc[:,0];tk='lfc_'+target
  ct.append(dict(gen=target,n=len(b),act=y.mean(),kd=v.mean(),act_mayor=int((y>v).sum()),act_pos=(y>0).sum(),kd_neg=(v<0).sum(),indiferente=(v==y).sum(),act_max=y.max(),kd_min=v.min()))
 save(ct,'r6_gem_direccion')
 print(pd.DataFrame(ct).round(5).to_string(index=False),flush=True)
def matrix(gg):
 p=K/'receptores.parquet'
 if not p.exists():
  with h5py.File(next(OLD.glob('SEAAD_Sst_*RNA*.h5ad')),'r')as h:
   genes=pd.Index(h['var'][h['var'].attrs['_index']].asstr()[:]); pos=genes.get_indexer(gg)
   assert genes.is_unique and pos.min()>=0
   x=h['X'];ind=x['indptr'][:];out=np.zeros((len(ind)-1,len(gg)),float)
   n=field(h,'Number of UMIs')
   for start in range(0,len(n),4096):
    end=min(len(n),start+4096);sl=slice(ind[start],ind[end])
    b=sparse.csr_matrix((x['data'][sl],x['indices'][sl],ind[start:end+1]-ind[start]),shape=(end-start,len(genes)))
    out[start:end]=b[:,pos].toarray()
   d=pd.DataFrame(out,columns=gg)
   d['key']=field(h,'sample_id')
   d.to_parquet(p,index=False)
 return pd.read_parquet(p)
def check():
 table=srctab('bbb','target_expression_and_combo_pk.csv')
 a=table[table.det_pct_awake_sst_mtg.notna()&~table.gene_symbol.str.contains('/',na=False)].drop_duplicates('gene_symbol').set_index('gene_symbol')
 gs=a.index.to_list()
 assert {'PDE4B','NTRK2','HCRTR2','GRIA4'}<=set(gs)
 d=rna()
 x=matrix(list(dict.fromkeys(gs+['SST','VGF'])))
 assert np.array_equal(d.key,x.key)and np.array_equal(d.SST>0,x.SST>0)and np.array_equal(d.VGF>0,x.VGF>0)
 info=[];rates=[]
 for reg in ['ITG','MTG']:
  for lab,sel in [('general',d.n>=4000),('comparacion',d.n.between(8000,20000)),('vector',d.n.between(5000,20000)&d.ad.eq(3))]:
   q=d[sel&d.region.eq(reg)]
   g=q.groupby('id').est.value_counts().unstack(fill_value=0)
   for minimum in [1,2,3]:
    or0=g[1]+g[2];and0=g[2]
    donor_or=or0.ge(minimum);donor_and=and0.ge(minimum)
    info.append(dict(region=reg,muestra=lab,minimo=minimum,n=len(q),personas=len(g),ninguno=g[0].sum(),solo_uno=g[1].sum(),ambos=g[2].sum(),cualquiera=or0.sum(),par_OR=int((donor_or&g[0].ge(minimum)).sum()),par_AND=int((donor_and&g[0].ge(minimum)).sum()),solo_uno_OR=g[1].sum()/or0.sum(),media_solo_uno=(g.loc[donor_or,1]/or0[donor_or]).mean()))
   def get(mask):
    s=q[mask]
    s=s[s.groupby('id').est.transform('size')>=3]
    return (x.loc[s.index,gs]>0).groupby(s.id).mean()*100
   u=get(q.est>0);v=get(q.est==2);w=get(q.est==0)
   ids=u.index.intersection(v.index).intersection(w.index)
   for gene in gs:
    rec=dict(gen=gene,region=reg,muestra=lab,n_OR=len(u),n_AND=len(v),n_00=len(w),n_comun=len(ids),media_OR=u[gene].mean(),media_AND=v[gene].mean(),media_00=w[gene].mean(),
      misma_OR=u.loc[ids,gene].mean(),misma_AND=v.loc[ids,gene].mean(),misma_00=w.loc[ids,gene].mean())
    if lab=='general':
     r1=a.loc[gene,'det_pct_awake_sst_'+reg.lower()];r2=a.loc[gene,'det_pct_dormant_sst_'+reg.lower()]
     rec.update(error_or=r1-rec['media_OR'],error_cero=r2-rec['media_00'])
    rates.append(rec)
 save(info,'r6_gem_OR');save(rates,'r6_gem_frecuencia')
 f=pd.DataFrame(rates)
 print(f[['error_or','error_cero']].abs().max().to_dict(),flush=True)
 assert f[['error_or','error_cero']].abs().max().max()<.011
if __name__=='__main__':roles();check()
