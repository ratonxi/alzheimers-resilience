from gvd_directo import *
from urllib.parse import urlencode
UNIU='https://rest.uniprot.org/uniprotkb/stream?'+urlencode({'query':'(proteome:UP000005640) AND (reviewed:true)','format':'tsv','compressed':'true','fields':'accession,gene_primary,length,mass,go_c,go_f,go_p,ft_transmem,keyword,cc_subcellular_location'})
HPA='https://v25.proteinatlas.org/download/tsv/subcellular_location.tsv.zip'
KWORD={'rib':'Ribosomal protein','rbp':'RNA-binding','rnp':'Ribonucleoprotein','mem':'Membrane','pm':'Cell membrane','tm':'Transmembrane','gpi':'GPI-anchor','syn':'Synapse','nuc':'Nucleus','proj':'Cell projection','mit':'Mitochondrion','chap':'Chaperone','csk':'Cytoskeleton','lyso':'Lysosome','golgi':'Golgi apparatus','ves':'Cytoplasmic vesicle','prot':'Proteasome','reg':'Translation regulation','cyt':'Cytoplasm','secret':'Secreted','er':'Endoplasmic reticulum','resp':'Respiratory chain','endo':'Endosome','mtub':'Microtubule','ca':'Calcium','glyco':'Glycoprotein','adh':'Cell adhesion'}
ESPEC=['rib','rbp_plus','nuc','mem','syn_plus','chap','csk','mit','tm','pm','glyco','excito','neuronal','estruc','splicing','mito_rib']
@lru_cache(None)
def upan():
 d=pd.read_csv(public('uniprot_human_20261220.tsv.gz',UNIU,limit=90000000,wait=92),sep='\t',low_memory=False)
 d.columns=['ac','g','len','mass','cc','mf','bp','trans','kw','loc']
 d=d[d.g.notna()&~d.g.duplicated(keep=False)].set_index('g')
 terms=d.kw.fillna('').str.get_dummies(sep=';')
 p=pd.DataFrame(index=d.index)
 for a,v in KWORD.items():
  if v in terms:p[a]=terms[v].astype(bool)
 p['mito_rib']=p.rib & p.mit
 p['rib_cit']=p.rib&~p.mit
 p['syn_plus']=p.syn|d.cc.str.contains(r'synap|postsynaptic|presynaptic',case=False,na=False)
 p['rbp_plus']=p.rbp|p.rnp|p.rib|d.mf.str.contains('RNA binding',case=False,na=False)
 p['traduccion']=p.rib|p.reg|d.bp.str.contains('translation|ribosome',case=False,na=False)
 p['chaperona_amplia']=p.chap|d.bp.str.contains('protein folding',case=False,na=False)
 p['splicing']=d.cc.str.contains(r'spliceosom',case=False,na=False)|d.bp.str.contains('splicing',case=False,na=False)
 p['histona']=p.index.str.match(r'^H([1234][ACBEXZ-]|IST\d)')|d.cc.str.contains('nucleosome',na=False)
 p['adhesion']=d.bp.str.contains(r'adhesion',case=False,na=False)
 p['rna_nuc']=p.nuc&p.rbp_plus
 p['hidrof']=p.tm|p.gpi
 p['excito']=p.index.isin(SYN)
 p['estruct_nuc']=p.index.isin(CHR)
 p['neuronal']=p.index.isin(NEURO)
 p['estruc']=p.csk|p.mtub
 p['canales']=d.mf.str.contains('ion channel activity',case=False,na=False)
 p['proteasoma_GO']=d.cc.str.contains('proteasome',case=False,na=False)
 p['tca']=d.bp.str.contains('tricarboxylic acid',case=False,na=False)
 q=pd.read_csv(public('hpa25_loc.zip',HPA),sep='\t',low_memory=False)
 q=q[q['Gene name'].notna()&~q['Gene name'].duplicated(keep=False)].set_index('Gene name')
 good=q.Reliability.ne('Uncertain')
 z=q['Main location'].fillna('')+';'+q['Additional location'].fillna('')
 slots={'hpa_nuc':r'Nucle|chromatin|Kinetochore','hpa_mem':r'Plasma membrane|Cell Junctions','hpa_mit':r'Mitochondr','hpa_cyt':'Cytosol','hpa_nol':'Nucleoli'}
 p['hpa']=p.index.isin(q.index[good])
 for k,pat in slots.items():p[k]=p.index.isin(q.index[good&z.str.contains(pat,case=False)])
 p['ln_aa']=np.log(d['len'].astype(float))
 return p
def omit_profiles(gn):
 p=upan().reindex(gn)
 def hits(keys):
  return p[keys].eq(True).any(axis=1).to_numpy()
 def g0(mask):return gn[~mask]
 omit={s:g0(hits([s])) for s in ['rib','rbp_plus','mem','tm','mit','chap','nuc','syn_plus','csk','traduccion','estruc','pm','glyco','hidrof','hpa_nuc']}
 omit['rbp_nuc']=g0(hits(['rbp_plus','nuc','histona']))
 omit['rbp_mem']=g0(hits(['rbp_plus','mem','histona']))
 omit['rbp_mem_nuc']=g0(hits(['rbp_plus','mem','nuc','histona']))
 omit['rbp_syn_tm']=g0(hits(['rbp_plus','syn_plus','tm','glyco','histona']))
 omit['tanda_previa']=gn.difference(EXTRA_HIP+NEURO+CHR+SYN)
 for k in ['rib','mem','rbp_plus','nuc','syn_plus','mit','tm','pm','estruc','glyco']:
  omit['solo_'+k]=gn[hits([k])]
 return omit
def local_scores(m,e,w):
 gn=e.columns.intersection(w.index)
 x=e[gn].copy();w=w.loc[gn]
 H=x.to_numpy()
 G=w.to_numpy()
 ref=st(G)
 val=H@ref/(len(G)-1)
 # Change to log2 per SD of SP. Centring log-intensities across proteins does not affect a centred reference score.
 lower=G<=np.quantile(G,.25);upper=G>=np.quantile(G,.75)
 out={'SP':val,'cuartil':H[:,upper].mean(axis=1)-H[:,lower].mean(axis=1),'rango':st(rankdata(H,axis=1).T).T@st(rankdata(G))/(len(G)-1),'p5':H@st(np.clip(G,*np.quantile(G,[.05,.95])))/(len(G)-1)}
 return out
def rankcf(m,mat,tag,ref,variant):
 sel=mat.dropna(axis=1).columns.intersection(ref.dropna().index)
 yy=local_scores(m,mat[sel],ref[sel])[variant]
 y,meta=score(mat[sel],m,ref[sel])
 if variant=='SP':assert np.allclose(y,yy)
 else:
  meta=calc(yy,m)|dict(genes=len(sel));a,b,c,d=ind(m)
  meta.update(A_menores=int((yy[a,None]<yy[None,b]).sum()),B_menores=int((yy[c,None]<yy[None,d]).sum()))
 return dict(omision=tag,variante=variant,**meta)
def original(m,mat,ref):
 y,d=score(mat,m,ref)
 cov=pd.read_parquet(C/'gvd_cov.parquet').copy()
 assert np.allclose(cov.SP_797,y)
 m=m.assign(lote=m.cohort.eq('B').astype(float))
 rows=[]
 for sel in ['todos','dentro','control']:
  mask=np.ones(len(m),bool) if sel=='todos' else m.type.ne('control').to_numpy() if sel=='dentro' else m.type.eq('control').to_numpy()
  for cn in ['N_gen','N_pep','N_MSMS','N_MBR','MBR_pct','med_gen','log_suma','orden','SP']:
   u=m[['lote']].copy();u['valor']=y;u['q']=cov[cn];u=u.loc[mask]
   if sel!='control':
    u['tangle']=m.type.eq('AT8').astype(int)
    if sel=='todos':u['gvd']=m.type.eq('GVD').astype(int)
   for c in [['lote']]+([['lote','tangle','gvd'] if sel=='todos' else ['lote','tangle']] if sel!='control' else []):
    r=regress(u,'q','valor',c)
    rows.append(dict(grupo=sel,rasgo=cn,ajuste=','.join(c),**r))
 save(rows,'gvd_calidad_relacion')
def prune():
 m,e=read_raw()
 z=e.dropna(axis=1);sp=gr().SP.dropna()
 t=z.columns.intersection(sp.index);assert len(t)==797
 rows=[]
 mats=omit_profiles(t)
 for label,idx in [('ninguna',t)]+list(mats.items()):
  if len(idx)<6:continue
  for variant in (['SP','cuartil','p5','rango'] if label in ['ninguna','rib','rbp_plus','rbp_mem','rbp_mem_nuc','rbp_syn_tm','mem'] else ['SP']):
   rows.append(rankcf(m,z[idx],label,sp,variant))
 q=pd.DataFrame(rows);q['holm']=holm(q.p_signo_max);q['q']=bh(q.p_signo_max)
 save(q,'gvd_omisiones')
 original(m,z[t],sp)
 print(report(q[(q.variante=='SP')&q.omision.isin(['ninguna','rib','rbp_plus','nuc','mem','rbp_nuc','rbp_mem','rbp_mem_nuc','rbp_syn_tm','solo_rib','solo_mem','solo_rbp_plus','solo_nuc','solo_mit','solo_pm','solo_tm','solo_syn_plus'])],'omision genes b_min b_max A_menores B_menores p_signo_max q holm',5))
if __name__=='__main__':prune()
