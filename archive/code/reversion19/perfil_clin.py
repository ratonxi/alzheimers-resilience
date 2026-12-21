from perfil_sst import HIGH
from sea_test import *
from programas import INH,EXC
LAYERS=['L1','L2/3','L4','L5','L6']
ssnames=['porcion','sst','parte_alta','parte_resto']
CLIN_N=['edad','mujer','rin','ph','pmi']
def valid_sst(z):
 return all(str(col).startswith('Sst_') for col in z)
def group(x):
 a=x.groupby(['id','sub'],observed=True).size().unstack(fill_value=0)
 s=x.loc[x['sub'].eq('Sst')]
 z=s.groupby(['id','sup'],observed=True).size().unstack(fill_value=0).reindex(a.index,fill_value=0)
 assert np.array_equal(a.Sst,z.sum(axis=1))
 assert valid_sst(z)
 a=a.reindex(columns=INH+EXC,fill_value=0)
 z=z.reindex(columns=sorted(HIGH),fill_value=0)
 c=pd.DataFrame(index=a.index)
 c['I']=a[INH].sum(axis=1);c['E']=a[EXC].sum(axis=1)
 c['S']=a.Sst;c['H']=z[list(HIGH)].sum(axis=1);c['L']=c.S-c.H
 for j,lab in enumerate(['L2/3 IT','L4 IT','L5 IT']):
  c['capa'+str(j)]=np.log((a[lab]+.5)/(a['L6 IT']+.5))
 return c
def derived(c):
 c=c.copy()
 c['porcion']=np.log((c.H+.5)/(c.L+.5))
 c['sst']=np.log((c.S+.5)/(c.I-c.S+.5))
 c['parte_alta']=np.log((c.H+.5)/(c.I-c.S+.5))
 c['parte_resto']=np.log((c.L+.5)/(c.I-c.S+.5))
 assert np.allclose(c.porcion,c.parte_alta-c.parte_resto)
 return c
def sources():
 d={}
 for file,label in [('rna_final','ARN'),('atac_orden','ATAC')]:
  u=pd.read_parquet(OLD/(file+'.parquet'),columns=['sub','sup','id','multi','ok'])
  v=u.loc[u.ok&~u.multi&u['sub'].isin(INH+EXC)].copy()
  d[label]=derived(group(v))
  if label=='ARN':d['Multi']=derived(group(u.loc[u.ok&u.multi&u['sub'].isin(INH+EXC)]))
 return d
def imaging():
 a=tab('areas_exactas',A/'res').groupby(['id','layer']).area.sum()
 v=pd.read_parquet(OLD/'merfish.parquet',columns=['id','layer','good','Subclass','Supertype','conf']).rename(columns={'Subclass':'sub','Supertype':'sup'})
 v=v.loc[v.good&v['sub'].isin(INH+EXC)].copy()
 v['layer']=v.layer.astype(str)
 cr=group(v)
 q=v.groupby('id').conf.median()
 detail=pd.concat([group(v.loc[v.layer.eq(l)]).assign(layer=l) for l in LAYERS]).reset_index().set_index(['id','layer'])
 x=detail.reindex(a.index).fillna(0)
 assert x.S.sum()==cr.loc[x.index.get_level_values(0).unique(),'S'].sum()
 w=a.groupby(level=1).sum()/a.sum()
 y=x[['H','L','S','I','E']].div(a,axis=0)*1.e6
 std=y.mul(w,axis=0,level=1).groupby(level=0).sum()
 z=derived(cr)
 for col in ['H','L','S','I','E']:
  z['dens_'+col]=np.log(std[col]+.5)
 z['dens_HL']=z.dens_H-z.dens_L
 z['conf']=q
 return z,x,w
def evaluate(d,name,cut=50):
 out=[]
 z=clin().join(d,how='inner')
 z=z.loc[z.S.ge(cut)]
 if len(z)<12:return out
 layer=['capa0','capa1','capa2']
 for x in ssnames+(['dens_H','dens_L','dens_S','dens_HL'] if name=='MERFISH' else []):
  for target in ['NeuN_MTG','memoria','AT8_MTG','inferior','casi']:
   if target in ('memoria','casi'):
    u=z.loc[z.con_mri];ad=ANAT
   elif target=='inferior':
    u=z.loc[z.inferior.notna()];ad=CORT
   else:
    u=z;ad=CLIN_N
   modes={'base':ad,'capas':ad+layer,'sst':ad+['sst'],'lesiones':ad+COP_SEA,'tau':ad+['AT8_MTG','placas_MTG']}
   if target in ['memoria','casi']:modes.update(clinica=BASE_SEA,completo=ad+['sst']+layer)
   if name=='MERFISH':modes['calidad']=ad+['conf']
   for key,adj in modes.items():
    if x in adj or target in adj:continue
    if key!='base' and x not in ['porcion','dens_HL','sst']:continue
    f=u[[x,target]+adj].dropna()
    if len(f)<len(adj)+9 or f.std().min()<1.e-7:continue
    r=prueba(f,x,target,adj,N=19999 if x=='porcion' and key=='base' and name in ['ARN','ATAC'] and cut==50 and target in ['NeuN_MTG','memoria'] else 0)
    out.append(dict(fuente=name,minimo=cut,senal=x,resultado=target,ajuste=key,**r))
 return out
def go():
 a=sources();z,x,w=imaging();a['MERFISH']=z
 statsrows=[];cover=[];pair=[]
 for name,d in a.items():
  statsrows+=evaluate(d,name,50);statsrows+=evaluate(d,name,15)
  cover.append(dict(fuente=name,n=len(d),n50=d.S.ge(50).sum(),n15=d.S.ge(15).sum(),S=d.S.sum(),H=d.H.sum(),L=d.L.sum()))
 for i,(name,f) in enumerate(a.items()):
  for key in list(a.keys())[i+1:]:
   g=a[key];common=f.index[f.S>=50].intersection(g.index[g.S>=50])
   for label in ssnames:
    pair.append(dict(fuente=name,con=key,senal=label,n=len(common),rho=f.loc[common,label].corr(g.loc[common,label],method='spearman'),r=f.loc[common,label].corr(g.loc[common,label])))
 save(pair,'perfil_concordancia');save(cover,'perfil_cobertura')
 op=x.groupby('layer').sum().reindex(LAYERS)
 op['fraccion_H']=op.H/op.S;op['total_H']=op.H/op.H.sum();op['total_L']=op.L/op.L.sum()
 op['peso']=w
 save(op.reset_index(),'perfil_capas')
 out=pd.DataFrame(statsrows);out['q_global']=bh(out.p)
 save(out,'perfil_tejido')
 s=out[(out.senal=='porcion')&(out.ajuste=='base')&out.fuente.isin(['ARN','ATAC'])&(out.minimo==50)&out.resultado.isin(['NeuN_MTG','memoria'])].copy()
 assert len(s)==4
 s['holm']=holm(s.p);s['holm_perm']=holm(s.p_perm)
 save(s,'perfil_primario')
 print(report(s,'fuente resultado n r p holm holm_perm mejora'))
 print(report(op.reset_index(),'layer H L fraccion_H peso'))
if __name__=='__main__':go()
