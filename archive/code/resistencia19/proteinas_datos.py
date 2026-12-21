from construir import *
def main():
 d={}
 for name,key in [('adj','sinaptica_ajustes'),('missing','sinaptica_ausentes'),('union','sinaptica_union'),('lim','sinaptica_limites'),('predict','sinaptica_pred'),('retrain','sinaptica_pred_boot'),('agree','trayectoria_patron'),('transfer','trayectoria_score')]:
  d[name]=records(res(key))
 d['picks']=records(res('sinaptica_pred_panel').query("GeneName in ['NRN1','VGF','NPTX2'] or puesto<=4"),'GeneName UniprotAccession fuente muestra n mejora puesto p p_max p95_max')
 d['pair']=records(res('pareja_pred'))
 d['omit']=records(res('sinaptica_influencia'))
 d['sea']=records(res('pareja_seattle').query("(resultado=='VGF' and muestra=='atlas') or resultado in ['memoria','casi']"),'region tipo resultado senal ajuste n r p_hc3 q_por_respuesta')
 d['mem']=records(res('memoria_pred'))
 panel=res('sinaptica_panel').dropna(subset=['GeneName']).copy()
 extra=res('sinaptica_pred_panel').dropna(subset=['ProteinID'])
 joint=res('trayectoria_cruce')
 panel=panel.merge(extra[['ProteinID','fuente','muestra','mejora','p_max','puesto']].rename(columns={'puesto':'puesto_cv'}),on=['ProteinID','fuente','muestra'],how='left',validate='one_to_one')
 panel=panel.merge(joint[['UniprotAccession','fuente','muestra','q_dos','q_tres','gen']].rename(columns={'gen':'GeneName'}),on=['GeneName','UniprotAccession','fuente','muestra'],how='left',validate='many_to_one')
 panel=panel.rename(columns={'GeneName':'gen','UniprotAccession':'uni'})
 a=res('trayectoria_externa')
 book=[]
 for name,num in [('basico',4),('lesiones',7)]:
  z=res('trayectoria_origen_'+str(num))
  z=z.merge(a[a.ajuste==name][['proteina','beta_meta','p_meta','q_pub_meta','q_bh','puesto_meta','mismo_signo']],on='proteina',how='left',validate='one_to_one')
  z['ajuste']=name;book.append(z)
 b=pd.concat(book,ignore_index=True);b['uni']=b.proteina.str.split('|',regex=False).str[-1]
 table={};ids={}
 def add(t,key,keep):
  cols=keep.split()
  for name,sub in t.groupby('gen',sort=True):
   if not re.fullmatch('[a-zA-Z0-9._-]+',str(name)) or str(name).isdigit() or name=='NA':continue
   ids.setdefault(name,{}).setdefault(key,[]).extend(sub[cols].values.tolist())
  table[key]=cols
 add(panel,'c','uni fuente muestra n beta r p q puesto mejora puesto_cv p_max q_dos q_tres')
 add(b,'w','uni ajuste n_Banner beta_Banner p_Banner q_pub_Banner puesto_Banner n_BLSA beta_BLSA p_BLSA q_pub_BLSA puesto_BLSA beta_meta p_meta q_pub_meta puesto_meta q_bh mismo_signo')
 # Redondear solo al escribir el resumen para la web. Las tablas completas guardan más precisión.
 if 'SST' not in ids and (res('sinaptica_cobertura').variable=='SST').any():ids['SST']={}
 d['cols']=table
 d['index']=[{'gen':g,**items} for g,items in sorted(ids.items())]
 def simplify(x):
  if isinstance(x,list):return [simplify(v) for v in x]
  if isinstance(x,dict):return {k:simplify(v) for k,v in x.items()}
  if pd.isna(x):return None
  if isinstance(x,(float,np.floating)):return float('%.7g'%x)
  if isinstance(x,np.generic):return x.item()
  return x
 d['index']=simplify(d['index'])
 return d
if __name__=='__main__':
 v=main();print(len(v['index']),len(js(v)))
