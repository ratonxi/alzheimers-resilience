from par_validar import *
from vgf_funcion import car,car_models,check_lot,csc
def arrays(j):
 d,_,bb,_,meta,x=car.chicago(j)
 x=pd.DataFrame(x)
 h=titles()
 assign={};log=[]
 for ac,gene in h.items():
  precise=meta.UniprotAccession.eq(ac)
  fallback=meta.GeneName.eq(gene)
  ix=meta.index[precise] if precise.any() else meta.index[fallback]
  valid=len(ix)==1
  log.append(dict(tabla=j,gen=gene,buscado=ac,exacto=precise.sum(),por_gen=fallback.sum(),seleccion=meta.loc[ix[0],'UniprotAccession'] if valid else '',medible=int(valid)))
  if valid:assign[ac]=x.loc[:,ix[0]]
 raw=pd.DataFrame(assign)
 a,l=__import__('paneles_libres').select_fields(x,meta.GeneName,meta.UniprotAccession)
 d['PRE']=a[REFC['PRE']].mean(axis=1)
 for v in ['NRN1','VGF','NPTXR','flip']:
  if v in a:d[v]=a[v]
 if SC in raw:d['vg_SC']=d.VGF-raw[SC]
 return d,bb,raw,log
def main():
 rows=[];log=[]
 h=titles();keys=chosen()
 for j in [3,5]:
  d,bb,x,l=arrays(j);log+=l
  for a,b in keys:
   if a not in x or (b and b not in x):continue
   name=sig(a,b,h)
   d[name]=x[a]-(x[b] if b else 0)
   for grp,u in [('alta',d[d.alta].copy()),('baja',d[~d.alta].copy()),('todos',d.copy())]:
    base=car.adjust(u,bb)
    configs={'base':base,'otras':base+car.COPS,'pre':base+['PRE'],'nr':base+['PRE','NRN1'],'total':base+['PRE','NRN1']+car.COPS,
      'lotes_fuera':car.BASE,'sin_lesion':[c for c in base if c!='lesion']}
    if 'vg_SC' in d:configs['con_vg']=base+['PRE','NRN1','vg_SC']
    for label,adj in configs.items():
     if label=='con_vg' and (a,b)==(VG,SC):continue
     if grp!='alta' and label not in ['base','otras']:continue
     if (a,b) not in reserve() and label not in ['base','otras','nr']:continue
     if name in adj or (name=='VGF/SCG2' and 'vg_SC' in adj):continue
     f,cc,n0=car_models.clean_design(u,name,'cog',adj)
     v=regress(f,name,'cog',cc)
     main=int(j==3 and grp=='alta' and (a,b) in reserve() and label in ['base','otras'])
     if grp=='alta' and (a,b) in reserve():
      v.update(check_lot(f,name,'cog',cc))
      if main:v['p_permutar']=csc.blocked(f,name,'cog',cc,49999,2812345)
     rows.append(dict(tabla=j,par=name,izq=a,der=b,muestra=grp,ajuste=label,principal=main,n0=n0,**v))
  print(j,[sig(a,b,h) for a,b in reserve() if a in x and (not b or b in x)],flush=True)
 g=pd.DataFrame(rows);t=g[g.principal.eq(1)].copy()
 assert 0<len(t)<=12
 for name in ['p','p_permutar']:t['holm_'+name]=holm(t[name].to_list()+[1.]*(12-len(t)))[:len(t)]
 save(g,'par_angular');save(t,'par_angular_principal');save(log,'par_angular_mapa')
 print(report(t,'par ajuste n r p p_permutar holm_p mejora mejora_entre_lotes',4))
if __name__=='__main__':main()
