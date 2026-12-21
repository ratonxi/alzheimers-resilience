from paas_datos import *
import snap_clinica as csc
def check_lot(f,x,y,cc):
 X=f[cc+[x]].to_numpy(dtype=float)
 W=np.c_[np.ones(len(X)),X];Y=f[y].to_numpy(dtype=float)
 out=[];errors=[];baseline=[]
 for k in f.lote.unique():
  ok=(f.lote!=k).to_numpy()
  h=np.linalg.pinv(W[ok])@Y[ok]
  out.append(h[-1])
  # Lote dummy for a held-out, never observed batch cannot be estimated. Prediction excludes all dummies.
  keep=[j+1 for j,t in enumerate(cc) if not t.startswith('lote_')]
  B=W[:,[0]+keep]
  Z=np.column_stack([B,W[:,-1]])
  def predict(m):
   return Y[~ok]-m[~ok]@np.linalg.pinv(m[ok])@Y[ok]
  baseline.extend(predict(B));errors.extend(predict(Z))
 a=np.asarray(out)
 se=np.sqrt(((a-a.mean())**2).sum()*(len(a)-1)/len(a))
 return dict(lotes=len(a),lote_se=se,lote_menos=a.min(),lote_mas=a.max(),lote_positivos=(a>0).sum(),
     mejora_entre_lotes=100*(1-np.linalg.norm(errors)/np.linalg.norm(baseline)))
def main():
 rows=[];wc=[];cv=[];pair=[];panels_used=[]
 for num in [3,5]:
  d,bb,x,log,gr=carlyle(num)
  z,v,q=add_scores(d,x,'S'+str(num));cv+=v;wc+=q
  panels_used.extend(dict(num=num,**r) for r in gr)
  test=['directo','fondo','cero','suave','inespecifico','raton','lamp','neun','conservado','con_lamp','sin_lamp','endosoma','directo_z','fondo_z','raton_z']
  others=['R_flip','flip','nr_flip','razon_flip','TMEM30A','ATP8A1','NRN1','R_PRE','PRE','liberacion','R_liberacion','PLD3','ATG9A','NPTX2','VGF','R_seis','R_alto_resta','R_bajo_resta','R_alto_ajusta','R_bajo_ajusta','R_alto_tejido','R_bajo_tejido']
  for group,u in [('alta',z[z.alta].copy()),('baja',z[~z.alta].copy()),('todos',z.copy())]:
   base=car.adjust(u,bb)
   model={'base':base,'panel':base+['PRE'],'nr':base+['NRN1'],'ambas':base+['PRE','NRN1'],
     'otras':base+car.COPS,'otras_panel':base+car.COPS+['PRE','NRN1'],'sin_lote':car.BASE,
     'sin_lote_dos':car.BASE+['PRE','NRN1'],'grupo':car.adjust(u,bb,'grupo'),'triple':base+['PRE','NRN1','flip']}
   for name in test+others:
    if name not in u:continue
    for how,cc in model.items():
     if name in cc:continue
     if name in ['R_PRE','R_flip','nr_flip','R_liberacion'] and ((name=='R_PRE' and {'NRN1','PRE'}<=set(cc)) or (name in ['R_flip','nr_flip'] and how=='triple')):continue
     if name.startswith('R_') and name!='R_PRE' and how in ['panel','ambas'] and name[2:] in others:continue
     if group!='alta' and how not in ['base','ambas']:continue
     if name not in ['directo','flip','liberacion','R_PRE','nr_flip','R_flip','NRN1'] and how not in ['base','ambas']:continue
     f,control,n0=car_models.clean_design(u,name,'cog',cc)
     r=regress(f,name,'cog',control)
     main_test=int(num==3 and group=='alta' and name=='directo' and how in ['base','ambas'])
     if group=='alta' and name in ['directo','flip','liberacion','NRN1','nr_flip','R_PRE','R_flip'] and how in ['base','ambas','nr','panel']:
      r.update(check_lot(f,name,'cog',control))
      r['p_permutar']=csc.blocked(f,name,'cog',control,49999 if main_test else 9999,481233)
     rows.append(dict(tabla=num,grupo=group,perfil=name,modelo=how,principal=main_test,n_original=n0,**r))
   for name in ['directo','flip','liberacion','NRN1','nr_flip','R_PRE','R_flip']:
    if name not in u:continue
    for key in ['lesion','pmi','NRN1','flip','PRE','directo','mmse']:
     if key==name or key not in u:continue
     cc=[h for h in base if h!=key]
     t,control,_=car_models.clean_design(u,name,key,cc)
     r=regress(t,name,key,control)
     pair.append(dict(tabla=num,grupo=group,perfil=name,objetivo=key,**r))
  print('S',num,'OK',flush=True)
 a=pd.DataFrame(rows);t=a[a.principal==1].copy()
 assert len(t)==2
 t['holm']=holm(t.p);t['holm_mc']=holm(t.p_permutar)
 for n,g in [('angular',a),('principal',t),('parejas',pair),('cobertura',cv),('pesos',wc),('panel',panels_used)]:save(g,'paas_'+n)
 print(report(t,'tabla grupo perfil modelo n r b p p_permutar holm mejora mejora_entre_lotes',4))
 print(report(a.query("tabla==3 and grupo=='alta' and modelo=='base' and perfil in ['directo','fondo','cero','suave','raton','neun','nr_flip','R_PRE','R_flip','flip','liberacion','R_liberacion','NRN1','VGF','NPTX2']"),'perfil r p mejora mejora_entre_lotes',4))
if __name__=='__main__':main()
