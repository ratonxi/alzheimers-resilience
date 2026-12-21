from estadistica import *
def result(name):return pd.read_csv(out/(name+'.csv'),encoding='utf-8-sig',decimal=',',sep=';')
base=['edad','mujer','estudios','intervalo','mem2','amiloide','hip','fd','frecuencia']
def sample():
 a=read('visitas').merge(result('tarea'),on='id',validate='1:1')
 a['cambio']=a.mem3-a.mem2
 a['producto']=(a.auc-.50)*(a.amiloide-1.10)
 a['completa']=(a.mem3.notna()&a.mem2.notna()&a.intervalo.notna()).astype(int)
 a['grupo']=((a.completa==1)&(a.calidad==1)).astype(int)
 return a
def longitudinal():
 a=sample();d=a[a.grupo==1].copy();t=d[d.tau.notna()]
 rng=np.random.default_rng(413210)
 print('tamaños y seguimiento',len(a),a.completa.sum(),len(d),len(t),d.intervalo.median(),d.intervalo.min(),d.intervalo.max(),d.edad.min(),d.edad.max())
 print('tau meses',np.array([t.dtau.min(),t.dtau.median(),t.dtau.max()])*12,'amiloide',d.amiloide.describe().round(3).to_dict())
 models=[(d,'auc',base,'actividad'),(d,'producto',base+['auc'],'interaccion'),(t,'auc',base+['tau'],'tau')]
 rs=[];pt=[]
 for frame,x,c,key in models:
  row,p=score(frame,'mem3',x,c,key,rng)
  rs.append(row);pt.append(p)
 df=pd.DataFrame(rs);df['holm']=adjust(df.p);df['holm_perm']=adjust(df.p_perm)
 write(df,'principales');write(pd.concat(pt),'predicciones')
 print(df[['test','n','r','lo','hi','p','holm','rho','min_r','max_r','ahorro','rmse0','rmse','p_perm','holm_perm']].round(4).to_string(index=False))
 checks=[];obs=[]
 def check(key,frame=d,x='auc',c=base,y='mem3'):
  r,p=score(frame,y,x,c,key)
  checks.append(r);obs.append(p)
 check('edad60',d[d.edad>=60]);check('poco_mov',d[d.fd<.30]);check('ampliada',a[(a.amplia==1)&(a.completa==1)])
 check('tiempo_ab',c=base+['damiloide'])
 check('tiempo_tau',t,c=base+['tau','dtau','damiloide'])
 check('misma_submuestra',t)
 check('velocidad',c=base+['velocidad'])
 check('sin_frecuencia',c=base[:-1])
 check('minimo',c=['edad','mem2','intervalo'])
 check('sin_ajustes',c=[])
 check('cambio_simple',c=[],y='cambio')
 check('no_hip',c=[i for i in base if i!='hip'])
 check('hip_absoluto',c=[i for i in base if i!='hip']+['vol_hip','intracraneal'])
 for alt in ['estricta','limpia','sin_escala','estable','movimiento','orden','auc1','auc2','auc3']:check(alt,x=alt)
 for key in ['pal','nom','his']:check('prueba_'+key,c=[k if k!='mem2' else key+'2' for k in base],y=key+'3')
 for key in ['mem2','amiloide','hip','frecuencia','fd']:check('ref_'+key,x=key,c=[k for k in base if k!=key])
 check('ref_tau',t,x='tau')
 check('alta3',y='frecuencia3')
 check('memoria_inicial',c=[c for c in base if c not in ['mem2','intervalo']],y='mem2')
 check('intervalo_reducido',d[d.damiloide.abs()<=.5])
 check('ajuste_tres',c=[k for k in base if k!='mem2']+['pal2','nom2','his2'])
 check('tau_ec',t,c=base+['tau_ec'])
 for key in ['amiloide','hip','edad','fd','frecuencia','tau']:
  check('corr_'+key,x=key,c=[],y='auc')
 write(pd.DataFrame(checks),'sensibilidad');write(pd.concat(obs),'puntos_secundarios')
 print(pd.DataFrame(checks)[['test','n','r','p','ahorro']].round(3).to_string(index=False))
 both=[]
 for z in [d,t]:
  y=z.mem3.to_numpy()
  cov=base[:-1]+(['tau'] if z is t else [])
  H=matrix(z,cov);F=matrix(z,cov+['frecuencia','auc'])
  both.append(dict(n=len(z),ahorro=100*gain(y,H,F),p_perm=pperm(y,des(z,cov),H,F,rng)))
 write(both,'conjunto')
 # Todas las personas con PET de amiloide V2 o incluidas, para comparar selección.
 aux=read('disponibilidad')
 totals=[]
 for name,t1 in [('PET V2',aux),('Sin lista',aux[aux.lista==0]),('Candidatos',a),('No cumplen calidad',a[a.calidad==0]),('Pasan calidad',a[a.calidad==1]),('Análisis longitudinal',d),('Con tau',t)]:
  totals.append(dict(grupo=name,n=len(t1),mujeres=t1.mujer.sum(),edad_media=t1.edad.mean(),edad_min=t1.edad.min(),edad_max=t1.edad.max(),memoria=t1.mem2.mean(),amiloide=t1.amiloide.mean(),hip=t1.hip.mean(),mmse=t1.mmse2.mean(),n_tau=t1.tau.count(),tau=t1.tau.mean()))
 write(totals,'seleccion')
 write(a,'personas')
if __name__=='__main__':longitudinal()
