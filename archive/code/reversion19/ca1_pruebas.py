from ca1_mapas import *
from base import tab
def pre():
 z=[('inicial',{}),('medio_giro',dict(offset=1/16)),('giro_cuarto',dict(offset=1/32)),('16',dict(nsec=16)),('4',dict(nsec=4)),('32',dict(nsec=32)),('sin_compensar',dict(mode='none')),('fina',dict(mode='fine')),('radio',dict(mode='rad')),('rumbo',dict(mode='path')),('angulo_cabeza',dict(mode='head')),('cuerpo',dict(mode='body')),('tiempo',dict(mode='time')),('distancia_rumbo',dict(mode='radpath')),('distancia_cabeza',dict(mode='radhead')),('distancia_cuerpo',dict(mode='radbody')),('calidad',dict(include='calidad')),('limites',dict(include='bounds')),('sin_centro',dict(include='outside')),('marcha',dict(include='walk')),('rapido',dict(include='run')),('sin_atenuar',dict(sm=0)),('atenua12',dict(sm=12))]
 return z
def medianrate(a,b):
 y=stats.spearmanr(a,b).statistic
 return y
def basic():
 d=tabla();agg=[];sens=[];audit=[]
 for animal,td in d.groupby('raton'):
  row=mkbase(td.iloc[0]);a=triplet(td)
  names=pre()
  for name,kwa in names:
   ms=[make(v,**kwa) for v in a]
   x,n=zip(*(coord(m) for m in ms))
   s=combine(x)
   agg.append(row|dict(modo=name,menor_dur=min(m['duration'] for m in ms),**s))
  ms=[make(v) for v in a]
  z=np.stack([coord(m)[1]/(m['duration']/60) for m in ms])
  a1,a2,a3=z
  for i,j in [(0,1),(1,2),(0,2)]:
   audit.append(row|dict(par=10*(i+1)+(j+1),rho=medianrate(z[i],z[j]),pct_cero=100*np.mean((z[i]==0)&(z[j]==0)),logcorr=stats.pearsonr(np.log1p(z[i]),np.log1p(z[j])).statistic))
  for modo,t in [('todas',np.ones(len(a1),bool)),('min10',(z.min(0)>=1)),('muchos',(z.mean(0)>=3)),('estables',z.min(0)>=z.max(0)*.5),('mismo_snr',a[0]['snr']>np.nanmedian(a[0]['snr'])),('comunes',(z.min(0)>0))]:
   if t.sum()<2:continue
   x=[coord(m)[0][t] for m in ms]
   sens.append(row|dict(modo=modo,n=int(t.sum()),**combine(x)))
  for name,ms0 in [('no_seleccion',[make(v) for v in triplet(td,'all')])]:
   x=[coord(m)[0] for m in ms0]
   sens.append(row|dict(modo=name,n=len(x[0]),**combine(x)))
 save(agg,'ca1_variantes');save(sens,'ca1_filtro');save(audit,'ca1_tasas')
 ans=[]
 for clase,c in [('variantes',agg),('filtros',sens)]:
  for modo,e in pd.DataFrame(c).groupby('modo'):
   for valor in ('s13','ret'):
    ans.extend(dict(modo=modo,clase=clase,**t) for t in contrast(e,valor))
 save(ans,'ca1_varcontraste')
def grupos():
 d=tab('ca1_raton');ans=[];sel=[]
 for name,w in [('todos',d),('cinco_sectores',d.query("nsectores_min>=5")),('radio35',d.query("rad_p95_min>=35")),('efectivos',d.query("nsectores_ef_min>=3")),('suficientes',d.query("cel>=50")),('primera_fecha',d.query("dia==310"))]:
  for key in ['s13','ret','s12','s23']:
   sel.extend(dict(modo=name,**t) for t in contrast(w,key))
 for key in ['s13','ret','s12','s23']:
  for sub in [[],['dia'],['hora'],['edad'],['fem'],['cel'],['nsectores_ef_min'],['velocidad1','velocidad2','velocidad3'],['explora1','explora2','explora3'],['potencia1','potencia2','potencia3'],['media_ev1','media_ev2','media_ev3'],['nsectores_ef1','nsectores_ef2','nsectores_ef3'],['dia','fem','cel','hora'],['dia','fem','edad','cel','hora','nsectores_ef_min']]:
   cols=['ad','mk']+sub
   r=regress(d,'am',key,cols)
   ans.append(dict(valor=key,ajuste=','.join(sub) if sub else 'solo',**r))
 save(sel,'ca1_inclusion');save(ans,'ca1_ajustes')
if __name__=='__main__':basic();grupos()
