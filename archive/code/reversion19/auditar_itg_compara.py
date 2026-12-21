from nptxr_datos import *
from vgf_pesos import indep_samples
def compare():
 d=tab('itg_reproduccion').set_index(['estudio','medida']).estimacion
 assert d.index.is_unique and len(d)==292
 tested=[]
 def check(a,b,v):
  u=d[a,b]
  assert np.isclose(u,v,rtol=3e-9,atol=1.e-13),(a,b,u,v)
  tested.append(dict(serie=a,nombre=b,primera=v,independiente=u,desviacion=abs(u-v)))
 m=tab('npx_censo').query("prueba=='por_persona_log' and cobertura==.8").iloc[0]
 check('Proteoma','Universo',m.m);check('Proteoma','Superan Bonferroni',m.bonf)
 for gene in PRIMARY:
  t=tab('npx_limites').query("modelo=='por_persona_log' and cobertura==.8 and gen==@gene").iloc[0]
  for tag,k in [('puesto','orden'),('p interseccion bilateral','p_dos'),('Bonferroni','bonf_dos')]:check('Proteoma',gene+' '+tag,t[k])
 w=tab('vgf_ancla');f=tab('vgf_pesos')
 for src,frame,uu,v,h in sources_npt():
  if src=='2022':continue
  for ct,g,a,b,med in indep_samples(src,frame,uu,v):
   label=src+' '+ct.replace('_',' / ')
   for gene in PRIMARY:
    add=lambda tag,val:check(label,gene+' '+tag,val)
    add('n casos',g.sum());add('n comparadores',len(g)-g.sum())
    t=pd.DataFrame({'a':a[gene],'b':b[gene]})
    for nm,flag in [('A',g),('B',~g)]:
     delta=(t.a-t.b)[flag]
     if not delta.any():continue
     add(nm+' mas en placa',delta.gt(0).sum())
     add(nm+' diferencia local %',100*np.expm1(np.log(2)*delta.mean()))
    x=t[g].max(axis=1).to_numpy();y=t[~g].min(axis=1).to_numpy()
    add('limite geometrico %',100*np.expm1(np.log(2)*(x.mean()-y.mean())))
    add('limite aritmetico %',100*(np.mean(np.exp2(x))/np.mean(np.exp2(y))-1))
    add('probabilidad orden pares',np.mean([sum(y>u)/len(y) for u in x]))
    s0=x.var(ddof=1)/len(x);s1=y.var(ddof=1)/len(y)
    df=(s0+s1)**2/(s0**2/(len(x)-1)+s1**2/(len(y)-1))
    add('p Welch log extremos',2*stats.t.sf(abs(x.mean()-y.mean())/np.sqrt(s0+s1),df))
    big=np.sum(x[:,None]>y)
    ex=len(x)*len(y)/2
    add('p Mann Whitney extremos',2*stats.norm.sf((abs(big-ex)-.5)/np.sqrt(len(x)*len(y)*(len(t)+1)/12)))
   for short,panel in [('G3','graninas'),('G5','amplio')]:
    add=lambda tag,val:check(label,short+' '+tag,val)
    p=w.query("senal=='VGF' and contraste==@ct and panel==@panel")
    rec=f.query("senal=='VGF' and contraste==@ct and panel==@panel").iloc[0]
    add('n casos',rec.n1);add('n comparadores',rec.n0)
    add('orden cualquier referencia',rec.prob)
    for k,j in [('geometrico','geometrica'),('aritmetico','aritmetica')]:
     s=p[p.media.eq(j)]
     add('vertice '+k+' %',s.maximo.mean());add('limite '+k+' %',s.cota.min())
    for z in p[p.media.eq('geometrica')].itertuples():add('vertice '+z.ancla+' %',z.de_vertice)
 q=pd.DataFrame(tested)
 assert len(q)==len(d) and not q.duplicated(['serie','nombre']).any()
 print(len(q),q.desviacion.max())
 save(q,'itg_reproduccion_validada')
if __name__=='__main__':compare()
