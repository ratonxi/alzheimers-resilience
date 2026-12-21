"""Factorial contrasts for passive and newly generated state in paired synthetic histories."""
from r73_pasivo import read,metrics,stats0,Path,np,pd,sys,layout,data,samples
def exact(v):
 # All binary scores are integer multiples of 1/2, averages and balanced interactions multiples of 1/8.
 y=np.asarray(v)*8
 assert np.array_equal(y,np.rint(y))
 end=abs(int(y.sum()))
 if end==0:return 1.
 p=np.ones(1)
 for w in abs(y.astype(int)):
  if w>0:p=(np.pad(p,(w*2,0))+np.pad(p,(0,w*2)))*.5
 return p[np.abs(np.arange(len(p))-(len(p)//2))>=end].sum()
def h12(p):
 a=np.asarray(p);o=np.argsort(a);return np.minimum(1,np.maximum.accumulate(a[o]*(12-np.arange(len(a))))[np.argsort(o)])
def run(folder,out):
 audit=[];measured=[];effects=[];partial=[];details=[];changes=[];trials=[]
 conditions=['reconstruida','pasiva','nueva','suma']
 for seed in [82000,83000]:
  counts=np.zeros((64,2),dtype=int)
  for dt in [300,600,1200,1800,3600]:
   events=read(folder,seed,dt)
   counts+=events['recuento'][:,:2].sum(1).astype(int)
   if dt not in [600,1800,3600]:continue
   tag0=dict(semilla=seed,adicional_ms=dt)
   sol=data(folder,seed,dt,'suelo')
   prepared={}
   for t in conditions:
    d=data(folder,seed,dt,t)
    if d is None:continue
    if t=='reconstruida':
     v=sol.drop(columns='condicion')
     pd.testing.assert_frame_equal(v,d.drop(columns='condicion'),check_exact=True)
     audit.append(dict(**tag0,comparaciones=v.size))
    for k,z in d.groupby('ventana'):
     p,c=metrics(z)
     measured.append(dict(**tag0,ventana=k,varia=t,**stats0(p)))
     details.append(dict(**tag0,ventana=k,varia=t,**c))
     if k!='lectura_tarde':continue
     x=z.sort_values(['red','serie']);s=samples(x);assert np.array_equal(s.mean(1),p.acierto)
     prepared[t]=(p,s)
     for mode,mask in [('sin_impulso',counts==0),('con_impulso',counts>0),('dos_sin',np.tile((counts.sum(1)==0)[:,None],(1,2))),('dos_con',np.tile((counts.min(1)>0)[:,None],(1,2)))]:
      n=mask.sum()
      if n==0:continue
      by=mask.any(1);m=((s*mask).sum(1)/np.maximum(mask.sum(1),1))[by]
      trials.append(dict(**tag0,varia=t,seleccion=mode,redes=by.sum(),ensayos=n,acierto=s[mask].mean(),media_red=m.mean(),acertadas=(s[mask]==1).sum(),empatadas=(s[mask]==.5).sum()))
   if len(prepared)!=4:continue
   (a,b,c,d)=[prepared[t][0]for t in conditions]
   for tag,df in [('pasiva',.5*((b-a)+(d-c))),('nueva',.5*((c-a)+(d-b))),('interaccion',d-b-c+a),
        ('pasiva_unica',b-a),('nueva_unica',c-a),('intercambio_total',d-a),('diferencia',b-c)]:
    effects.append(dict(**tag0,variable=tag,**stats0(df),p=exact(df.acierto)))
   for t,(scores,guess)in prepared.items():
    orig=prepared[conditions[0]][1]
    changes.append(dict(**tag0,varia=t,cambio=np.sum(guess!=orig),inversion=np.sum(np.abs(guess-orig)==1),
     pierde=np.sum(guess<orig),gana=np.sum(guess>orig),acierto=guess.mean(),original=orig.mean()))
 tab=pd.DataFrame(effects)
 if len(tab):
  ok=tab.variable.isin(conditions[1:3])
  assert sum(ok)<=12
  tab.loc[ok,'holm12']=h12(tab.loc[ok,'p'])
 for name,q in [('validar',audit),('mediciones',measured),('detalle',details),('efectos',tab),('cambios',changes),('subgrupos',trials)]:
  if len(q):
   p=out/f'r73_dividir_{name}.tsv';u=p.with_suffix('.nuevo.tsv');pd.DataFrame(q).to_csv(u,sep='\t',index=False,lineterminator='\n');u.replace(p)
 if len(tab):
  print(tab.query("variable in ('pasiva','nueva','interaccion')")[['semilla','adicional_ms','variable','acierto','li_acierto','ls_acierto','p','holm12']].round(6).to_string(index=False),flush=True)
 if measured:print(pd.DataFrame(measured).query("ventana=='lectura_tarde'")[['semilla','adicional_ms','varia','acierto','silencio','tasa']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
