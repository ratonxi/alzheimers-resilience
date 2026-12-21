from razon_composicion import *
def cloth(k):
 d,t,src=raw(k);u,_=signals(t)
 g=d.join(u)
 classes=covariates(k,src,u)
 methods={x:classes[x] for x in ['local','previo','todo']}
 return g,methods
def main():
 rows=[];terms=[];cross=[];log=[]
 data={k:cloth(k) for k in FR+CHI}
 for k,(g,methods) in data.items():
  for tag,base in methods.items():
   pairs0=[p for p in TARGET_NAMES if p in g and not (tag=='previo' and ('VGF' in p or 'SCG2' in p or 'NRN1' in p))]
   raw0={'base':nested(g,base)}
   for p in pairs0:
    x,y=['v_'+z for z in p.split('/')]
    for name,add in [(p,[p]),(x,[x]),(y,[y]),(x+'+'+y,[x,y])]:
     if name not in raw0:raw0[name]=nested(g,base+add)
    for before,after,comp in [('base',p,'adicion'),(x,p,'frente_numerador'),(y,p,'frente_denominador'),(p,x+'+'+y,'separados')]:
     e,w,ee,ww,_=raw0[before];u,v,uu,vv,beta=raw0[after]
     for metric,arr,nwin in [('error',100*(1-u/e),np.sum(uu<ee-1.e-10)),('orden',100*(v-w),np.sum(vv>ww+1.e-10))]:
      terms.append(dict(area=k,ajuste=tag,senal=p,prueba=comp,inicial=before,final=after,criterio=metric,n=len(g),lotes=len(ee),lotes_mejor=nwin,**jk(arr)))
   for name,(e,w,ee,ww,beta) in raw0.items():
    rows.append(dict(area=k,ajuste=tag,senal=name,n=len(g),lotes=len(ee),error=e[0],orden=w[0],positivo=(beta[:,-1]>0.).sum(),coeficiente=beta[:,-1].mean()))
   if k not in FR:continue
   other=FR[1-FR.index(k)]
   val,control=data[other]
   assert control[tag]==base
   e,w,n,bw=between(g,val,base)
   for p in pairs0:
    if p not in val:continue
    for how,add in [('par',[p]),('separados',['v_'+z for z in p.split('/')])]:
     r,v,a,h=between(g,val,base+add)
     assert n==a
     cross.append(dict(origen=k,destino=other,ajuste=tag,senal=p,prueba=how,n1=len(g),n2=len(val),lotes=n,error_0=e,error_1=r,mejora=100*(1-r/e),orden_0=w,orden_1=v,ganancia_orden=100*(v-w),lotes_mas=np.sum(np.array(h)>np.array(bw))))
  print(k,len(terms),flush=True)
 a=pd.DataFrame(rows);b=pd.DataFrame(terms);m=pd.DataFrame(cross)
 b['holm_total']=holm(b.p.fillna(1))
 for name,s in b.groupby(['ajuste','criterio','prueba']):
  u=s[s.senal.isin(FOCUS)]
  assert len(u)<=28
  b.loc[u.index,'holm7']=holm(list(u.p.fillna(1))+[1.]*(28-len(u)))[:len(u)]
 save(a,'razon_omite');save(b,'razon_omite_gana');save(m,'razon_transporte')
 p=b.query("ajuste=='previo' and criterio=='error' and prueba=='adicion' and area in @FR")
 print(report(p.nlargest(6,'efecto'),'area senal efecto li ls p holm_total',5))
 print(report(m.query("ajuste=='previo' and prueba=='par'").nlargest(6,'mejora'),'origen destino senal mejora ganancia_orden',5))
if __name__=='__main__':main()
