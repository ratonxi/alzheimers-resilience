from ca1_precision import *
from scipy.stats import rankdata
def wide(est,t):
 a=t.pivot(index=['raton','ad','mk'],columns='lectura',values='grados').reset_index()
 a['delta']=a.actual-a.comun
 a['via']=a.actual-a.antiguo
 a['tabla']=est
 return a
def bygroup(d):
 a=d.assign(am=d.ad*d.mk).copy()
 for y in ['actual','antiguo','comun','delta','via']:
  for covar in [[],['lcel'],['previa'],['previa','lcel'],['previa','lcel','fem','edad'],['velocidad1','velocidad3'],['huella_snr1','lcel'],['dia','hora','fem','edad'],['nsectores_ef3','velocidad3','lcel']]:
   for main,key in [('expuesto','mk'),('genotipo','ad'),('inter','am')]:
    use={'expuesto':['ad'],'genotipo':['mk'],'inter':['ad','mk']}[main]+covar
    r=regress(a,key,y,use)
    yield dict(contraste=main,metrica=y,ajuste=','.join(covar) or 'base',**r)
def main():
 d=tab('ca1_raton');d['lcel']=np.log(d.cel)
 m=tab('ca1_precision').query("modo=='inicial'")
 e=tab('ca1_equilibra')
 p=wide('todas',m.query('par==13'))
 q=wide('24',e.query('k==24'))
 b=wide('base',m.query('par==31'))[['raton','actual']].rename(columns={'actual':'previa'})
 aux=d.merge(b,on='raton')
 rows=[];test=[]
 for x in [p,q]:
  x=x.merge(aux,on=['raton','ad','mk'],validate='one_to_one')
  rows.extend(dict(tabla=x.tabla.iloc[0],**k) for k in bygroup(x))
  for how,h in [('todos',x),('5xFAD',x[x.ad==1]),('WT',x[x.ad==0]),('vehiculo',x[x.mk==0]),('MK',x[x.mk==1]),('exploran',x[x.nsectores_min>=5])]:
   for key in ['actual','antiguo','comun','delta','via']:
    test.append(dict(tabla=x.tabla.iloc[0],medida=key,grupo=how,**prueba(h[key])))
 r=pd.DataFrame(rows);r['holm']=holm(r.p)
 save(r,'ca1_precision_grupo');save(test,'ca1_precision_sub')
 print(r.query("metrica=='actual' and contraste=='expuesto' and ajuste in ['base','previa,lcel','huella_snr1,lcel']").round(4)[['tabla','ajuste','b','li','ls','p','holm']].to_string(index=False))
if __name__=='__main__':main()
