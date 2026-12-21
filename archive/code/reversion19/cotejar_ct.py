from auditar_ct_modelos import *
from ct_perfiles import profiles,nested,report_individual
import ct_primero
from ct_exacto import calc

def compare(folder,name):
 t=pd.read_csv(folder/name,sep='\t')
 r=pd.read_csv(ROOT/'resultados'/name,sep='\t')
 pd.testing.assert_frame_equal(t,r,rtol=3.e-8,atol=2.e-10,check_dtype=False)
 return int(t.size)
def checktwo(t,folder):
 v=pd.read_csv(folder/'ct_distancia.tsv',sep='\t')
 v['panel']=v.panel.replace({'codifica':'proteinas'})
 v['escala']=v.modo.replace({'centrada':'centro','nivel':'cruda','recorte':'q01'})
 v['referencia']=v.par
 u=t[t.analisis.eq('cruzada')].merge(v,on=['panel','eps','referencia','escala'],validate='one_to_one')
 assert len(u)==216 and (u.n==u.genes).all()
 def test(x,y):
  np.testing.assert_allclose(x,y,rtol=1.e-7,atol=1.e-10,equal_nan=True)
 for x,y in [('base','inicial'),('ambos','final'),('cambio','delta'),('proy_inter','producto'),('r_inter','corr')]:
  test(u[x],u[y])
 s=u[u.delta_0.notna()]
 test(s.solo_uno-s.base,s.delta_0)
 test(s.r_uno,s.corr_0)
 print(len(u),'escenarios del programa inicial y de la auditoría coinciden.',flush=True)
def main():
 a=argparse.ArgumentParser()
 a.add_argument('--entradas',type=Path,default=ROOT/'originales')
 a.add_argument('--descargar',action='store_true')
 args=a.parse_args()
 controls()
 folder=ROOT/'recalculo'
 folder.mkdir(exist_ok=True,parents=True)
 d=pd.read_csv(ROOT/'resultados/ct_fuentes.tsv',sep='\t')
 assert len(d)==7
 src=get_sources(d,args)
 assert 'Channel!="TUNEL"'in src['R_arn']and 'Vehicle_Media_avg_fpkm > 1'in src['R_arn']
 assert 'RO_type == "more80"'in src['R_raton']
 from ct_exacto import original
 info={r.clave:r._asdict()for r in d.itertuples()}
 calc(*(original(info[k],args.entradas,False) for k in ['raton','R_raton']))
 viability(src['viabilidad'],folder)
 mice(src['raton'],src['cerca'],src['regiones'],folder)
 X=src['ARN']
 report_individual(X,folder)
 profiles(X,pd.read_csv(ROOT/'resultados/ct_vectores.tsv',sep='\t').set_index('gen'),folder)
 nested(X,folder)
 a,x=ct_primero.fpkm(X)
 np.testing.assert_array_equal(x,cube(X))
 ct_primero.grams(a,x)
 t=expression(X,folder)
 checktwo(t,folder)
 files=sorted(p.name for p in (ROOT/'resultados').glob('ct*.tsv') if p.name not in ['ct_fuentes.tsv','ct_vectores.tsv'])
 assert len(files)==17
 n=sum(compare(folder,k)for k in files)
 print(len(files),'tablas verificadas y',n,'celdas.',flush=True)
if __name__=='__main__':main()
