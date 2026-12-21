from base import *
from zipfile import ZipFile,ZIP_DEFLATED
import subprocess
def main():
 t=tab('hurst_valida').query("norma=='mediana_sinGIS' and ajuste=='sin'").copy()
 p=T/'independiente.tsv'
 if not p.exists() or p.stat().st_size<200:
  with p.open('wb') as f:subprocess.run([sys.executable,'auditar_pxd040224.py',str(F)],stdout=f,check=True)
 enc='utf-16' if p.read_bytes()[:2] in [b'\xff\xfe',b'\xfe\xff'] else 'utf-8-sig'
 u=pd.read_csv(p,sep='\t',encoding=enc)
 a=t.merge(u,on=['orden','region','contraste','m','n_top'],suffixes=('_grupo','_externo'),validate='1:1')
 assert len(a)==8
 for col in ['r','top','acuerdo']:
  a['error_'+col]=abs(a[col+'_grupo']-a[col+'_externo'])
  assert a['error_'+col].max()<1.e-8
 assert a[a.orden.eq('tubo')].mismo_lote.eq(111).all()
 print('Errores máximos',a[['error_r','error_top','error_acuerdo']].max().values)
 save(u,'hurst_independiente');save(a,'hurst_cotejo')
def deliver():
 doc=D/'NOTA_PXD040224.md'
 out=D.parent.parent/'outputs'
 dest=out/'Auditoria_PXD040224_20261220.zip'
 files=['NOTA_PXD040224.md','auditar_pxd040224.py','res/hurst_independiente.tsv','res/hurst_cotejo.tsv','res/hurst_lotes.tsv','res/hurst_umbral.tsv','res/hurst_valida.tsv','res/hurst_columnas.tsv','res/hurst_bootstrap.tsv']
 rows=['SHA256  archivo']
 with ZipFile(dest,'w',compression=ZIP_DEFLATED,compresslevel=9) as z:
  for path in files:
   z.write(D/path,path)
   rows.append(digest(D/path)+'  '+path)
  z.writestr('SHA256SUMS.txt','\n'.join(rows[1:])+'\n')
 with ZipFile(dest) as z:assert z.testzip()==None
 print(dest.name,dest.stat().st_size,digest(dest))
if __name__=='__main__':
 main()
 if (D/'NOTA_PXD040224.md').exists():deliver()
