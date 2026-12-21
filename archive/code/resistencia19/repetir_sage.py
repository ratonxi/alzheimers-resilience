from comun import *
import diez_pares as dp,vgf_estado as vg
from contextlib import redirect_stdout
import io
def main():
 names=['diez_cromatina','diez_pares','vgf_cromatina']
 originals={name:read(R/(name+'.tsv')) for name in names}
 previously=(R/'diez_pares_previo.tsv').exists() and np.isclose(originals['diez_pares'].query("origen=='ATAC_solo' and control=='base' and y=='atac' and x=='logT'").r_dentro.iloc[0],.33028666)==False
 for mode in ['origen','reasignar','excluir']:
  print('Modo',mode,flush=True)
  with redirect_stdout(io.StringIO()):
   dp.main(mode);vg.chrom(mode)
  print('Calculado',mode,flush=True)
  if mode=='origen' and not previously:
   for name in names:
    pd.testing.assert_frame_equal(originals[name],read(R/(name+'_previo.tsv')),check_exact=False,atol=2.e-8,rtol=2.e-8)
  for name in names:
   t=read(R/(name+dp.ajuste_sage.suffix(mode)+'.tsv'))
   a=read(R/(name+'_previo.tsv'))
   def fixed(d):
    chosen=d[d.origen.ne('ATAC_solo')] if name=='diez_pares' else d[d.region.ne('V1C')]
    return chosen[[c for c in d.columns if not c.startswith('q')]].reset_index(drop=True)
   pd.testing.assert_frame_equal(fixed(a),fixed(t),check_exact=False,atol=2.e-8,rtol=2.e-8)
  print(read(R/('diez_pares'+dp.ajuste_sage.suffix(mode)+'.tsv')).query("origen=='ATAC_solo' and control=='base' and y=='atac'")[['x','n','observaciones','r_dentro','p','q']].round(5).to_string(index=False),flush=True)
 print('Cambios limitados a la comparación indicada y al ajuste de familia.',flush=True)
if __name__=='__main__':main()
