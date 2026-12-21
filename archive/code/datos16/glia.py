from adquirir import *
if __name__=='__main__':
 pairs=[]
 for tag in ('glia','gen'):
  txt=html.parse('tmp/'+tag+'.html')
  print(' '.join(txt.xpath('//*[@id="data-availability-content"]//text()'))[540:1550],flush=True)
  for u in Path('tmp/'+tag+'.url').read_text().splitlines():
   if u.endswith(('.xlsx','.ods')):pairs.append(('complementos/'+u.split('/')[-1],u))
 for key in ['GPL18573','GPL24676']:
  pairs.append(('complementos/GSE263468_'+key+'.gz','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE263nnn/GSE263468/matrix/GSE263468-'+key+'_series_matrix.txt.gz'))
 lote(pairs)
