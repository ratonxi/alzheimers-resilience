from adquirir import *
import re
def pista(p):
 tag,u=p
 r=get(u)
 Path('tmp/'+tag+'.html').write_bytes(r.content)
 doc=html.fromstring(r.content)
 lista=' '.join(doc.text_content().split())
 links=list(dict.fromkeys(t for t in doc.xpath('//a/@href') if ('MOESM' in t or 'zenodo' in t or 'figshare' in t or 'github' in t) and t.startswith('http')))
 Path('tmp/'+tag+'.url').write_text('\n'.join(links))
 print(tag,r.status_code,len(links),(' '.join(doc.xpath('//*[@id="data-availability-content"]//text()')).strip() or lista)[:560],flush=True)
if __name__=='__main__':
 with cf.ThreadPoolExecutor(5) as pool:
  for f in [pool.submit(pista,a) for a in [('g263m','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE263nnn/GSE263468/matrix/'),('g263','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE263nnn/GSE263468/suppl/'),('glia','https://www.nature.com/articles/s41591-026-04393-8'),('gen','https://www.nature.com/articles/s41586-026-11206-y'),('nat','https://www.nature.com/articles/s43587-026-01267-z')]]:
   if f.exception():print(str(f.exception())[:105])
 lote([('glico/PXD072371_community_annotated.sdrf.tsv','https://ftp.pride.ebi.ac.uk/pride/data/archive/2025/12/PXD072371/PXD072371_community_annotated.sdrf.tsv'),('complementos/GSE263468.gz','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE263nnn/GSE263468/matrix/GSE263468_series_matrix.txt.gz')])
