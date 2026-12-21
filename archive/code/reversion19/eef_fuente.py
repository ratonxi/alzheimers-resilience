from origenes import *
from urllib.parse import urlencode
from pride_lector import get
import gzip
def file_ref():
 url='https://rest.uniprot.org/uniprotkb/stream?'+urlencode({'query':'(proteome:UP000005640) AND (reviewed:true)','format':'fasta','compressed':'true','includeIsoform':'true'})
 p=public('uniprot_9606_revisado_isoformas.fasta.gz',url,limit=110000000,wait=160)
 return p
def file_mouse():
 return get('061887','fasta$',limit=105000000)[0]
def mouse_ref():
 url='https://rest.uniprot.org/uniprotkb/stream?'+urlencode({'query':'(proteome:UP000000589) AND (reviewed:true)','format':'fasta','compressed':'true','includeIsoform':'true'})
 return public('uniprot_10090_revisado_isoformas.fasta.gz',url,limit=110000000,wait=170)
if __name__=='__main__':
 with cf.ThreadPoolExecutor(2) as ex:
  for f in ex.map(lambda fn:fn(),[file_ref,file_mouse,mouse_ref]):print(f.name,f.stat().st_size)
