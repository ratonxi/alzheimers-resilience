from pathlib import Path
import requests,concurrent.futures,xml.etree.ElementTree as ET,hashlib
import re
from urllib.parse import urljoin
F=Path('referencia');F.mkdir(exist_ok=True)
urls=['https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13021938/fullTextXML','https://pmc.ncbi.nlm.nih.gov/articles/PMC13021938/','https://www.nature.com/articles/s41467-026-68872-9','https://pmc-oa-opendata.s3.amazonaws.com/PMC13021938.1/PMC13021938.1.xml']
def get(u):
 try:
  r=requests.get(u,timeout=24)
  print(r.status_code,len(r.content),u,flush=True)
  if r.ok:
   txt=r.content.decode('utf-8')
   print(u[:32], re.findall(r'https?://[^\s<>"]*(?:github\.com|zenodo\.org)[^\s<>"]*',txt)[:5],flush=True)
   if 'XML' in u or u.endswith('xml'):
    root=ET.fromstring(r.content)
    print([(e.attrib.get('{http://www.w3.org/1999/xlink}href'),''.join(e.itertext())[:60]) for e in root.findall('.//media')][:21],flush=True)
   else:
    print([a[:300] for a in re.findall(r'href="([^"]+\.xlsx)"',txt)[:14]],flush=True)
 except Exception as e: print(str(e)[:110])
if __name__=='__main__':
 with concurrent.futures.ThreadPoolExecutor(4) as ex:list(ex.map(get,urls))
