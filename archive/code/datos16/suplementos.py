from adquirir import *
from lxml import etree
if __name__=='__main__':
 pairs=[]
 for i in ['12865325','13826695']:
  base='https://pmc-oa-opendata.s3.amazonaws.com/PMC'+i+'.1/'
  root=etree.parse('tmp/'+i+'.xml')
  for link in root.xpath('//supplementary-material//@*[local-name()="href"]'):
   if link.endswith('.xlsx'):pairs.append(('complementos/'+i+'_'+link,base+link))
 urls=Path('tmp/nat.url').read_text().splitlines()
 if not urls:raise ValueError()
 for link in urls:
  if link.startswith('https://static-content.springer.com/') and link.endswith('.xlsx'):pairs.append(('complementos/'+link.split('/')[-1],link))
 lote(pairs,4)
