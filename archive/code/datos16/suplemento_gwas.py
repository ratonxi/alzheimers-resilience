from adquirir import *
from lxml import etree
if __name__=='__main__':
 U='https://pmc-oa-opendata.s3.amazonaws.com/PMC7447518.1/'
 lote([('genetica/'+s,U+s) for s in ('awaa209_supplementary_data.zip','PMC7447518.1.xml')])
 with zipfile.ZipFile('genetica/awaa209_supplementary_data.zip') as archive:
  assert archive.testzip() is None
  print([(n.filename,n.file_size) for n in archive.infolist()][:9])
 root=etree.parse('genetica/PMC7447518.1.xml')
 print([(''.join(n.itertext()))[:96] for n in root.xpath('//table-wrap/caption')][:6])
