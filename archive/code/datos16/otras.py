from alternas import *
if __name__=='__main__':
 pairs=[]
 for tag,art in [('conjunto','s41591-026-04635-9'),('microprot','s43587-026-01207-x')]:
  try:
   u='https://www.nature.com/articles/'+art
   pista((tag,u))
   for link in Path('tmp/'+tag+'.url').read_text().splitlines():
    if link.endswith(('.xlsx','.tsv','.csv')):pairs.append(('complementos/'+link.split('/')[-1],link))
  except Exception as e:print(e)
 lote(pairs)
 for p in ['PXD006122']:
  url='https://www.ebi.ac.uk/pride/ws/archive/v2/projects/'+p
  j=get(url).json();print(j['title'],j['projectDescription'][:350])
  if 'human' in j['projectDescription'].lower():lote([('glico/'+p+'.json',url)])
