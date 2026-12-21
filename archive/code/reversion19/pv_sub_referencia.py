from pride_serie import *
def sharma(i):
 name=next(k for k in files('001250') if k.startswith('search_v'+str(i)+'_'))
 with DataRange(files('001250')[name])as h,zipfile.ZipFile(h) as z:
  q=z.getinfo('proteinGroups.txt')
  assert q.file_size<=480_000_000
  rel='sharma_'+str(i)+'_proteinGroups.txt'
  p=C/rel;log=p.with_name(p.name+'.miembro.tsv')
  if p.exists()and log.exists():
   assert digest(p)==log.read_text(encoding='UTF8').splitlines()[1].split('\t')[2]
   return p
  t=p.with_name(p.name+'.parcial')
  with z.open(q)as data,t.open('wb')as out:
   while part:=data.read(8*2**20):out.write(part)
  assert t.stat().st_size==q.file_size
  t.replace(p)
  save_rows(log,[['fichero','bytes','sha256','origen','miembro','crc32'],[rel,q.file_size,digest(p),h.url,q.filename,format(q.CRC,'08x')]])
  print(i,p.name,p.stat().st_size,flush=True)
  return p
if __name__=='__main__':
 with cf.ThreadPoolExecutor(2)as pool:list(pool.map(sharma,[2,3]))
