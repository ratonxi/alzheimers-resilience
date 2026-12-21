from adquirir import *
import collections
base='https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD072371/files?pageSize=100&page='
files=[]
for i in range(10,36):
 try:
  r=get(base+str(i));li=r.json()
 except Exception as e: print('final página',i,str(e)[:100]);break
 if not li:break
 files.extend(li)
 if len(li)<100:break
a='glico/lista.tsv'
rows=list(csv.reader(open(a,encoding='utf8'),delimiter='\t'))[:1001]
for t in files:
 rows.append([t['fileName'],t['fileSizeBytes'],t['publicFileLocations'][0]['value'],str(t['checksum'])])
p=[x for x in rows[1:] if not (x[0].lower().endswith(('.raw','.mzid','.mgf','.mzml')))]
print('Total registros, únicos, bytes',len(rows)-1,len(set(t[0] for t in rows[1:])),sum(int(t[1]) for t in rows[1:]),len(p),p[:2],flush=True)
print(collections.Counter(t[0].split('.')[-1] for t in rows[1:]).most_common(10))
with open('glico/indice.tsv','w',encoding='utf8',newline='') as f:csv.writer(f,delimiter='\t').writerows(rows)
