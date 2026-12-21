from mit import *
def ejecutar():
 pares=[line.rstrip('\n').split('\t') for line in open('mit/lista.tsv',encoding='utf8')]
 for u in crawl(P):
  if u.endswith('_CDR_score/'):
   pares.extend([[unquote(v.replace(P,'427/')),v] for v in fin(u) if v.endswith('.csv')])
 pares=sorted(set(tuple(x) for x in pares))
 with open('mit/objetivo.tsv','w',encoding='utf8') as f:
  for name,u in pares:f.write(name+'\t'+u+'\n')
 pares=[('mit/'+name,u) for name,u in pares if not Path('mit/'+name).exists()]
 for u in crawl(B+'multiregion/supplement/'):
  if '/Supplementary_Table_5_cNMF' in u:pares.insert(0,('mit/'+u.split('/')[-1],u))
 for i in range(0,len(pares),100):
  lote(pares[i:i+100],5)
if __name__=='__main__':ejecutar()
