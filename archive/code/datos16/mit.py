from adquirir import *
B='https://personal.broadinstitute.org/cboix/'
P=B+'ad427_data/Supplemental_information/Differential_gene_expression_analysis/'
M=B+'multiregion/DEGs/CR_DEGs/'
def crawl(u):
 a=html.fromstring(get(u).content)
 return [urljoin(u,s) for s in a.xpath('//a/@href') if not s.startswith(('?', '/', '..','http'))]
def fin(u):
 try:
  li=crawl(u);return [i for i in li if not i.endswith('/')]+[k for j in li if j.endswith('/') for k in crawl(j) if not k.endswith('/')]
 except Exception as e: print('error index',u,str(e)[:95]);return []
if __name__=='__main__':
 pairs=[]
 for web in ['https://compbio.mit.edu/ad_aging_brain/','https://compbio.mit.edu/ad_multiregion/']:
  for u in html.fromstring(get(web).content).xpath('//a/@href'):
   if u.startswith(B) and u.lower().endswith(('.tsv','.xlsx','.csv','.pdf')) and not ('Individual_Cells_Across' in u or 'Cell_types.csv' in u):pairs.append(('mit/'+u.split('/')[-1],u))
 lote(pairs)
 dirs=[s for s in crawl(P) if s.endswith('/') and any(t in s for t in ['_corrected/','_CR_score/','/cogng_random_slope/','/tdp_st4/','/dlbdx/','/arteriol_scler/','/cvda_4gp2/','/caa_4gp/','/cogn_global_lv/'])]+[s for s in crawl(M) if s.endswith('/')]
 with cf.ThreadPoolExecutor(5) as pool:
  urls=[s for li in pool.map(fin,dirs) for s in li if s.lower().endswith(('.csv','.tsv','.txt','.gz'))]
 print('csv',len(urls),flush=True)
 with open('mit/lista.tsv','w',encoding='utf8') as f:
  for u in urls:
   name=unquote(u.replace(P,'427/').replace(M,'multi/'))
   f.write(name+'\t'+u+'\n')
   if '/cognition_gpath_corrected/' in u or '/gpath_CR_score/' in u:pairs.append(('mit/'+name,u))
 lote([('mit/MULTI_README.txt',M+'README.txt')]+[p for p in pairs if p[0].count('/')>1],5)
