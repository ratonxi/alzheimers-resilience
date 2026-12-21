from fraccion_sinaptica import *
def main():
 d,ref,raw=initial()
 agg=[];alt=['lewy','tdp','macro','micro']
 for tag,f in blocks(d.assign(**ref['S3'])):
  a=f.dropna(subset=alt)
  for marker in ['NPTX2','VGF']:
   for label,extra in [('principal',[]),('lewy',['lewy']),('todas',alt)]:
    def assoc(g):return pr(g[marker],g.cog,conf(g,'principal',extra))
    m=assoc(a)
    for mode,cases in [('persona',[(a.index!=u) for u in a.index]),('lote',[(a.lote!=u) for u in a.lote.unique()])]:
     scores=np.array([assoc(a.loc[x]) for x in cases])
     assert np.all(np.isfinite(scores))
     agg.append([tag,marker,label,mode,len(a),m,len(scores),scores.min(),np.median(scores),scores.max(),np.sum(scores>0),np.max(abs(scores-m))])
 t=pd.DataFrame(agg,columns='grupo senal ajuste omitir n r repeticiones min mediana max positivos impacto'.split())
 save(t,'sinaptica_influencia')
 print(t.query("grupo=='alta' and senal=='NPTX2'").round(4).to_string(index=False))
if __name__=='__main__':main()
