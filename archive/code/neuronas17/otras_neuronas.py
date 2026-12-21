from base import *
meta=read(M/'cobertura.tsv')
meta=meta[meta.clase.str.startswith('Neuronal')&meta.id.isin(people.id)].copy()
meta['total']=meta.groupby(['id','clase'])['nuc'].transform('sum')
p0=read(O/'principal.tsv',keep_default_na=False).set_index('Ensembl')
active=set(p0.index[p0.puesto.le(50)|p0.gen.isin(six)])
out=[];res=[];tab=[];compo=[]
for file,rows in meta.groupby('archivo'):
 sc=rows.subclase.iloc[0];cl=rows.clase.iloc[0]
 t,y=obs(file)
 b=dict(archivo=file,subclase=sc,clase=cl,n=len(t),min_nuc=t.nuc.min() if len(t) else None)
 total=meta[meta.clase==cl].groupby('id').nuc.sum().reindex(people.id).to_numpy()
 nu=rows.set_index('id').nuc.reindex(people.id,fill_value=0).to_numpy()
 # Los ausentes dentro de una clase recuperada se interpretan como cero núcleos muestreados.
 assert (total>0).all()
 v=people.copy()
 v['total_clase']=total
 f=model(v,(nu/total)[:,None],co[:-1]+['total_clase'])
 compo.append(dict(subclase=sc,clase=cl,n=len(v),ceros=(nu==0).sum(),nuc_mediana=np.median(nu),prop_mediana=np.median(nu/total),r=f['r'][0],p=f['p'][0]))
 if file=='L23-IT' or len(t)<35:
  b['estado']='principal' if file=='L23-IT' else 'menos de 35 personas';res.append(b);continue
 ii=np.flatnonzero(gene_filter(y))
 if not len(ii):b['estado']='sin genes medibles';res.append(b);continue
 r=model(t,cpm(y)[:,ii])
 a=g.iloc[ii].copy();a['subclase']=sc;a['n']=len(t);a['r']=r['r'];a['p']=r['p'];a['q_subclase']=bh(r['p'])
 a['r_principal']=a.Ensembl.map(p0.r)
 a=a.sort_values('p');out.append(a)
 b.update(estado='secundario',pruebas=len(a),gl=r['df'],q05_subclase=int((a.q_subclase<.05).sum()),gen_min=a.gen.iloc[0],r_min=a.r.iloc[0],p_min=a.p.iloc[0],q_min=a.q_subclase.iloc[0])
 res.append(b)
 print(sc,len(t),len(a),b['q05_subclase'],flush=True)
d=pd.concat(out,ignore_index=True).sort_values('p');d['q_secundario']=bh(d.p)
save(d,'otras_subclases.tsv.gz')
save(d[d.Ensembl.isin(active)],'otras_seleccion.tsv')
save(pd.DataFrame(res),'cobertura_neuronal.tsv')
a=pd.DataFrame(compo).sort_values('p');a['q']=bh(a.p);save(a,'abundancia_relativa.tsv')
print('TOTAL',len(d),d.subclase.nunique(),int(d.q_secundario.le(.05).sum()),d.gen.nunique())
print(d[['gen','subclase','n','r','p','q_subclase','q_secundario']].head(6).to_string(index=False))
print(a[['subclase','r','p','q']].head(5).to_string(index=False))
