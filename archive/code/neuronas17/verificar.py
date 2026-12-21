from base import *
import hashlib,os,json
sha=lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
assert sha(D/'PLAN.md')==(D/'plan.sha256').read_text(encoding='utf-8-sig').strip().lower()
a=read(O/'atlas.tsv.gz')
assert a.gen.is_unique and a.Ensembl.is_unique and a.puesto.tolist()==list(range(1,19367))
t,y,i,F,f=principal()
assert (t.nuc.sum(),t.UMI.sum(),t.nuc.min())==(141608,4934706955,31)
assert len(g)==36601 and len(i)==len(a) and t.id.is_unique and len(t)==49 and t.casi.max()<0
assert (t.adnc.value_counts().to_dict()=={3:31,2:18})
assert np.allclose(a.sort_values('columna_0').r,f['r'])
assert np.allclose(a.q,bh(a.p)) and (a.q>.995).all() and (a.p<.05).sum()==879
assert a.historicos.sum()==6 and set(a.gen[a.historicos])==set(six)
assert a.trigliceridos.sum()==26
A=read(D/'auditoria/comparacion_r.tsv')
assert len(A)==8 and A.dif_absoluta_r.max()<5e-13
B0=read(O/'perm_principal.tsv.gz')
assert (len(B0),B0.nominales.median(),(B0.nominales>=879).sum(),(B0.maximo>=abs(a.r[0])).sum())==(9999,769,4169,4931)
u=read(O/'otras_subclases.tsv.gz')
assert len(u)==241574 and u.subclase.nunique()==15 and u.q_secundario.min()>.05 and len(set(u.Ensembl)|set(a.Ensembl))==22016
z=read(O/'vias.tsv.gz')
assert len(z)==4415 and z.q.min()>.36 and z.p_maxT.iloc[0]==.1057 and z.nombre.iloc[0]=='REACTOME_TRIGLYCERIDE_METABOLISM'
assert (a.d6.count(),a.d37.count(),a.b_MIT.count(),a.COGRES_p_bonf_gen.count(),a.p_NL.count())==(6304,6304,16742,15740,15133)
assert (a.head(50).d6.count(),a.head(50).COGRES_p_bonf_gen.count())==(6,35)
assert a.COGRES_p_bonf_genoma.min()>.05 and (a.q_NL.min()>.05)
sel=a[(a.r*a.d6>0)&(a.r*a.d37>0)&(a.p<.05)&(a.p6<.05)&(a.p37<.05)]
assert sel.gen.tolist()==['SLC25A27','MRPS15','IRGQ'] and (sel.positivos==16).all() and sel.p_NL.min()>.67
assert sel.COGRES_p_bonf_gen.min()>.76
s=read(O/'signos_16_nulo.tsv.gz').iloc[1:]
assert s.coinciden.median()==5 and (s.coinciden>=3).sum()==7382 and (s.tambien_en_16>=3).sum()==2685
assert (s.coinciden==3).sum()==1084 and ((s.coinciden==3)&(s.tambien_en_16==3)).sum()==33
v=read(O/'reutilizacion_nulo.tsv.gz').coinciden
assert v[0]==44 and v[1:].median()==46 and (v[1:]>=44).sum()==7236
assert read(O/'modulos.tsv').Holm_conjunta.min()>.05
assert read(D/'holanda/resultado.tsv').asignaciones.iloc[0]==31500
dest=D.parents[1]/'outputs'
files=[dest/(p+'_20261217.html') for p in ['Neuronas_Seattle','Metodo_neuronas']]
raw=files[0].read_text(encoding='utf8')
r=json.loads(raw.split('const rows=',1)[1].split(';\n',1)[0])
assert len(r)==19366 and [x[0] for x in r]==a.gen.tolist()
assert all(x[2]==j+1 and len(x)==29 for j,x in enumerate(r))
assert all(d not in raw for d in t.id.astype(str) if len(d)>7)
for p in D.rglob('*'):
 if p.is_file() and p.suffix.lower() in ['.py','.gz','.md','.tsv','.gmt','.sha256','.origen','.html','.css','.cjs','.js','.npz'] and p.name!='manifiesto.tsv':files.append(p)
table=pd.DataFrame([(os.path.relpath(p,D).replace('\\','/'),p.stat().st_size,sha(p)) for p in sorted(files)],columns=['ruta_desde_neuronas17','bytes','SHA256'])
table.to_csv(D/'manifiesto.tsv',index=False,sep='\t')
print('OK. Plan, muestras, 8 reconstrucciones, asociaciones, permutaciones, cobertura externa, selección y buscador.',len(files),'archivos inventariados.')
