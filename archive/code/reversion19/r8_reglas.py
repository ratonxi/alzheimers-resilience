from r8_identidad import *
from plataforma75.bbb.prepare_datasets import estimate_cns_mpo
from rdkit import RDConfig
from rdkit.Chem import Descriptors
from rdkit.Chem import FilterCatalog
import warnings,pickle,gzip
from rdkit.Contrib.SA_Score import sascorer
P='bbb_combined_cls'; K='kpuu_brain_v8'
OLD='archivo'; CLIP='recorte'; HOLD='recorte_honesta'
VERSIONS=(OLD,CLIP,HOLD)
HISTORIC='HISTORICA';FREE='SIN_VETO'; BASE='OTRAS_REGLAS'
def table_sa():
    class Safe(pickle.Unpickler):
        def find_class(self,module,name):raise ValueError('No se permiten objetos especiales')
    d=Path(RDConfig.RDContribDir)/'SA_Score';w=d/'fpscores.pkl.gz'
    need(digest(w)=='10dcef9340c873e7b987924461b0af5365eb8dd96be607203debe8ddf80c1e73','Modelo SA')
    need(digest(Path(sascorer.__file__))=='eb27b3b3d92e024dafce02fa09f2c5aeb00bb9279933e8f8eb7d36bb5b3b0d51','Versión SA')
    with gzip.open(w,'rb')as f:vals=Safe(f).load()
    sascorer._fscores={i:float(z[0]) for z in vals for i in z[1:]}
def flags(t):
    table_sa()
    def filters(fam):
        p=FilterCatalog.FilterCatalogParams()
        p.AddCatalog(getattr(FilterCatalog.FilterCatalogParams.FilterCatalogs,fam))
        return FilterCatalog.FilterCatalog(p)
    pa=filters('PAINS');br=filters('BRENK')
    ans=[]
    for r in t.itertuples():
        mol=Chem.MolFromSmiles(r.v8_clean_smiles)
        need(mol is not None,'Estructura')
        z=estimate_cns_mpo(mol)
        ans.append(dict(row=r.row,mpo=z['cns_mpo'],asa=round(float(sascorer.calculateScore(mol)),3),
            pains=len(pa.GetMatches(mol)),brenk=len(br.GetMatches(mol)),mass=float(Descriptors.MolWt(mol))))
    e=pd.DataFrame(ans)
    need(np.allclose(e.mpo,t.v8_cns_mpo,rtol=0.,atol=1.e-6),'MPO')
    return e
def thresholds(round_id):
    return {'R2':(.5,.2,3.),'R3':(.6,.25,3.5),'R4':(.5,.25,3.5),'R5':(.55,.25,4.),'R7':(.55,.25,4.),'R7_SSTR_CHEMBL_CENSUS':(.55,.25,4.)}[round_id]
def compare_gate(rest,bbb,k,threshold,extra=False):
    a,b,_=threshold
    return rest & (bbb>=a) & ((k>=b)|extra)
def classify(x):
    clauses=x.round_source.map(thresholds).tolist()
    a,b,c=np.array(clauses).T
    x=x.assign(cota_BBB=a,cota_Kp=b,cota_MPO=c)
    x['otros']=x.mass.le(900)&x.mpo.ge(c)
    for k in ['R4','R5','R7']:
        x['otros'] &= x.round_source.ne(k)|(x.pains.eq(0)&x.brenk.eq(0)&x.asa.le(4.))
    x['otros'] &= x.round_source.ne('R3')|(x.pains.eq(0)&x.potencia.le(100.))
    x['informe']=x.v8_gate_pass_no_ddi_veto
    for m in VERSIONS:
        p=x[P+'_'+m];v=10.**x[K+'_'+m]
        x['Kp_'+m]=v;x['BBB_'+m]=p
        x['pasa_'+m]=compare_gate(x.otros,p,v,(a,b,c)).astype('boolean').mask((p.isna()|v.isna())&x.otros)
    need((x.pasa_archivo==x.informe).all()and x.pasa_archivo.notna().all(),'Diferencia en gate R8')
    x['pasa_WT_exploratoria']=compare_gate(x.otros,x.BBB_recorte,x.WT_clave,(a,b,c)).astype('boolean').mask(x.WT_clave.isna())
    x['pasa_sin_Kp']=x.otros&x.BBB_recorte.ge(a)
    x['pasa_sin_BBB_Kp']=x.otros
    x['solo_revisar_medicion']=np.where(x.WT_clave.isna(),'SIN_MEDICION_EXACTA_EN_ESTA_TABLA','EVIDENCIA_ROEDOR')
    return x
def panels_rules(home,base):
    x=cached(base,'auditoria','identidad').reset_index(drop=True)
    s=home/'results/bbb/resilience_target_all_ligands_scored.parquet'
    need(digest(s)=='53a8e9d33eb2d81027023442a099bd61b858cb709abf01f7dcb8db87be50cd0d','Version R3')
    q=pd.read_parquet(s)
    r3=x.round_source.eq('R3')
    m=q[q.molecule_chembl_id.isin(x.loc[r3,'item_id'])].groupby('molecule_chembl_id').best_potency_nm.max()
    need(len(m)==240 and m.notna().all()and m.le(100.).all(),'R3 mejor potencia')
    x['potencia']=x.item_id.map(m).where(r3)
    x=x.merge(flags(x),on='row',how='left',validate='1:1')
    for task in [P,K,'abcb1_substrate_v8','bcrp_substrate_v8','pgp_broccatelli']:
        t=cached(base,task,'inferir')
        names=['row','fold_ik','fold_con',*VERSIONS]
        v=t[t.panel.eq('R8')][names].rename(columns={s:task+'_'+s for s in names[1:]})
        x=x.merge(v,on='row',how='left',validate='1:1')
    need(np.allclose(x[P+'_archivo'],x.v8_pred_p_bbb,rtol=1.e-5)and np.allclose(x[K+'_archivo'],np.log10(x.v8_pred_kpuu),atol=1.e-5),'Se alteró el punto de partida')
    y=classify(x)
    test=x.copy()
    test['pred_abcb1_inhibition_ddi']=np.nan;test['pgp_broccatelli_archivo']=1.
    test['abcb1_substrate_pred_oof']=np.nan
    test['abcb1_substrate_measured']='SUBSTRATE';test['bcrp_substrate_measured']='SUBSTRATE'
    z=classify(test)
    for m in VERSIONS:need(y['pasa_'+m].equals(z['pasa_'+m]),'Veto de transportador')
    return y
def count(groups,cols):
    rows=[]
    for name,q in groups:
        for i,k in enumerate(cols):
            y=q[k];amb=y.isna()
            prior=q[cols[i-1]]if i else y
            comp=prior.notna()&~amb
            mask=comp&y.ne(prior)
            rows.append(dict(panel=name,version=k,filas=len(q),claves=q['inchikey_27'].nunique(),
              evaluadas=int(y.notna().sum()),pasan=int(y.sum()),claves_pasan=q.loc[y.fillna(False),'inchikey_27'].nunique(),
              sin_dato=amb.sum(),excluidas=int((~y&~amb).sum()),comparacion=cols[i-1]if i else k,
              comparables=int(comp.sum()),entran=int((mask&y).sum()),salen=int((mask&prior).sum()),
              distintas=int(mask.sum()),pierden_dato=int((amb&prior.notna()).sum())))
    return pd.DataFrame(rows)
def catalog2(base,y):
    t=cached(base,'panel','r2')
    q=pd.concat([cached(base,'salida_'+str(i),'r2')for i in range(0,len(t),800)],ignore_index=True)
    x=t.merge(q.drop(columns='panel'),on='row',how='left',validate='1:1')
    need(len(x)==3754 and x.mass_new.notna().all()and x.mpo_new.notna().all(),'Panel de R2')
    x['inchikey_27']=x.ik
    x[HISTORIC]=x.regla0;x[FREE]=x.sin_veto|x.regla0;x[BASE]=x.sin_veto
    x['otros']=x.mpo_new.ge(3)&x.mass_new.le(900)
    for m in VERSIONS:
        p=x[P+'_'+m];v=10.**x[K+'_'+m]
        x['BBB_'+m]=p;x['Kp_'+m]=v
        x['pasa_'+m]=compare_gate(x.otros,p,v,thresholds('R2'),x.verified_human_csf_kpuu_override).astype('boolean').mask(p.isna()|v.isna())
        x['sin_excepcion_'+m]=compare_gate(x.otros,p,v,thresholds('R2')).astype('boolean').mask(p.isna()|v.isna())
    t=y[y.round_source.eq('R2')]
    a=x[x.muestra8]
    need(len(t)==len(a)==205 and np.array_equal(a.ik,t.inchikey_27),'Catálogo frente a candidatos')
    for k in ('BBB_','Kp_'):
        for m in VERSIONS:need(np.allclose(a[k+m],t[k+m],rtol=5.e-6,atol=1.e-6,equal_nan=True),'Discrepancia entre paneles')
    need(np.array_equal(a.pasa_archivo,t.informe),'Control de sal')
    need(int(x.pasa_archivo.sum())==1079,'No se reproduce la cifra de R8')
    x['varias_en_catalogo']=x.parts_parent.gt(1)
    x['misma_clave_repetida']=x.ik.duplicated(keep=False)
    x['alerta_fuente']=np.select([x.chembl_id.isna(),x.discordancia,x.varias_en_catalogo,x.ikparent.eq(x.ik)],
           ['SIN_ID_CHEMBL','DISCREPANCIA','VARIOS_COMPONENTES','CLAVE_COINCIDENTE'],'REVISAR')
    return x
def run(home,base,out):
    y=panels_rules(home,base)
    z=catalog2(base,y)
    store_private(y,base/'identidad/reglas.parquet')
    store_private(z,base/'r2/total.parquet')
    h_cols=[HISTORIC,FREE,BASE]+['pasa_'+m for m in VERSIONS]
    sub=[('R2 entero',z),('R2 veto',z[z.solo_sin_veto]),('R2 lista de sales',z[z.recuperada]),('R2 advertencia de estructura',z[z.ambigua|z.discordancia|z.varias_en_catalogo])]
    results=count(sub,h_cols)
    emit(results,out,'R2_completo')
    print(results.head(6).to_string(index=False),flush=True)
    other=z[['row','chembl_id','antes','ik','original_key','parent_id','parent_key','alerta_fuente','misma_clave_repetida','lista','recuperada','multiple','varias_en_catalogo','muestra8',
          P+'_fold_con',K+'_fold_con','verified_human_csf_kpuu_override',*h_cols,*['sin_excepcion_'+v for v in VERSIONS],
          *[k+v for v in VERSIONS for k in ('BBB_','Kp_')]]].copy()
    other['uso_clinico']='NO_EVALUADO'
    # Do not publish Broad-only research structures.
    public=other[other.chembl_id.str.fullmatch(r'CHEMBL\d+',na=False)]
    emit(public,out,'R2_publicas')
    summary=z.groupby('alerta_fuente',observed=True).agg(filas=('row','size'),entidades=('ik','nunique'),antes=('antes','nunique'),aclarar_lista=('lista','sum'),recuperadas=('recuperada','sum'),
              varias_partes=('multiple','sum'),repetidas=('misma_clave_repetida','sum'),historicas=(HISTORIC,'sum'),v8=('pasa_archivo','sum'),recorte=('pasa_recorte','sum')).reset_index()
    emit(summary,out,'R2_identidad')
    audit=y[['row','round_source','record_category','item_id','compound_name','inchikey_27','inchikey_14','v8_cns_mpo','otros','old_gate_pass','informe',
           'pasa_archivo','pasa_recorte','pasa_recorte_honesta','pasa_sin_Kp','pasa_sin_BBB_Kp','pasa_WT_exploratoria','solo_revisar_medicion',
           'WT_clave','WT_asignacion','cota_BBB','cota_Kp',P+'_fold_con',K+'_fold_con',
           *[k+v for v in VERSIONS for k in ('BBB_','Kp_')]]].copy()
    audit['uso_clinico']='NO_EVALUADO'
    audit['cambio_por_preparacion']=audit.pasa_archivo.ne(audit.pasa_recorte)
    audit['cambio_por_modelo_retenido']=audit.pasa_recorte.ne(audit.pasa_recorte_honesta)
    emit(clean_public(audit),out,'reglas_publicas')
    sub=[('auditadas',y)]+list(y.groupby('round_source'))+list(y[y.round_source.eq('R7_SSTR_CHEMBL_CENSUS')].groupby('target_or_context'))
    sub+=[('preclinicas_WT',y[y.WT_clave.notna()])]
    result=count(sub,['old_gate_pass','pasa_archivo','pasa_recorte','pasa_recorte_honesta','pasa_sin_Kp','pasa_sin_BBB_Kp'])
    print(result[result.version.isin(['pasa_archivo','pasa_recorte','pasa_recorte_honesta'])][['panel','version','filas','pasan','entran','salen','sin_dato']].to_string(index=False),flush=True)
    emit(result,out,'reglas_por_ronda')
    emit(count([('solo_con_WT',y[y.WT_clave.notna()])],['pasa_recorte','pasa_WT_exploratoria']),out,'WT_sensibilidad')
    mark=z.verified_human_csf_kpuu_override
    note=[]
    for part,q in [('todo',z),('con_excepcion',z[mark]),('antes_vetadas',z[z.solo_sin_veto]),('sales',z[z.recuperada])]:
        for m in VERSIONS:
            note.append(dict(muestra=part,n=len(q),metodo=m,alerta_previa=q.is_geriatrically_viable_r2.sum(),
             pasa_regla_y_filtro_anterior=(q['pasa_'+m]&q.is_geriatrically_viable_r2).sum(),sin_dato=q['pasa_'+m].isna().sum(),
             distinto_si_quito_excepciones=(q['pasa_'+m]!=q['sin_excepcion_'+m]).sum(),regla_sin_excepciones=q['sin_excepcion_'+m].sum(),recomendacion='NINGUNA'))
    emit(pd.DataFrame(note).rename(columns={'alerta_previa':'cumple_filtro_historico'}),out,'R2_excepciones')
if __name__=='__main__':run(*[Path(t)for t in sys.argv[1:]])
