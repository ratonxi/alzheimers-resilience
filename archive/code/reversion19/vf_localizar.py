"""Péptidos endógenos. Coordenadas 1-basadas en el precursor canónico de cada especie humana."""
from vf_proyeccion import *
from vf_pep_persona import *
import re,json
from xml.etree import ElementTree as ET
from itertools import product
import itertools
from vf_comprobar import TERMS
ACCS='P61278 P06307 P20366 P06850 P01303 O15240 P10645 P05060 P13521 Q8WXD2'.split()
PPOD='PMC9264367__cn2c00222_si_004.xlsx'
ADNI='PMC6425756.1.xml'
def reference(src):
 d={}
 for k in ACCS:
  rec=json.loads((src/('VF_UniProt_'+k+'.json')).read_bytes())
  assert rec['organism']['taxonId']==9606 and rec['primaryAccession']==k
  name=rec['genes'][0]['geneName']['value']
  seq=rec['sequence']['value']
  assert rec['sequence']['length']==len(seq)
  feat=[]
  for t in rec['features']:
   if t['type']not in ('Signal','Propeptide','Peptide','Modified residue'):continue
   pos=t['location']
   if not 'value'in pos['start']or not 'value'in pos['end']:continue
   feat.append(dict(gen=name,acc=k,longitud=len(seq),tipo=t['type'],nombre=t.get('description',''),desde=pos['start']['value'],hasta=pos['end']['value'],entrada=rec['entryAudit']['entryVersion'],version=rec['entryAudit']['sequenceVersion']))
  d[name]=(k,seq,feat)
 assert any(v['desde']==96 and v['hasta']==103 and v['nombre']=='Cholecystokinin-8'for v in d['CCK'][2])
 return d
def position(X,ref):
 y=X.copy()
 y['desde']=[ref[u.gen][1].find(u.secuencia)+1 for u in X.itertuples()]
 y['hasta']=y.desde+y.secuencia.str.len()-1
 y['sitios']=[ref[u.gen][1].count(u.secuencia)for u in X.itertuples()]
 assert y.sitios.eq(1).all()
 y['cck8']=y.gen.eq('CCK')&y.desde.le(103)&y.hasta.ge(96)
 y['cck4']=y.gen.eq('CCK')&y.desde.le(103)&y.hasta.ge(100)
 y['incluye8']=y.gen.eq('CCK')&y.desde.le(96)&y.hasta.ge(103)
 y['coincide']=[' | '.join(k['nombre'] for k in ref[u.gen][2] if k['tipo']=='Peptide'and k['desde']==u.desde and k['hasta']==u.hasta)for u in y.itertuples()]
 return y
def podvin(src,ref):
 t=CalamineWorkbook.from_path(str(src/PPOD)).get_sheet_by_index(0).to_python()
 p=pd.DataFrame(t[1:],columns=t[0])
 p=p[~p['Protein Accession'].str.contains('#')].copy()
 p['ac']=p['Protein Accession'].str.split('|',regex=False).str[0]
 p['gen']=p.ac.map({v[0]:k for k,v in ref.items()})
 p['iso']=p.Peptide.str.replace(r'^[A-Z-]\.','',regex=True).str.replace(r'\.[A-Z-]$','',regex=True)
 p['secuencia']=p.iso.str.replace(r'\([^)]*\)','',regex=True)
 v=p[p.Unique.eq('Y')&p.gen.notna()].copy()
 v=v[v.groupby('iso').gen.transform('nunique')==1]
 v=v.drop_duplicates('Peptide')
 # Conservar solo correspondencias unívocas. Se exige cobertura total para CCK.
 assert len(v.loc[v.gen=='CCK'])==71
 colA=['#Spec '+group+str(j)+'_'+str(u) for group in ['C','AD']for j in range(1,5)for u in [1,2]]
 raw=v[colA].to_numpy(float).reshape(-1,8,2)
 assert np.allclose(v['#Spec'],raw.sum(axis=(1,2)))
 loc=np.array([ref[u.gen][1].count(u.secuencia)==1 for u in v.itertuples()])
 assert np.all(loc[v.gen.eq('CCK')])
 q=position(v.loc[loc,['gen','secuencia']],ref)
 q['control']=raw[loc,:4].sum(axis=(1,2)).astype(int)
 q['ad']=raw[loc,4:].sum(axis=(1,2)).astype(int)
 assert q[q.gen.eq('CCK')][['control','ad']].sum().tolist()==[324,308]
 pp=q.groupby(['gen','desde','hasta','cck8','incluye8','coincide']).agg(formas=('gen','size'),control=('control','sum'),ad=('ad','sum')).reset_index()
 out=[]
 for label,X in [('suma',raw.sum(axis=2)),('rep1',raw[:,:,0]),('rep2',raw[:,:,1]),('detectadas',raw.sum(axis=2)>0)]:
  for pc in ([.1,.5,1.]if label=='suma'else [.5]):
   for other in ['CCK','CHGB','SCG2','SCG3','SST']:
    u,z=(X[v.gen.eq(k)].sum(axis=0)for k in ['VGF',other])
    y=np.log2((u+pc)/(z+pc))
    allstat=np.array([2*y[list(b)].sum()/4-y.sum()/4 for b in itertools.combinations(range(8),4)])
    est=y[:4].mean()-y[4:].mean()
    assert abs(allstat[0]-est)<1e-10
    k=int((abs(allstat)>=abs(est)-1e-9).sum())
    cambios=[y[np.arange(4)[np.arange(4)!=g]].mean()-y[np.arange(4,8)[np.arange(4,8)!=g]].mean()for g in range(8)]
    out.append(dict(metodo=label,pc=pc,par='VGF_'+other,dif_control_ad=est,p_exacta=k/70,extremos=k,combinaciones=70,min_omite=min(cambios),max_omite=max(cambios)))
 return pp,pd.DataFrame(out)
def adni(src,ref):
 t=' '.join(' '.join(''.join(i.itertext())for i in ET.parse(src/ADNI).iter('p')).split())
 v=re.findall(r'peptide ([A-Z]{6,20}) was chosen',t)
 assert len(v)==1
 z=position(pd.DataFrame(dict(gen=['CCK'],secuencia=v)),ref)
 assert z.desde.item()==56 and z.hasta.item()==64
 return z[['gen','desde','hasta','cck8','incluye8']]
def connected(w):
 # Componentes por solapamiento de posiciones, sin usar ningún resultado clínico.
 frame=w.copy();frame['zona']='';base=0
 for gen,q in w.groupby('gen'):
  end=-1
  for i,t in q.sort_values(['desde','hasta']).iterrows():
   if t.desde>end:base=int(t.desde)
   end=max(end,t.hasta)
   frame.at[i,'zona']=gen+'_'+str(base)
 return frame
def regions(w):
 a=w[w.gen.isin(['VGF','CCK'])&w.n.eq(102)]
 a=connected(a)
 info=a.groupby('zona').agg(gen=('gen','first'),inicio=('desde','min'),fin=('hasta','max'),formas=('gen','size')).reset_index()
 info=info.sort_values(['gen','inicio'])
 t=pd.get_dummies(a.zona,dtype=float);t/=t.sum(axis=0)
 return t,info
def projections(src,folder):
 ref=reference(src[0])
 a,x,f,p,q=loadq(src)
 d=matrix(p,q)
 genes,desc,_=group_public(a,x,f,d)
 f['n']=f.codigo.map(pd.Series(d.n,index=d.keys))
 small=position(f[f.gen.isin(ref)].copy(),ref)
 assert small.cck8.sum()==0 and len(small[small.gen.eq('CCK')])==21
 small['completa']=small.n.eq(102)
 t0=small[['gen','etiqueta','id_pub','desde','hasta','aa','psm','publicada','completa','n','coincide','cck8','incluye8']].copy()
 t0['maduracion_anotada']=small['mod'].str.contains(r'(?i)Amidat|Sulfat|Sulphat|Tyrosine sul')
 features=pd.DataFrame(sum([k[2]for k in ref.values()],[]))
 out=[]
 for name,m in small.groupby('gen'):
  for version,mask in [('todas',m.gen.notna()),('filtradas',m.publicada),('completas',m.completa)]:
   obs=m[mask];sites=set()
   for k0 in obs.itertuples():sites.update(range(k0.desde,k0.hasta+1))
   for k0 in features[(features.gen==name)&features.tipo.eq('Peptide')].itertuples():
    target=set(range(k0.desde,k0.hasta+1))
    out.append(dict(gen=name,fuente=version,formas=len(obs),cobertura=len(sites),total=len(ref[name][1]),maduro=k0.nombre,desde=k0.desde,hasta=k0.hasta,residuos_comunes=len(sites&target),longitud=len(target),contienen=(obs.desde.le(k0.desde)&obs.hasta.ge(k0.hasta)).sum(),exactas=(obs.desde.eq(k0.desde)&obs.hasta.eq(k0.hasta)).sum(),solapan=(obs.desde.le(k0.hasta)&obs.hasta.ge(k0.desde)).sum()))
 save0(pd.DataFrame(out),folder,'rango_maduro')
 save0(t0,folder,'rango_quinn')
 save0(features,folder,'rango_precursores')
 z,info=regions(small)
 X=pd.DataFrame(np.zeros((len(genes),len(z.columns))),index=genes.index,columns=z.columns)
 X.loc[f.loc[z.index,'codigo']]=z.values
 vg=info.loc[info.gen.eq('VGF'),'zona'].tolist();cc=info.loc[info.gen.eq('CCK'),'zona'].tolist()
 assert len(vg)==8 and len(cc)==4
 B=pd.DataFrame({i+'-'+j:X[i]-X[j]for i,j in product(vg,cc)})
 B['VGF_zonas']=X[vg].mean(axis=1);B['CCK_zonas']=X[cc].mean(axis=1)
 B['VGF_CCK_zonas']=B.VGF_zonas-B.CCK_zonas
 v=details(desc,B.to_numpy(),B.columns)
 direct0=details(desc,X.to_numpy(),X.columns)
 save0(info,folder,'rango_zonas')
 save0(v,folder,'rango_cruce')
 save0(direct0,folder,'rango_individual')
 pp,r=podvin(src[0],ref)
 save0(pp,folder,'rango_podvin')
 save0(r,folder,'rango_podvin_balance')
 save0(adni(src[0],ref),folder,'rango_adni')
 return v,info
if __name__=='__main__':
 v,i=projections([Path('fuentes'),Path('../resistencia19/literatura')],Path('res'))
 print(i.to_string(index=False))
 print(v[v.panel.eq('VGF_CCK_zonas')][['contraste','b','li','ls','p','holm_todo']].to_string(index=False))
