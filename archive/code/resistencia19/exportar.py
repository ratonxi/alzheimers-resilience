"""Tablas agregadas desde parquet. Solo se permite este conjunto explícito de columnas."""
from pathlib import Path
import pyarrow.parquet as pq, pyarrow.csv as csv
from hashlib import sha256
import os,json
C=Path(os.environ.get("ESTUDIO_CACHE","data/resistencia_20261219"))
O=C/"exportar_20261219"
BIG={
 "barrido_unido":(412237,'tipo n gen ensembl indice media sd r1 r2 p1 p2 p q_tipo q n_variantes gwas_min p_bonf_gen p_bonf_genoma d6 p6 q6 d37 p37 q37 n_BA ch_n ch_pos ch_med ch_min_p ch_min_q ch_p_positivo p_tres q_tres'),
 "firma_completa":(269352,'simbolo Ensembl columna_0 correspondencia puesto min_r max_r media p q formula ajuste regiones n MTG_DFC DFC_MTG MTG_MEC DFC_MEC MEC_MTG MEC_DFC'),
 "todos_chicago":(245066,'cluster_id gen logFC p_val q_publicada tipo pos pdir')
}
def digest(p):
 with open(p,'rb') as f:
  return __import__('hashlib').file_digest(f,'sha256').hexdigest()
def export():
 O.mkdir(exist_ok=True)
 out={}
 for name,(expected,columns) in BIG.items():
  file=C/(name+'.parquet');p=O/(name+'.tsv')
  a=pq.read_table(file)
  assert len(a)==expected and a.column_names==columns.split()
  csv.write_csv(a,str(p),write_options=csv.WriteOptions(delimiter='\t',include_header=True))
  out[name]={'rows':len(a),'parquet_sha256':digest(file),'tsv_sha256':digest(p),'tsv_bytes':p.stat().st_size}
  print(name,len(a),p.stat().st_size,flush=True)
 (O/'fuentes_parquet.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
if __name__=='__main__':export()
