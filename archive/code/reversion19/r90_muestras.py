"""Documentación de otros experimentos de activación. Inventario de mezclas, sin exportar identificadores."""
from r90_descarga import *
def meta(n):
    code='GSE'+str(int(n))
    link=geourl(n)+'matrix/'+code+'_series_matrix.txt.gz'
    p=grab(link,ROOT90/str(n)/(code+'_series_matrix.txt.gz'))
    with gzip.open(p,'rt')as f:
        out={}
        for line in f:
            if not line.startswith('!'):continue
            k,*v=next(csv.reader([line.rstrip('\r\n')],delimiter='\t'))
            out.setdefault(k[1:],[]).append(v)
    return out
def audit(n):
    m=meta(n)
    for k in ['Series_title','Sample_title','Sample_source_name_ch1','Sample_characteristics_ch1','Sample_data_processing','Sample_supplementary_file','Sample_supplementary_file_1']:
        for row in m.get(k,[]):
            if k=='Sample_characteristics_ch1' and re.search('donor|subject|genotype|individual|batch|ancestry',row[0].lower()):print(k,'agrupación',len(row),len(set(row)));continue
            print(k,len(row),len(set(row)),(row[0].split('/')[-1]if k.startswith('Sample_supplementary')else row[0])[:184],flush=True)
    if n==286488:
        print('grupo',len(m['Sample_geo_accession'][0]))
        names=[os.path.basename(v)for k,vs in m.items()if k.startswith('Sample_supplementary')for row in vs for v in row]
        print('Archivos',len(names),len(set(names)),sorted({re.sub(r'[0-9]+','N',x.split('.')[-1])for x in names})[:9])
    if n==196855:print('Títulos',m['Sample_title'][0][:12])
if __name__=='__main__':
    for n in sys.argv[1:]:audit(int(n))
