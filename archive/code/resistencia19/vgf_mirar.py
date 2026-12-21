from mapa_columnas import *
def xfile(i):
 return D/'literatura'/f'js2c00341_si_{i+2:03d}.xlsx'
def book(j,i=1):
 with zipfile.ZipFile(xfile(j)) as c:
  return pd.DataFrame(rows(c,i,shared(c))).fillna('')
if __name__=='__main__':
 for j in [1,3,6,8,9,10,11,12,13,14]:
  with zipfile.ZipFile(xfile(j)) as f:
   sheets=ET.fromstring(f.read('xl/workbook.xml')).findall('.//{*}sheet')
   print('hoja',j,[(a.get('name'),f.getinfo(f'xl/worksheets/sheet{i}.xml').file_size) for i,a in enumerate(sheets,1)][:9])
   rr=list(islice(rows(f,1,shared(f)),2))
   print([str(list(t.values())[:10])[:192] for t in rr],len(rr[0]))
