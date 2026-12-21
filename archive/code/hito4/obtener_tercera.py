from obtener import *
if __name__=='__main__':
 keep=json.loads((P/'cohorte.json').read_text())
 batch([t for t in list_s3() if t[0].split('/')[1] in keep and '/ses-wave3/' in t[0] and t[0].endswith(('_bold.json','_bold.nii.gz'))],10)
