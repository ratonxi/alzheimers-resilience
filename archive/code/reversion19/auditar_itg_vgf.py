"""Independent, minimal audit of a spatial VGF observation. Python 3.10+ and numpy, scipy, openpyxl.
Run with no arguments to use local files in ./fuentes. Add --download to fetch public books by SHA-256.
No donor labels, individual values or private credentials are returned or required.
"""
import argparse
import csv
import hashlib
import io
import math
from pathlib import Path
import urllib.request
import numpy as np
from openpyxl import load_workbook
from scipy import stats

BOOKS={
 2026:("PMC13871843.1","13195_2026_2187_MOESM5_ESM.xlsx","df70f5b9aad406ad5a320a3cc0f9ada4bcf5eb630624c0c9f759e4caa91731eb"),
 2025:("PMC11742868.1","401_2025_2844_MOESM10_ESM.xlsx","da46728a666766b66fc05ba1e7bc3aded5bcbb6e17683bf7856df4f61762385d")
}
AC={"VGF":"O15240","NPTXR":"O95502","SCG2":"P13521","SCG5":"P05408-2","CHGB":"P05060","SCG3":"Q8WXD2","CHGA":"P10645"}
THREE=["CHGB","SCG2","SCG5"]
FIVE=THREE+["CHGA","SCG3"]

def book(root, year, fetch):
    pmc,name,sha=BOOKS[year]
    fn=root/name
    if not fn.exists() and fetch:
        url="https://pmc-oa-opendata.s3.amazonaws.com/"+pmc+"/"+name
        with urllib.request.urlopen(url,timeout=90) as reply:
            data=reply.read(25000000)
        if hashlib.sha256(data).hexdigest()!=sha:
            raise ValueError("Cambió la huella de "+name)
        root.mkdir(parents=True,exist_ok=True)
        with fn.open("xb") as f:f.write(data)
    data=fn.read_bytes()
    if hashlib.sha256(data).hexdigest()!=sha:
        raise ValueError("Verificar versión de "+name)
    return load_workbook(io.BytesIO(data),data_only=True,read_only=True)

def numeric(v):
    try:return float(v)
    except (TypeError,ValueError):return float("nan")

def temporal(wb):
    tables=[wb["Supplementary Table "+str(i)].iter_rows(min_row=2,values_only=True) for i in (1,2)]
    meta,proteins=tables
    header=list(next(meta))
    diagnosis={}
    for values in meta:
        row=dict(zip(header,values))
        if "Proteomics" in str(row["Analysis Performed"]):
            cid=str(row["Case ID"])
            assert cid not in diagnosis
            diagnosis[cid]=row["Group"]
    assert len(diagnosis)==151
    header=list(next(proteins))
    col={}
    for i,name in enumerate(header):
        if not isinstance(name,str) or name.count("__")!=2:continue
        group,kind,cid=name.split("__")
        assert diagnosis[cid]==group and kind in ("p","np") and (cid,kind) not in col
        col[cid,kind]=i
    assert len(col)==240
    accessions=[];matrix=[]
    for row in proteins:
        if row[0] is None:continue
        accessions.append(row[0])
        matrix.append([numeric(x) for x in row])
    matrix=np.asarray(matrix)
    assert len(set(accessions))==len(accessions)==3175
    def block(group):
        ids=[key for key,dx in diagnosis.items() if dx==group]
        sites=["p","np"] if group!="Control" else ["np","np"]
        return np.stack([matrix[:,[col[key,s] for key in ids]].T for s in sites],axis=1)
    groups={k:block(k) for k in ("AD","MCI","Control")}
    assert [len(x) for x in groups.values()]==[53,36,62]
    return accessions,groups

def second(wb):
    # Table D. The 2025 tables at indices 3 and 4 include the same original values.
    it=wb.worksheets[3].iter_rows(min_row=2,values_only=True)
    names=list(next(it))
    tags=["DS","EOAD","LOAD","Control"]
    indices={}
    for k in tags:
        f=[]
        for site in ("Plaque","Non-plaque"):
            suffix="Non-plaque" if k=="Control" else site
            f.append([names.index(k+"_"+str(i)+" "+suffix) for i in range(1,21)])
        indices[k]=np.asarray(f).T
    acc=[];matrix=[]
    for row in it:
        val=row[names.index("Uniprot ID")]
        if not val:continue
        acc.append(val);matrix.append([numeric(item) for item in row])
    assert len(acc)==len(set(acc))==1995
    groups={k:np.asarray(matrix).T[index] for k,index in indices.items()}
    groups["Total"]=np.concatenate([groups[k] for k in tags[:3]])
    return acc,groups

def geomean(x,axis=0):
    return np.exp(np.mean(np.log(x),axis=axis))

def bounds(x,y,anchor):
    """x_i,k = max target/ref in AD, y_j,k = min target/ref in MCI.
    Positive arbitrary sample-specific concentration factors cancel from each site ratio.
    A common nonnegative mixture across references is bounded using a reference anchor.
    """
    base=y[:,anchor:anchor+1]
    vertex_g=geomean(x)/geomean(y)
    vertex_a=x.mean(0)/y.mean(0)
    upper_g=geomean(x)/geomean(base)*(base/y).mean(0)
    upper_a=x.mean(0)*(base**2/y).mean(0)/(base.mean()**2)
    assert (upper_g+1e-10>=vertex_g).all() and (upper_a+1e-10>=vertex_a).all()
    return vertex_g.max(),upper_g.max(),vertex_a.max(),upper_a.max()

def compare(names,data,year,g1,g0):
    a=data[g1];b=data[g0]
    group=str(year)+" "+g1+" / "+g0
    out=[]
    def add(test,value):
        out.append((group,test,float(value)))
    for gene in ["VGF","NPTXR"]:
        j=names.index(AC[gene])
        x=a[:,:,j];y=b[:,:,j]
        assert np.isfinite(x).all() and np.isfinite(y).all()
        add(gene+" n casos",len(x));add(gene+" n comparadores",len(y))
        for letter,z in [("A",x),("B",y)]:
            if not np.any(z[:,0]-z[:,1]):continue
            add(gene+" "+letter+" mas en placa",np.sum(z[:,0]>z[:,1]))
            add(gene+" "+letter+" diferencia local %",100*(2**np.mean(z[:,0]-z[:,1])-1))
        m=x.max(axis=1);n=y.min(axis=1)
        add(gene+" limite geometrico %",100*(2**(m.mean()-n.mean())-1))
        add(gene+" limite aritmetico %",100*((2**m).mean()/(2**n).mean()-1))
        add(gene+" probabilidad orden pares",np.mean(m[:,None]<n))
        t=stats.ttest_ind(m,n,equal_var=False)
        add(gene+" p Welch log extremos",t.pvalue)
        add(gene+" p Mann Whitney extremos",stats.mannwhitneyu(m,n).pvalue)
    for targets in [THREE,FIVE]:
        j=[names.index(AC[t]) for t in (["VGF"]+targets)]
        def sides(table,low):
            v=table[:,:,j]
            v=v[np.isfinite(v).all(axis=(1,2))]
            r=np.exp2(v[:,:,0:1]-v[:,:,1:])
            return r.min(1) if low else r.max(1)
        x=sides(a,False);y=sides(b,True)
        tag="G"+str(len(targets))+" "
        add(tag+"n casos",len(x));add(tag+"n comparadores",len(y))
        result=np.array([bounds(x,y,k) for k in range(len(targets))])
        g,ug,h,uh=result.min(0)
        if year==2026 and g0=="MCI":
            assert math.isclose(ug,g,rel_tol=1e-10)
            if targets==THREE:assert math.isclose(uh,h,rel_tol=1e-10)
        add(tag+"vertice geometrico %",100*(g-1))
        add(tag+"limite geometrico %",100*(ug-1))
        add(tag+"vertice aritmetico %",100*(h-1))
        add(tag+"limite aritmetico %",100*(uh-1))
        add(tag+"orden cualquier referencia",np.mean((x[:,None,:]<y).all(2)))
        for k,r in enumerate(targets):
            add(tag+"vertice "+r+" %",100*(geomean(x[:,k])/geomean(y[:,k])-1))
    return out

def screen(names,groups):
    # Recompute the exploratory intersection-union test from group sizes, SD and t distributions.
    x=groups["AD"];y=groups["MCI"]
    results=[]
    for j,key in enumerate(names):
        a=x[:,:,j];b=y[:,:,j]
        a=a[np.isfinite(a).all(1)];b=b[np.isfinite(b).all(1)]
        if len(a)<.8*len(x) or len(b)<.8*len(y):continue
        def enrichment(t):
            d=t[:,0]-t[:,1]
            return stats.t.sf(d.mean()/d.std(ddof=1)*math.sqrt(len(d)),len(d)-1)
        high=a.max(1);low=b.min(1)
        se=math.sqrt(high.var(ddof=1)/(len(high)-1)+low.var(ddof=1)/(len(low)-1))
        p=stats.t.cdf((high.mean()-low.mean())/se,len(high)+len(low)-2)
        results.append((min(1.,2*max(p,enrichment(a),enrichment(b))),key))
    results.sort()
    size=len(results)
    out=[("Proteoma","Universo",size),("Proteoma","Superan Bonferroni",sum(p*size<.05 for p,_ in results))]
    for gene in ["VGF","NPTXR"]:
        pos=next(i for i,(_,a) in enumerate(results) if a==AC[gene])
        p=results[pos][0]
        out.extend([("Proteoma",gene+" puesto",pos+1),("Proteoma",gene+" p interseccion bilateral",p),
                   ("Proteoma",gene+" Bonferroni",min(1.,p*size))])
    return out

def audit(root,fetch=False):
    a=book(root,2026,fetch)
    names,groups=temporal(a);a.close()
    out=screen(names,groups)
    for g1,g0 in [("AD","MCI"),("AD","Control"),("MCI","Control")]:
        out+=compare(names,groups,2026,g1,g0)
    b=book(root,2025,fetch)
    names,groups=second(b);b.close()
    for g in ["LOAD","EOAD","DS","Total"]:
        out+=compare(names,groups,2025,g,"Control")
    return out

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("fuentes",nargs="?",type=Path,default=Path("fuentes"))
    p.add_argument("--download",action="store_true")
    p.add_argument("--salida",type=Path)
    opt=p.parse_args()
    values=audit(opt.fuentes,opt.download)
    lines=[(group,test,format(value,".12g")) for group,test,value in values]
    if opt.salida:
        with opt.salida.open("w",encoding="utf-8",newline="") as s:
            w=csv.writer(s,delimiter="\t",lineterminator="\n")
            w.writerow(["estudio","medida","estimacion"]);w.writerows(lines)
    for group,test,value in lines:
        if group in ("Proteoma","2026 AD / MCI"):print(group,test,value,sep="\t")
