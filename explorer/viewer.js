"use strict";
(() => {
  const $ = (id) => document.getElementById(id);
  const all = (q) => [...document.querySelectorAll(q)];
  const el = (kind, cls, value) => {
    const node = document.createElement(kind);
    if (cls) node.className = cls;
    if (value !== undefined) node.textContent = value;
    return node;
  };
  const labels = {
    en: {
      methods: "Methods ↗", kicker: "Postmortem human brain tissue", title: "RNA across two atlases",
      search: "Find a gene", show: "Show", early: "Early", late: "Advanced", cell: "Cell group",
      legend: "Points show estimates. Lines show 95% confidence intervals.",
      save: "Export selection ↓", read: "How to read this comparison", coverage: "Sample sizes and coverage",
      home: "Code, data and contributions ↗", warning: "Exploratory research. These associations do not demonstrate a treatment effect.",
      units: "What is measured?", unitNote: "The contrast is a difference in log₂(0.5 + counts per million) across pathology groups, adjusted for region and covariates. Zero indicates no estimated difference. These are different people at autopsy. Disease definitions differ between cohorts.",
      multi: "Why are there two q values?", multiNote: "Local q adjusts the two-sided p values within one atlas, class and stage. Joint q tests whether an effect repeats with the same sign across atlases, adjusting for 68,583 shared combinations per stage. Intervals are pointwise. A nominal interval can exclude zero even if a corrected test fails.",
      filters: "What is missing?", filtersNote: "We required 50 nuclei per person, region and class, a unique symbol and at least two counts in half the observations. A dash means no eligible estimate. Absence of a test gives no information about whether a gene has an effect. The pooled groups overlap with the individual classes.",
      supportNote: "People may contribute several regions. The total includes the third pathology group as an adjustment indicator. Pooled inhibitory and excitatory groups are only available for Chicago. The exported table includes both individual-atlas adjustments and the shared test.",
      count: "gene labels · 421,036 tests · available offline", placeholder: "Symbol, e.g. VGF",
      advancedCompare: "Advanced pathology compared with reference", earlyCompare: "Early pathology compared with reference",
      diff: "Lower RNA    /    Higher RNA", estimate: "Estimate [95% CI]", local: "Local q", joint: "Joint q",
      more: "Show pooled groups +", less: "Hide pooled groups −", inh: "Inhibitory", exc: "Excitatory",
      noMatch: "No matching gene. Try a symbol from the list.", empty: "This label has no eligible estimates in this view.",
      noPair: "There is no matched test across both atlases in this view.",
      shared: "matched classes have the same direction.", none: "No class passes the cross-atlas test after correction.",
      uk: "Follow-up in UK tissue", ukText: "VIP neurons, AD compared with controls", people: "people",
      ukNote: "None of the six planned tests passed correction. The UK grouping differs from the atlas stages.",
      ukLink: "Read the six tests ↗", ref: "Reference", stage: "Selected stage", tested: "Genes tested",
      total: "People", measured: "Available", yes: "Yes", no: "No", one: "matched class has the same direction.",
      finding: "Joint q below 0.05 in", download: "Selected rows exported.", source: "Atlas"
    },
    es: {
      methods: "Métodos ↗", kicker: "Tejido cerebral humano de autopsias", title: "El ARN en dos atlas",
      search: "Buscar un gen", show: "Ver", early: "Temprana", late: "Avanzada", cell: "Grupo celular",
      legend: "Los puntos indican la diferencia y las líneas, su intervalo de confianza del 95 %.",
      save: "Exportar selección ↓", read: "Cómo leer la comparación", coverage: "Tamaño de los grupos y cobertura",
      home: "Código, datos y colaboración ↗", warning: "Investigación exploratoria. Estos datos no demuestran la eficacia de un tratamiento.",
      units: "Qué se mide", unitNote: "Comparamos el log₂ de las cuentas por millón más 0,5 entre grupos de patología, ajustando por región y otras variables. El cero indica que no se estima diferencia. Son personas distintas estudiadas tras fallecer. Los criterios de clasificación varían entre cohortes.",
      multi: "Por qué hay dos valores q", multiNote: "La q local corrige las pruebas bilaterales de cada atlas, clase y estadio. La q conjunta evalúa si se repite el efecto con el mismo signo en ambos atlas y corrige por 68.583 combinaciones por estadio. Cada intervalo es individual. Puede excluir el cero aunque el contraste ajustado no sea concluyente.",
      filters: "Qué falta", filtersNote: "Se exigieron 50 núcleos por persona, región y clase, un símbolo único y al menos dos cuentas en la mitad de las observaciones. Una raya indica que falta una estimación válida. No se puede deducir de ello que el gen carezca de efecto. Los grupos agregados se solapan con las clases individuales.",
      supportNote: "Una persona puede aportar varias regiones. El total incluye el tercer grupo de patología como variable de ajuste. Solo Chicago ofrece los dos grupos agregados. La descarga incluye ambos ajustes de cada atlas y la prueba conjunta.",
      count: "etiquetas de genes · 421.036 pruebas · sin conexión", placeholder: "Símbolo, p. ej. VGF",
      advancedCompare: "Patología avanzada frente al grupo de referencia", earlyCompare: "Patología temprana frente al grupo de referencia",
      diff: "Menos ARN    /    Más ARN", estimate: "Diferencia [IC 95 %]", local: "q local", joint: "q conjunta",
      more: "Ver grupos agregados +", less: "Ocultar grupos agregados −", inh: "Inhibitorias", exc: "Excitatorias",
      noMatch: "No hay coincidencias. Prueba con un símbolo de la lista.", empty: "No hay estimaciones válidas en esta vista.",
      noPair: "En esta vista no hay una prueba comparable entre los dos atlas.",
      shared: "clases comparables coinciden en el signo.", none: "Ninguna clase supera la prueba conjunta tras la corrección.",
      uk: "Comprobación en tejido británico", ukText: "Neuronas VIP, alzhéimer frente a controles", people: "personas",
      ukNote: "Ninguna de las seis pruebas previstas superó la corrección. La clasificación británica difiere de los estadios de los atlas.",
      ukLink: "Ver las seis pruebas ↗", ref: "Referencia", stage: "Estadio elegido", tested: "Genes analizados",
      total: "Personas", measured: "Disponible", yes: "Sí", no: "No", one: "clase comparable coincide en el signo.",
      finding: "q conjunta inferior a 0,05 en", download: "Selección exportada.", source: "Atlas"
    }
  };
  const root = "https://github.com/ratonxi/hacking-alzheimers/tree/main/";
  let lang = navigator.language.toLowerCase().startsWith("es") ? "es" : "en";
  let stage = "late", current = "VGF", pool = false, focusIndex = -1;
  let meta, packed, upperNames, active = [];
  const word = k => labels[lang][k];
  const num = (x, decimals=2) => x.toLocaleString(lang === "es" ? "es-ES" : "en-US",
    {minimumFractionDigits:decimals, maximumFractionDigits:decimals}).replace("-","−");
  const signed = x => Math.abs(x) < .005 && x !== 0
    ? (x < 0 ? "−" : "+") + (Math.abs(x)<.0001 ? Math.abs(x).toExponential(1).replace(".",lang==="es"?",":".") : num(Math.abs(x),4)) : (x > 0 ? "+" : "") + num(x);
  const q = x => x == null || x < 0 ? "—" : (x < .001 ? "<" + num(.001,3) : num(x,Math.abs(x-.05)<.00055?5:3));
  const className = k => ["inh","exc"].includes(k) ? word(k) : k.toUpperCase();
  const cap = x => x[0].toUpperCase()+x.slice(1);
  function decode(name) {
    const k=meta.names.indexOf(name);
    if (k<0) throw new Error("Missing symbol");
    const start=meta.offsets[k], end=meta.offsets[k+1];
    const raw=atob(packed.slice(start*60,end*60));
    const data=new DataView(Uint8Array.from(raw,c=>c.charCodeAt(0)).buffer);
    const rows=[];
    for (let j=0;j<data.byteLength;j+=45) {
      const i=data.getUint8(j);
      const [phase,atlas,cell,n,reference,cases,tests]=meta.tables[i];
      rows.push({phase,atlas,cell,n,reference,cases,tests,
        effect:data.getFloat32(j+1,true),low:data.getFloat32(j+5,true),high:data.getFloat32(j+9,true),
        p:data.getFloat64(j+13,true),local:data.getFloat64(j+21,true),all:data.getFloat64(j+29,true),
        joint:data.getFloat64(j+37,true)});
    }
    return rows;
  }
  function statusHint(s) { $("hint").textContent=s; }
  function choose(name) {
    if (!meta.names.includes(name)) { statusHint(word("noMatch")); return; }
    current=name;
    $("gene").value=name;
    hideMatches();
    statusHint("");
    const entries=decode(name);
    if (!entries.some(r=>r.phase===stage && meta.cells.indexOf(r.cell)<4)) pool=true;
    render();
  }
  function hideMatches() {
    $("matches").hidden=true;
    $("matches").replaceChildren();
    focusIndex=-1;
  }
  function suggest() {
    const text=$("gene").value.trim().toUpperCase();
    hideMatches();
    statusHint("");
    if (!text) return;
    const prefix=[], rest=[];
    for(let i=0;i<upperNames.length;i++) {
      const s=upperNames[i];
      if (s.startsWith(text)) prefix.push(i);
      else if(rest.length<8 && s.includes(text)) rest.push(i);
      if (prefix.length>=8)break;
    }
    const ids=[...prefix,...rest].slice(0,8);
    if (!ids.length) {statusHint(word("noMatch"));return;}
    ids.forEach(i=>{
      const b=el("button","",meta.names[i]);
      b.addEventListener("click",()=>choose(meta.names[i]));
      $("matches").append(b);
    });
    $("matches").hidden=false;
  }
  function submit() {
    const text=$("gene").value.trim();
    const options=all("#matches button");
    if (focusIndex>=0 && options[focusIndex]) return choose(options[focusIndex].textContent);
    const i=upperNames.indexOf(text.toUpperCase());
    if (meta.names.includes(text)) return choose(text);
    if (i>=0) return choose(meta.names[i]);
    if (text && options.length===1) return choose(options[0].textContent);
    statusHint(word("noMatch"));
  }
  function keydown(e) {
    if (e.key==="Escape") {hideMatches();statusHint("");return;}
    if (e.key==="Enter") {e.preventDefault();submit();return;}
    if (!["ArrowDown","ArrowUp"].includes(e.key)) return;
    e.preventDefault();
    if ($("matches").hidden) suggest();
    const choices=all("#matches button");
    if (!choices.length) return;
    focusIndex=focusIndex<0 ? (e.key==="ArrowUp"?choices.length-1:0) :
      (focusIndex+(e.key==="ArrowDown"?1:-1)+choices.length)%choices.length;
    choices.forEach((b,i)=>b.classList.toggle("chosen",i===focusIndex));
    statusHint(choices[focusIndex].textContent);
  }
  function tableCell(cls,text,role="cell") {
    const n=el("div",cls,text);
    n.setAttribute("role",role);
    return n;
  }
  const pos=(val,limit)=>(50+val*50/limit)+"%";
  function labelAxis(max) {
    const x=Math.pow(10, Math.floor(Math.log10(Math.max(.01,max))));
    return [1,1.5,2,2.5,3,4,5,6,8,10].map(v=>x*v).find(v=>v>=max) || x*10;
  }
  function drawCell(cell, limit) {
    const row=el("div","cellrow");
    row.setAttribute("role","row");
    const bars=tableCell("bars");
    bars.setAttribute("aria-hidden","true");
    const values=tableCell("slot numbers");
    const qs=tableCell("slot qs");
    const joint=tableCell("slot qs");
    for (let i=0;i<5;i++) {
      const line=el("span","guide"+(i===2?" zero":""));
      line.style.left=25*i+"%";
      bars.append(line);
    }
    const items=["seattle","chicago"].map(a=>active.find(v=>v.cell===cell&&v.atlas===a));
    const both=items.every(Boolean);
    items.forEach((v,i)=>{
      const atlas=i?"chicago":"seattle";
      const label=el("div",atlas);
      const local=el("span",v?"":"dim",v?q(v.local):"—");
      if (v) {
        const y=i===0?"31.2%":"68.8%";
        const mark=el("span","mark "+atlas);
        const point=el("span","dot "+atlas);
        mark.style.left=pos(v.low,limit);
        mark.style.width=(v.high-v.low)*50/limit+"%";
        point.style.left=pos(v.effect,limit);
        mark.style.top=point.style.top=y;
        bars.append(mark,point);
        label.append(el("b","",signed(v.effect)),el("em","","["+num(v.low)+(lang==="es"?" a ":", ")+num(v.high)+"]"));
        label.setAttribute("aria-label",cap(atlas)+" "+label.textContent);
      } else {
        label.append(el("span","dim",cap(atlas)+" —"));
      }
      local.setAttribute("aria-label",cap(atlas)+" "+word("local")+" "+local.textContent);
      values.append(label);
      qs.append(local);
    });
    joint.textContent=both?q(items[0].joint):"—";
    row.append(tableCell("classname",className(cell),"rowheader"),bars,values,qs,joint);
    return row;
  }
  function draw() {
    const chart=$("chart");
    const hdr=el("div","hdr");
    hdr.setAttribute("role","row");
    [["", "cell"],["measure","diff"],["esthead","estimate"],["","local"],["","joint"]].forEach(([cls,key])=>{
      hdr.append(tableCell(cls,word(key),"columnheader"));
    });
    chart.replaceChildren(hdr);
    if (!active.length) { chart.append(el("div","empty",word("empty")));return; }
    const lim=labelAxis(Math.max(...active.flatMap(r=>[Math.abs(r.low),Math.abs(r.high)])));
    meta.cells.filter(c=>active.some(v=>v.cell===c)).forEach(c=>chart.append(drawCell(c,lim)));
    const bottom=el("div","axis"), ticks=el("div","tickline");
    bottom.setAttribute("aria-hidden","true");
    for(let i=-2;i<=2;i++) {
      const tick=el("span",i%2?"minor":"",i?num(i*lim/2,lim<.15?3:(lim<1||lim%2!==0?2:1)):"0");
      tick.style.left=pos(i*lim/2,lim);
      ticks.append(tick);
    }
    bottom.append(el("span"),ticks);
    chart.append(bottom);
  }
  function notes() {
    const pairs=active.filter(r=>r.joint>=0&&r.atlas==="seattle");
    const same=pairs.filter(r=>r.effect*active.find(t=>t.cell===r.cell&&t.atlas==="chicago").effect>0);
    const passed=pairs.filter(r=>r.joint<.05);
    const node=$("readout");
    node.replaceChildren();
    if (!pairs.length) node.textContent=word("noPair");
    else {
      const summary=lang==="es" ? same.length+" de "+pairs.length : same.length+" of "+pairs.length;
      const lead=el("b","",summary+" "+word(pairs.length===1?"one":"shared")+" ");
      node.append(lead,document.createTextNode(passed.length?
        word("finding")+" "+passed.map(r=>className(r.cell)).join(", ")+".":word("none")));
    }
    const uk=$("uk");
    const test=meta.uk.find(t=>t[0]===current);
    uk.hidden=!test || stage!=="late";
    if(!uk.hidden) {
      const link=el("a","",word("ukLink"));
      link.rel="noopener";link.target="_blank";link.href=root+"studies/uk-temporal";
      uk.replaceChildren(el("strong","",word("uk")+" · "),document.createTextNode(
        word("ukText")+" ("+test[1]+" "+word("people")+") "+signed(test[2])+" ["+
        num(test[3])+(lang==="es"?" a ":", ")+num(test[4])+"], p Holm = "+q(test[5])+". "+word("ukNote")+" "),link);
    }
  }
  function support() {
    const table=el("table"), head=el("thead"), first=el("tr");
    ["cell","source","total","ref","stage","tested","measured"].forEach(k=>first.append(el("th","",word(k))));
    head.append(first);
    const body=el("tbody");
    const found=decode(current);
    for(const [phase,atlas,cell,n,reference,cases,tests] of meta.tables) {
      if(phase!==stage) continue;
      const r=el("tr");
      const available=found.some(v=>v.cell===cell && v.phase===stage && v.atlas===atlas);
      [className(cell),cap(atlas),n,reference,cases,num(tests,0),word(available?"yes":"no")].forEach(v=>r.append(el("td","",v)));
      body.append(r);
    }
    table.append(head,body);
    $("support").replaceChildren(table);
  }
  function render() {
    document.documentElement.lang=lang;
    document.title=current+" · Hacking Alzheimer's";
    all("[data-i]").forEach(n=>n.textContent=word(n.dataset.i));
    all("[data-stage]").forEach(b=>b.setAttribute("aria-pressed",b.dataset.stage===stage));
    all("[data-lang]").forEach(b=>b.setAttribute("aria-pressed",b.dataset.lang===lang));
    all("#examples button").forEach(b=>b.setAttribute("aria-pressed",b.textContent===current));
    $("deck").textContent=num(meta.names.length,0)+" "+word("count");
    $("gene").placeholder=word("placeholder");
    $("selected").textContent=current;
    $("subtitle").textContent=word(stage==="late"?"advancedCompare":"earlyCompare");
    $("pool").setAttribute("aria-expanded",pool);
    $("pool").textContent=word(pool?"less":"more");
    const results=decode(current).filter(v=>v.phase===stage);
    $("pool").hidden=!results.some(v=>meta.cells.indexOf(v.cell)>=4);
    active=results.filter(v=>pool||meta.cells.indexOf(v.cell)<4);
    $("save").disabled=active.length===0;
    draw();
    notes();
    support();
  }
  function download() {
    const header=["gene","stage","atlas","cell","people","reference","selected_stage","estimate",
                  "low","high","p","q_local","q_screen","q_conjunction"];
    const tsv=[header,...active.map(v=>[current,v.phase,v.atlas,v.cell,v.n,v.reference,v.cases,
      ...[v.effect,v.low,v.high].map(x=>x.toPrecision(6)),v.p,v.local,v.all,v.joint<0?"NA":v.joint])]
      .map(row=>row.join("\t")).join("\n")+"\n";
    const url=URL.createObjectURL(new Blob([tsv],{type:"text/tab-separated-values;charset=UTF-8"}));
    const a=el("a");
    a.href=url;
    a.download=current.replace(/[^A-Za-z0-9._-]/g,"_")+"_"+stage+".tsv";
    document.body.append(a);a.click();a.remove();
    setTimeout(()=>URL.revokeObjectURL(url),2000);
    statusHint(word("download"));
  }
  try {
    meta=JSON.parse($("meta").textContent);
    packed=$("records").textContent;
    if (packed.length!==421036*60 || meta.offsets.at(-1)!==421036 || meta.tables.length!==20) {
      throw new Error("Dataset integrity");
    }
    upperNames=meta.names.map(s=>s.toUpperCase());
    all("[data-stage]").forEach(b=>b.addEventListener("click",()=>{
      stage=b.dataset.stage;statusHint("");render();
    }));
    all("[data-lang]").forEach(b=>b.addEventListener("click",()=>{
      lang=b.dataset.lang;statusHint("");render();
    }));
    $("pool").addEventListener("click",()=>{pool=!pool;statusHint("");render();});
    $("save").addEventListener("click",download);
    $("submit").addEventListener("click",submit);
    $("gene").addEventListener("input",suggest);
    $("gene").addEventListener("keydown",keydown);
    $("gene").addEventListener("focus",()=>{ $("gene").select(); });
    all("#examples button").forEach(b=>b.addEventListener("click",()=>choose(b.textContent)));
    document.addEventListener("click",e=>{ if (!e.target.closest(".box")) hideMatches(); });
    document.addEventListener("focusin",e=>{if(!e.target.closest(".box")) hideMatches();});
    choose(current);
    document.querySelector("main").hidden=false;
  } catch(e) {
    $("error").textContent="The data could not be opened. Please download the complete file. / No se pudieron abrir los datos. Descarga el archivo completo.";
    $("error").hidden=false;
    console.error(e);
  }
})();
