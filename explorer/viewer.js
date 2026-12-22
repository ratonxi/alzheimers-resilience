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
  const copy = {
    brain:{en:{},es:{}},
    culture:{
      en:{
        kicker:"Human neuronal cultures",title:"RNA after stimulation",
        count:"symbols · 301,928 comparisons · offline",filters:"Which cells enter?",
        filtersNote:"GABA and Glut use five RNA markers. The two NEFM rows subdivide Glut by detection of NEFM, which can reflect depth. A dash means no supported comparison. No missing result is treated as zero.",
        units:"What is measured?",unitNote:"Change in log₂(0.5 + counts per million) in matched culture pools, later minus earlier. Intervals use a paired t test. The up count is the number of positive changes. Its denominator includes ties. Several pools share a batch and there is no matched untreated sample at each later time.",
        multi:"Which correction?",multiNote:"Local q adjusts within a class and interval. The three-experiment q uses 70,355 tests. It takes the largest p value of the three if all signs match, or 1 otherwise, then corrects across the full set. These are exploratory tests. The same 4G preparation contributes to both class comparisons.",
        legend:"Points and 95% intervals across paired pools in the new experiment.",
        supportNote:"At least 50 nuclei in each sample and paired times from the same pool. Five experimental batches. The 4G and FPKM studies use different scales and time points. Results across studies are compared by direction, without treating their estimates as interchangeable.",
        countHow:"Change between",timeWord:"and",hoursWord:"hours",up:"Up / pools",group:"Group",positive:"higher",glut:"Glut",gaba:"GABA",
        nefm_detected:"Glut · NEFM+",nefm_undetected:"Glut · NEFM−",measured:"This gene",pools:"Pools",
        testTitle:"Does it repeat in the other two experiments?",contrast:"3-study q",different:"Directions differ",concordant:"Same direction",direction:"Direction",
        sharedLead:"Same direction across all three experiments in",under:"Joint q below 0.05 in",
        emptyTriple:"The three-study comparison is unavailable for this interval or gene.",
        sameSize:"classes.",shareNote:"The first two columns use other RNA scales. Use the signs to compare the direction of change.",
        earlyLink:"One hour, 45 minutes and one hour, respectively.",lateLink:"Four, four and six hours, respectively.",
        mark:"Marker-defined classes only. No observation here measures memory."
      },
      es:{
        kicker:"Cultivos de neuronas humanas",title:"El ARN tras el estímulo",
        count:"símbolos · 301.928 comparaciones · sin conexión",filters:"Qué células entran",
        filtersNote:"Las clases GABA y Glut se asignan con cinco marcadores de ARN. Subdividimos Glut según detectemos NEFM o no. Esto puede depender de la profundidad de lectura. Una raya indica que falta una comparación válida. Los valores ausentes no se sustituyen por cero.",
        units:"Qué se mide",unitNote:"Cambio del log₂ de las cuentas por millón más 0,5, del momento inicial al final, en las mismas mezclas de cultivos. Los intervalos usan una prueba t apareada. La columna de aumentos incluye en el denominador las mezclas con empate. Varias mezclas comparten lote y falta un control sin estímulo para cada tiempo.",
        multi:"Qué significa cada corrección",multiNote:"La q local corrige dentro de una clase e intervalo. La q de tres estudios toma la p más alta de los tres cuando coinciden los signos o 1 si discrepan, y corrige sobre las 70.355 comparaciones. Son pruebas exploratorias. Se reutiliza el estudio 4G para ambas clases.",
        legend:"Puntos e intervalos del 95 % para los cambios entre mezclas emparejadas del nuevo experimento.",
        supportNote:"Se exigen 50 núcleos por muestra. Los tiempos se comparan dentro de cada mezcla. Hay cinco lotes experimentales. Los estudios 4G y FPKM usan otras escalas y tiempos. Para comparar los tres conviene fijarse en la dirección del cambio.",
        countHow:"Cambio entre",timeWord:"y",hoursWord:"horas",up:"Suben / total",group:"Grupo",positive:"suben",glut:"Glut",gaba:"GABA",
        nefm_detected:"Glut · NEFM+",nefm_undetected:"Glut · NEFM−",measured:"Este gen",pools:"Mezclas",
        testTitle:"¿Se repite en los otros dos experimentos?",contrast:"q de los tres",different:"Signos distintos",concordant:"Mismo signo",direction:"Dirección",
        sharedLead:"Clases con el mismo signo en los tres estudios",under:"Con q conjunta inferior a 0,05",
        emptyTriple:"No hay comparación de los tres estudios para este intervalo o gen.",
        sameSize:"clases.",shareNote:"Las dos primeras columnas usan otras escalas de ARN. Compara los signos. Las magnitudes no son equivalentes.",
        earlyLink:"Una hora, 45 minutos y una hora, respectivamente.",lateLink:"Cuatro, cuatro y seis horas, respectivamente.",
        mark:"Clases seleccionadas por marcadores. Aquí no se mide la memoria."
      }
    },
    loss:{
      en:{
        kicker:"Measurement control",title:"Same cells, fewer molecules",
        intro:"Keep 1,101,079 neuronal nuclei fixed. Change the chance of reading each RNA molecule already observed.",
        retain:"Chance of retaining each molecule",chartTitle:"Which nuclei still pass?",chartSub:"Share of each original class that meets the marker rule",
        before:"Original",after:"Expected",group:"Class",units:"Why can a count rise?",
        unitNote:"A nucleus needs two supporting molecules and none from the opposing class. With two supporting and one opposing molecule it starts out excluded. At half depth, one of eight possible outcomes retains both supporting molecules and loses the single opposing one.",
        multi:"What stays fixed?",multiNote:"The same nuclei, original class labels and initial quality filter are used at every setting. Each molecule is kept independently with the chosen probability. Only the marker rule is reevaluated. This is a calculation of expected counts.",
        filters:"What is the ratio?",filtersNote:"For each person, divide the expected inhibitory count by the expected excitatory count after adding half a nucleus to each. Calculate each change on the log₂ scale and transform the average back to a relative change. Each person has equal weight.",
        legend:"The bars use the same 0 to 100% scale for every group.",ratio:"Change in the apparent inhibitory to excitatory ratio",
        ukName:"UK",chiName:"Chicago",inc:"people with an increase",lost:"Leave",gained:"Enter",labelled:"Labelled",
        supportNote:"Counts are expectations rounded individually. The bars use all labelled nuclei as denominators. The ratios include only people with at least 50 labelled nuclei of each class and are averaged per person. Do not divide pooled counts to reconstruct the ratios.",
        coverage:"Counts entering and leaving the selection",read:"How the model works",
        fixed:"No neurons were added or removed.",fixedNote:"Changing how many molecules are read can alter which nuclei pass a filter. This does not estimate actual neuronal loss in Alzheimer's disease.",
        warning:"Simulation of RNA detection. No diagnostic or treatment conclusions."
      },
      es:{
        kicker:"Control de medición",title:"Mismas células, menos lecturas",
        intro:"Mantenemos fijos 1.101.079 núcleos neuronales. Cambia la probabilidad de leer cada molécula de ARN ya observada.",
        retain:"Probabilidad de leer cada molécula",chartTitle:"¿Qué núcleos pasan el filtro?",chartSub:"Porcentaje de cada clase original que cumple la regla de marcadores",
        before:"Inicial",after:"Esperado",group:"Clase",units:"Por qué puede subir un recuento",
        unitNote:"Un núcleo necesita dos moléculas a favor y ninguna de la clase opuesta. Con dos a favor y una en contra empieza excluido. Si leemos cada molécula con un 50 % de probabilidad, uno de los ocho resultados conserva las dos a favor y pierde la única en contra.",
        multi:"Qué mantenemos fijo",multiNote:"Los mismos núcleos, sus etiquetas originales y el filtro de calidad inicial. Cada molécula se conserva por separado con la probabilidad elegida. Solo se vuelve a evaluar el filtro de marcadores. Calculamos recuentos esperados.",
        filters:"Cómo calculamos la razón",filtersNote:"Para cada persona dividimos el número esperado de núcleos inhibitorios por el de excitatorios, sumando media unidad a los dos. Calculamos el cambio en log₂ y transformamos la media a variación relativa. Cada persona tiene el mismo peso.",
        legend:"Todas las barras comparten la escala del 0 al 100 %.",ratio:"Cambio en la razón aparente de inhibitorias frente a excitatorias",
        ukName:"Reino Unido",chiName:"Chicago",inc:"personas con aumento",lost:"Salen",gained:"Entran",labelled:"Etiquetados",
        supportNote:"Los recuentos esperados se redondean por separado. Las barras incluyen todos los núcleos etiquetados. Las razones incluyen solo personas con al menos 50 núcleos de cada clase, dando el mismo peso a cada persona. No se pueden recuperar dividiendo los totales.",
        coverage:"Cuántos núcleos entran y salen del recuento",read:"Cómo funciona el modelo",
        fixed:"No hemos añadido ni quitado neuronas.",fixedNote:"Leer menos moléculas puede cambiar qué núcleos pasan un filtro. Este control no estima la pérdida real de neuronas en el alzhéimer.",
        warning:"Simulación de la detección de ARN. Sin conclusiones diagnósticas ni terapéuticas."
      }
    }
  };
  Object.assign(labels.es,{brain:"Tejido adulto",culture:"Cultivos",loss:"Medición",jump:"Ver en",ambiguous:"Hay varias etiquetas con ese nombre. Elige la coincidencia exacta."});
  Object.assign(labels.en,{brain:"Adult tissue",culture:"Cultures",loss:"Measurement",jump:"View in",ambiguous:"Multiple labels match. Choose the exact spelling from the list."});
  const root = "https://github.com/ratonxi/alzheimers-resilience/tree/v0.4.1/";
  let lang = navigator.language.toLowerCase().startsWith("es") ? "es" : "en";
  let stage = "late", current = "VGF", pool = false, focusIndex = -1;
  let meta, packed, assays, upperNames, symbols, active = [];
  let view="brain", period="0_6", rate=50;
  const word = k => copy[view][lang][k] || labels[lang][k];
  const num = (x, decimals=2) => x.toLocaleString(lang === "es" ? "es-ES" : "en-US",
    {minimumFractionDigits:decimals, maximumFractionDigits:decimals}).replace("-","−");
  const signed = x => Math.abs(x) < .005 && x !== 0
    ? (x < 0 ? "−" : "+") + (Math.abs(x)<.0001 ? Math.abs(x).toExponential(1).replace(".",lang==="es"?",":".") : num(Math.abs(x),4)) : (x > 0 ? "+" : "") + num(x);
  const q = x => x == null || x < 0 ? "—" : (x < .001 ? "<" + num(.001,3) : num(x,Math.abs(x-.05)<.00055?5:3));
  const className = k => ["inh","exc"].includes(k) ? word(k) : k.toUpperCase();
  const cap = x => x[0].toUpperCase()+x.slice(1);
  function decode(name) {
    const k=meta.names.indexOf(name);
    if (k<0) return [];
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
    if (!symbols.includes(name)) { statusHint(word("noMatch")); return; }
    current=name;
    $("gene").value=name;
    hideMatches();
    statusHint("");
    const entries=decode(name);
    if (entries.length && !entries.some(r=>r.phase===stage && meta.cells.indexOf(r.cell)<4)) pool=true;
    if (view==="brain" && !entries.length) view="culture";
    const inCulture=cultureRows(name);
    if (view==="culture" && !inCulture.length) view="brain";
    if (view==="culture" && !inCulture.some(r=>r.interval===period)) period=inCulture[0].interval;
    if (view==="brain" && !entries.some(r=>r.phase===stage)) stage=entries[0].phase;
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
      const b=el("button","",symbols[i]);
      b.addEventListener("click",()=>choose(symbols[i]));
      $("matches").append(b);
    });
    $("matches").hidden=false;
  }
  function submit() {
    const text=$("gene").value.trim();
    const options=all("#matches button");
    if (focusIndex>=0 && options[focusIndex]) return choose(options[focusIndex].textContent);
    const i=upperNames.indexOf(text.toUpperCase());
    if (symbols.includes(text)) return choose(text);
    if (i>=0 && upperNames.lastIndexOf(text.toUpperCase())!==i) {statusHint(word("ambiguous"));return;}
    if (i>=0) return choose(symbols[i]);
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
    addAxis(chart,lim);
  }
  function addAxis(chart,lim) {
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
    for (const tr of body.rows) [...tr.cells].forEach((td,i)=>{td.dataset.caption=first.cells[i].textContent;});
    $("support").replaceChildren(table);
  }
  function cultureRows(name) {
    const m=meta.culture,k=m.names.indexOf(name);
    if(k<0)return [];
    const raw=atob(assays.slice(m.offsets[k],m.offsets[k+1]));
    const d=new DataView(Uint8Array.from(raw,c=>c.charCodeAt(0)).buffer);
    const out=[];
    let j=0;
    while(j<d.byteLength) {
      const flags=d.getUint8(j),idx=flags&127;
      const [group,interval,n,tests,t]=m.tables[idx];
      const effect=d.getFloat32(j+8,true),se=d.getFloat32(j+12,true);
      const entry={group,interval,n,tests,effect,se,low:effect-t*se,high:effect+t*se,
        up:d.getUint8(j+1),down:d.getUint8(j+2),quartile:d.getUint8(j+3),baseline:d.getFloat32(j+4,true),
        p:d.getFloat64(j+16,true),local:d.getFloat64(j+24,true),screen:d.getFloat64(j+32,true)};
      j+=42;
      if(flags&128) {
        const bits=d.getUint8(j);
        if(d.getUint8(j+1)!==idx)throw new Error("Culture table");
        entry.triple={same:!!(bits&1),lines:!!(bits&2),baseline:!!(bits&4),
          first:d.getFloat32(j+2,true),second:d.getFloat32(j+6,true),
          p:d.getFloat64(j+10,true),local:d.getFloat64(j+18,true),screen:d.getFloat64(j+26,true)};
        j+=36;
      }
      out.push(entry);
    }
    if(j!==d.byteLength)throw new Error("Incomplete culture block");
    return out;
  }
  function simpleTable(headers,rows,cls="") {
    const table=el("table",cls),head=el("thead"),top=el("tr"),body=el("tbody");
    for(const v of headers)top.append(el("th","",v));
    head.append(top);
    for(const source of rows) {
      const row=el("tr");
      source.forEach((v,i)=>{
        const field=el(i?"td":"th","",v);
        if(!i)field.scope="row";
        else field.dataset.caption=headers[i];
        row.append(field);
      });
      body.append(row);
    }
    table.append(head,body);
    return table;
  }
  function drawCulture(){
    const available=cultureRows(current);
    active=available.filter(r=>r.interval===period);
    $("save").disabled=!active.length;
    const chart=$("chart"),foot=$("special"),read=$("readout");
    chart.replaceChildren();foot.replaceChildren();read.replaceChildren();
    const [before,after]=period.split("_");
    $("subtitle").textContent=word("countHow")+" "+before+" "+word("timeWord")+" "+after+" "+word("hoursWord");
    $("uk").hidden=true;
    foot.hidden=true;
    $("support").replaceChildren(simpleTable(["group","pools","tested","measured"].map(word),
      meta.culture.tables.filter(t=>t[1]===period).map(([g,,size,tests])=>
        [word(g),size,num(tests,0),word(active.some(v=>v.group===g)?"yes":"no")])));
    if(!active.length) {
      chart.append(el("div","empty",word("empty")));
      read.textContent=word("emptyTriple");
      if(!available.length && meta.names.includes(current))jumpTo("brain");
      else if(available.length) {
        const interval=available[0].interval;
        const b=el("button","plain",word("show")+" "+interval.replace("_","–")+" h");
        b.addEventListener("click",()=>{period=interval;render();});
        read.append(document.createTextNode(" "),b);
      }
      return;
    }
    const header=el("div","hdr");
    header.setAttribute("role","row");
    [["", "group"],["measure","diff"],["esthead","estimate"],["","up"],["","local"]].forEach(([cls,key])=>{
      header.append(tableCell(cls,word(key),"columnheader"));
    });
    chart.append(header);
    const limit=labelAxis(Math.max(...active.flatMap(r=>[Math.abs(r.low),Math.abs(r.high)])));
    for(const item of active) {
      const row=el("div","cellrow response");
      row.setAttribute("role","row");
      const bars=tableCell("bars");
      bars.setAttribute("aria-hidden","true");
      for(let i=0;i<5;i++){
        const guide=el("span","guide"+(i===2?" zero":""));
        guide.style.left=25*i+"%";bars.append(guide);
      }
      const mark=el("span","mark seattle"),point=el("span","dot seattle");
      mark.style.left=pos(item.low,limit);
      mark.style.width=(item.high-item.low)*50/limit+"%";
      point.style.left=pos(item.effect,limit);mark.style.top=point.style.top="50%";
      bars.append(mark,point);
      const slot=tableCell("slot numbers"),entry=el("div","seattle");
      entry.append(el("b","",signed(item.effect)),el("em","","["+num(item.low)+(lang==="es"?" a ":", ")+num(item.high)+"]"));
      slot.append(entry);
      row.append(tableCell("classname",word(item.group),"rowheader"),bars,slot,tableCell("slot qs",item.up+" / "+item.n),
        tableCell("slot qs",q(item.local)));
      chart.append(row);
    }
    addAxis(chart,limit);
    const shared=active.filter(r=>r.triple);
    if(!shared.length){read.textContent=word("emptyTriple")+" "+word("mark");return;}
    const short=period==="0_1",early=short?"1 h":"4 h",middle=short?"45 min":"4 h",last=short?"1 h":"6 h";
    const grid=simpleTable([word("group"),"4G · "+early,"FPKM · "+middle,"10x · "+last,word("direction"),word("contrast")],
      shared.map(v=>[word(v.group),signed(v.triple.first),signed(v.triple.second),signed(v.effect),
         word(v.triple.same?"concordant":"different"),q(v.triple.screen)]),"three");
    const box=el("div","wide-table");
    box.append(grid);
    foot.hidden=false;
    foot.append(el("h3","",word("testTitle")),box,el("p","fine",word("shareNote")));
    const same=shared.filter(r=>r.triple.same),passed=shared.filter(r=>r.triple.screen<.05);
    const count=x=>x.length+" / "+shared.length;
    read.append(el("b","",word("sharedLead")+" · "+count(same)),
      document.createTextNode("   ·   "+word("under")+" · "+count(passed)+". "+word("mark")));
  }
  const siteName=k=>word(k==="UK"?"ukName":"chiName");
  const kindName=k=>word(k==="I"?"inh":"exc");
  function drawLoss(){
    const chart=$("chart"),foot=$("special");
    $("selected").textContent=word("chartTitle");
    $("subtitle").textContent=word("chartSub");
    $("uk").hidden=true;
    chart.replaceChildren();
    $("key").replaceChildren(el("span","key original"),document.createTextNode(word("before")),
        el("span","key expected"),document.createTextNode(word("after")));
    $("save").disabled=false;
    $("special").setAttribute("aria-live","polite");
    const total=meta.experiment.totals.filter(r=>r[2]===rate);
    const shift=meta.experiment.shifts.filter(r=>r[1]===rate);
    for(const [place,type,,size,,start,,,end] of total){
      const row=el("div","retention");
      row.setAttribute("role","row");
      const cell=tableCell("loss-name",siteName(place),"rowheader");
      cell.append(el("span","",kindName(type)));
      const bar=tableCell("loss-bars"),numbers=tableCell("loss-counts");
      [start,end].forEach((value,i)=>{
        const rail=el("div","rail"),fill=el("span",i?"expected":"original");
        fill.style.width=(100*value/size)+"%";
        rail.append(fill);bar.append(rail);
        const text=el("div","",num(100*value/size,1)+"%");
        text.setAttribute("aria-label",word(i?"after":"before")+" "+text.textContent);
        numbers.append(text);
      });
      row.append(cell,bar,numbers);chart.append(row);
    }
    foot.hidden=false;
    const pair=el("div","shift");
    for(const [place,,n,b,posCount] of shift) {
      const factor=(2**b-1)*100;
      const cell=el("div");
      cell.append(el("p","",siteName(place)),el("strong","",(factor>0?"+":"")+num(factor,1)+"%"),
        el("span","",posCount+" / "+n+" "+word("inc")));
      pair.append(cell);
    }
    foot.replaceChildren(el("h3","",word("ratio")),pair);
    $("readout").replaceChildren(el("b","",word("fixed")+" "),document.createTextNode(word("fixedNote")));
    const columns=["group","labelled","before","lost","gained","after"].map(word);
    $("support").replaceChildren(simpleTable(columns,total.map(([p,t,,all,,before,lost,added,end])=>
      [siteName(p)+" · "+kindName(t),...[all,before,lost,added,end].map(z=>num(z,0))])));
  }
  function switchView(to) {
    if(view===to)return;
    view=to; hideMatches(); statusHint(""); $("gene").value=current;
    all("details").forEach(d=>d.open=false);
    render();
  }
  function jumpTo(next){
    const button=el("button","plain",word("jump")+" "+word(next).toLowerCase()+" →");
    button.addEventListener("click",()=>switchView(next));
    $("readout").append(document.createTextNode(" "),button);
  }
  function refreshView(){
    const brain=view==="brain",loss=view==="loss";
    document.title=(loss?word("loss"):current)+" · Alzheimer’s Resilience Project";
    all("[data-view]").forEach(b=>b.setAttribute("aria-pressed",b.dataset.view===view));
    all("[data-rate]").forEach(b=>b.setAttribute("aria-pressed",Number(b.dataset.rate)===rate));
    all("[data-interval]").forEach(b=>b.setAttribute("aria-pressed",b.dataset.interval===period));
    document.querySelector("main").dataset.mode=view;
    document.querySelector(".source").href=root+"studies/"+(loss?"molecule-retention":brain?"atlas-replication":"activity-screen");
    $("deck").textContent=loss?word("intro"):num((brain?meta:meta.culture).names.length,0)+" "+word("count");
    $("searchBox").hidden=loss;
    $("setRate").hidden=!loss;
    $("periods").hidden=view!=="culture";
    $("stages").hidden=!brain;
    $("key").hidden=view==="culture";
    if(brain)$("key").replaceChildren(el("span","key seattle"),document.createTextNode("Seattle"),el("span","key chicago"),document.createTextNode("Chicago"));
    $("special").hidden=true;
    $("pool").hidden=!brain;
    $("selected").textContent=current;
    $("chart").setAttribute("aria-label",word("title"));
    $("special").removeAttribute("aria-live");
    if(loss)drawLoss();
    if(view==="culture")drawCulture();
  }
  function specialDownload(){
    let rows,file;
    if(view==="culture"){
      const header="gene group hours pools up down baseline quartile change se low high p q_local q_screen change_B change_F signs_agree lines_agree baseline_supported p_three q_three q_three_screen".split(" ");
      rows=[header,...active.map(v=>[current,v.group,v.interval,v.n,v.up,v.down,v.baseline,v.quartile,v.effect,v.se,
        v.low,v.high,v.p,v.local,v.screen,...(v.triple?[v.triple.first,v.triple.second,v.triple.same,v.triple.lines,
          v.triple.baseline,v.triple.p,v.triple.local,v.triple.screen]:Array(8).fill("NA"))])];
      for(const row of rows.slice(1))for(const i of [6,8,9,10,11,15,16]) if(typeof row[i]==="number")row[i]=row[i].toPrecision(6);
      file=current.replace(/[^A-Za-z0-9._-]/g,"_")+"_culture_"+period+".tsv";
    } else {
      rows=[["study","class","percent","labelled","eligible","initial","lost","gained","expected","ratio_people","mean_log2_shift","positive_shift"]];
      for(const row of meta.experiment.totals.filter(x=>x[2]===rate)){
        const shift=meta.experiment.shifts.find(s=>s[0]===row[0]&&s[1]===rate);
        rows.push([...row,...shift.slice(2)]);
      }
      file="molecule_retention_"+rate+".tsv";
    }
    saveFile(rows.map(r=>r.join("\t")).join("\n")+"\n",file);
  }
  function render() {
    document.documentElement.lang=lang;
    document.title=current+" · Alzheimer’s Resilience Project";
    all("[data-i]").forEach(n=>n.textContent=word(n.dataset.i));
    all("[data-stage]").forEach(b=>b.setAttribute("aria-pressed",b.dataset.stage===stage));
    all("[data-lang]").forEach(b=>b.setAttribute("aria-pressed",b.dataset.lang===lang));
    all("#examples button").forEach(b=>b.setAttribute("aria-pressed",b.textContent===current));
    refreshView();
    $("gene").placeholder=word("placeholder");
    if(view!=="brain")return;
    $("subtitle").textContent=word(stage==="late"?"advancedCompare":"earlyCompare");
    $("pool").setAttribute("aria-expanded",pool);
    $("pool").textContent=word(pool?"less":"more");
    const results=decode(current).filter(v=>v.phase===stage);
    if (results.length && results.every(v=>meta.cells.indexOf(v.cell)>=4)) {
      pool=true; $("pool").textContent=word("less");$("pool").setAttribute("aria-expanded","true");
    }
    $("pool").hidden=!results.some(v=>meta.cells.indexOf(v.cell)>=4) || results.every(v=>meta.cells.indexOf(v.cell)>=4);
    active=results.filter(v=>pool||meta.cells.indexOf(v.cell)<4);
    $("save").disabled=active.length===0;
    draw();
    notes();
    if (!active.length && cultureRows(current).length) jumpTo("culture");
    support();
  }
  function download() {
    if(view!=="brain")return specialDownload();
    const header=["gene","stage","atlas","cell","people","reference","selected_stage","estimate",
                  "low","high","p","q_local","q_screen","q_conjunction"];
    const tsv=[header,...active.map(v=>[current,v.phase,v.atlas,v.cell,v.n,v.reference,v.cases,
      ...[v.effect,v.low,v.high].map(x=>x.toPrecision(6)),v.p,v.local,v.all,v.joint<0?"NA":v.joint])]
      .map(row=>row.join("\t")).join("\n")+"\n";
    saveFile(tsv,current.replace(/[^A-Za-z0-9._-]/g,"_")+"_"+stage+".tsv");
  }
  function saveFile(tsv,filename) {
    const url=URL.createObjectURL(new Blob([tsv],{type:"text/tab-separated-values;charset=UTF-8"}));
    const a=el("a");
    a.href=url;
    a.download=filename;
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
    assays=$("assays").textContent;
    if(assays.length!==301928*56+70355*48 || meta.culture.offsets.at(-1)!==assays.length ||
        meta.culture.tables.length!==12 || meta.culture.names.length!==29156 || meta.experiment.totals.length!==20) {
      throw new Error("Paired assays");
    }
    symbols=[...new Set([...meta.names,...meta.culture.names])].sort();
    upperNames=symbols.map(s=>s.toUpperCase());
    all("[data-view]").forEach(b=>b.addEventListener("click",()=>switchView(b.dataset.view)));
    all("[data-interval]").forEach(b=>b.addEventListener("click",()=>{
      period=b.dataset.interval;statusHint("");render();
    }));
    all("[data-rate]").forEach(b=>b.addEventListener("click",()=>{
      rate=Number(b.dataset.rate);statusHint("");render();
    }));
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
