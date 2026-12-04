import {dataTable} from "./data-table.js";
import {objectSheet} from "./data-export.js";
const warm="#be583e", cool="#227995", purple="#5955d7";
const palette=[purple,cool,warm,"#937442","#4f8778","#936588","#718293","#aa8257","#444c70"];
const num=(n,d=3)=>n==null||n===""?"—":Number(n).toLocaleString("en-US",{maximumFractionDigits:d});
const unique=xs=>[...new Set(xs)];
const shortPath=name=>name.replace(/^HALLMARK_/,"").replaceAll("_"," ").toLowerCase();
const grid={top:22,right:24,bottom:56,left:64,containLabel:false};
const axis=(name,extra={})=>({name,nameLocation:"middle",nameGap:35,nameTextStyle:{color:"#5a576e"},type:"value",splitLine:{lineStyle:{color:"#eeedf4"}},...extra});

function plotBox(h,title,caption,height=340){
  const el=h("div",{class:"rd-plot",style:"height:"+height+"px",role:"img","aria-label":title});
  return {el,card:h("section",{class:"rd-card"},h("h2",{},title),h("p",{class:"rd-note"},caption),h("div",{class:"rd-plot-window"},el))};
}
function control(h,title,entries,selected,onchange) {
  return h("label",{},title,h("select",{"aria-label":title,onchange:e=>onchange(e.target.value)},entries.map(([value,label])=>h("option",{value,selected:value===selected},label))));
}
function kpis(h,items){return h("div",{class:"rd-kpis"},items.map(([value,label])=>h("div",{},h("strong",{},value),h("span",{},label))));}
function records(ctx,title,rows,{keys=Object.keys(rows[0]||{}),formats={},exportData}={}){
  const labels={study:"Study",contrast:"Contrast",gene:"Gene",entrez:"Entrez ID",effect:"Effect",log2FC:"Log₂ fold change",q:"Adjusted p",BH_q:"BH q",NES:"NES",ES:"ES",
    matrix:"Culture matrix",assay_matrix:"Source matrix label",line:"Organoid line",donor:"Donor",measured_AUC:"Measured AUC",measured_auc:"Measured AUC",
    AUC_rank:"AUC rank",source_readings:"AUC readings",signature_score:"Signature score",score_rank:"Score rank",qualified_libraries:"Eligible libraries",
    source_cells:"Worksheet (cells)",sheet:"Worksheet",cell:"Cell",batch25_pair_row:"Source pair row"};
  const columns=keys.map(key=>({key,label:labels[key]||key.replaceAll("_"," "),
    format:formats[key]??(v=>typeof v==="number"&&!Number.isInteger(v)?Number(v.toPrecision(5)):v)}));
  return dataTable({title,rows,columns,pageSize:20,exportData});
}
function worksheetCells(value,workbook){
  const sheets=new Map();
  for(const ref of (value||"").split(" | ")){
    const match=/^(.+)#([^!]+)!([A-Z]+[1-9]\d*)$/.exec(ref);
    if(!match||match[1]!==workbook)return value;
    const [, ,sheet,cell]=match;
    if(!sheets.has(sheet))sheets.set(sheet,[]);
    sheets.get(sheet).push(cell);
  }
  return [...sheets].map(([sheet,cells])=>sheet+" ("+cells.join(", ")+")").join(" / ");
}
function updateQuery(tab,params={}) {
  history.replaceState(history.state,"","#condition-drift?"+new URLSearchParams({tab,...params}));
}

async function treatment(ctx,body) {
  const {h}=ctx.legacy;
  const designs=await ctx.api("/api/research/drift/options");
  const fallback=designs.find(d=>d.contrast==="paired_donors|Matrigel")||designs[0];
  let chosen=designs.find(d=>d.contrast===ctx.params.contrast)||fallback,serial=0;
  async function change(design) {
    const request=++serial;chosen=design;
    const filters=h("div",{class:"rd-controls"},
      control(h,"Study",unique(designs.map(d=>d.study)).sort().map(s=>[s,s]),design.study,value=>choose(designs.find(d=>d.study===value))),
      control(h,"Treatment contrast",designs.filter(d=>d.study===design.study).map(d=>[d.contrast,[d.model?.split("/").at(-1),d.treatment,d.matrix,d.duration==="not_reported"?"":d.duration].filter(Boolean).join(", ")]),design.contrast,value=>choose(designs.find(d=>d.contrast===value))));
    const result=h("div",{},h("p",{class:"waiting",role:"status"},"Loading gene and pathway results…"));
    body.replaceChildren(filters,result);
    const data=await ctx.api("/api/research/drift/contrast?"+new URLSearchParams({id:design.contrast}));
    if(request!==serial || !body.isConnected) return;
    const fitted=data.genes.some(g=>g[3]!==null&&g[4]!==null);
    const genes=data.genes.map(([gene,entrez,effect,log2FC,q])=>({gene,entrez,effect,log2FC,q}));
    const coords=genes.filter(g=>fitted?g.log2FC!=null&&g.q!=null&&g.q>0:g.effect!=null);
    if(!fitted) coords.sort((a,b)=>a.effect-b.effect);
    const zero=genes.filter(g=>g.q===0).length;
    const tested=data.pathways.some(r=>r.nes!==null);
    const score=r=>tested?r.nes:r.es;
    const ranked=data.pathways.filter(r=>score(r)!=null).sort((a,b)=>Math.abs(score(b))-Math.abs(score(a)));
    let selected=ranked[0],showAll=false;
    const fig=plotBox(h,fitted?"Differential gene expression":"Ranked expression changes",fitted?"Genes with a fitted effect and a positive BH q value. Coral and teal mark q < 0.05.":"Descriptive log₂ effects. Each point is one measured feature, sorted by effect.");
    const paths=plotBox(h,"Hallmark enrichment",tested?"Normalized enrichment score (NES). Select a pathway to locate its leading-edge genes.":"Descriptive enrichment score (ES). Select a pathway to locate its leading-edge genes.");
    const picker=h("select",{"aria-label":"Highlight Hallmark pathway",onchange:e=>pick(ranked.find(r=>r.pathway===e.target.value))},ranked.map(r=>h("option",{value:r.pathway},shortPath(r.pathway))));
    const more=h("button",{type:"button",onclick:()=>{showAll=!showAll;draw();}}, "Show all pathways");
    const detail=h("p",{class:"rd-note","aria-live":"polite"});
    const pathwayControls=h("div",{class:"rd-tools"},picker,more,detail);
    result.replaceChildren(kpis(h,[[design.model_count||"Unknown","Organoid lines"],[design.control_libraries+" / "+design.treatment_libraries,"Control / treated libraries"],[num(coords.length,0),"Plotted features"],[data.pathways.length,"Hallmark results"]]),
      h("p",{class:"rd-method"},design.study+", "+design.method.replaceAll(";",", ")+(zero?", "+zero+" q values reported as zero are in the table.":"")),
      pathwayControls,h("div",{class:"rd-pair"},fig.card,paths.card),records(ctx,"Treatment gene results",genes.map(g=>({study:design.study,contrast:design.contrast,...g}))),
      records(ctx,"Hallmark enrichment results",data.pathways.map(r=>({study:design.study,contrast:design.contrast,pathway:r.pathway,ES:r.es,NES:r.nes,BH_q:r.q,ranked_members:r.members,leading_edge_entrez:r.leading.join("|")}))));
    function pick(pathway){if(pathway){selected=pathway;picker.value=pathway.pathway;draw();}}
    function draw(){
      const lead=new Set(selected?.leading||[]);
      const buckets=[[],[],[],[]];
      coords.forEach((g,i)=>{
        const x=fitted?g.log2FC:i+1,y=fitted?-Math.log10(g.q):g.effect;
        const index=lead.has(g.entrez)?3:fitted&&g.q>=.05?0:(fitted?x:y)>=0?1:2;
        buckets[index].push([x,y,g.gene,g.q]);
      });
      ctx.chart(fig.el,{grid,tooltip:{trigger:"item",formatter:p=>ctx.esc(p.value[2])+"<br>"+(fitted?"log₂ FC "+num(p.value[0])+", BH q "+p.value[3]:"Effect "+num(p.value[1]))},
        xAxis:axis(fitted?"Fitted log₂ fold change":"Feature rank"),yAxis:axis(fitted?"−log₁₀(BH q)":"Descriptive log₂ effect",{nameGap:46}),
        series:buckets.map((data,i)=>({type:"scatter",name:["Other","Increased","Decreased","Leading edge"][i],data,symbol:i===3?"diamond":"circle",symbolSize:i===3?6:3,
          itemStyle:{color:["#bcb9c5",warm,cool,purple][i],opacity:i===3?.95:.72},large:i!==3,largeThreshold:3500}))});
      const subset=showAll?ranked.slice():ranked.slice(0,10);
      if(selected&&!subset.includes(selected))subset[subset.length-1]=selected;
      subset.sort((a,b)=>score(a)-score(b));
      more.textContent=showAll?"Show leading pathways":"Show all pathways";
      paths.el.style.height=(showAll?Math.max(340,subset.length*23):340)+"px";
      const items=subset.map(r=>({value:score(r),itemStyle:{color:score(r)>=0?warm:cool},symbol:r.q!==null&&r.q<.05?"circle":"emptyCircle",symbolSize:r===selected?12:8}));
      const label=r=>shortPath(r.pathway);
      const pl=ctx.chart(paths.el,{grid:{left:6,right:24,top:16,bottom:46,containLabel:true},tooltip:{trigger:"axis",formatter:pts=>{const r=subset[pts[0].dataIndex];return ctx.esc(label(r))+"<br>"+(tested?"NES ":"ES ")+num(score(r))+", BH q "+num(r.q);}},
        xAxis:axis(tested?"NES":"ES"),yAxis:{type:"category",data:subset.map(label),axisLabel:{width:134,overflow:"truncate",fontSize:10,interval:0}},
        series:[{type:"bar",data:items,barWidth:2},{type:"scatter",data:items.map((v,i)=>({...v,value:[v.value,i]}))}]});
      pl.off("click");pl.on("click","series",e=>pick(subset[e.dataIndex]));
      detail.textContent=selected?shortPath(selected.pathway)+", "+lead.size+" leading-edge Entrez IDs, "+buckets[3].length+" plotted features highlighted in violet.":"No estimable Hallmark scores.";
    }
    draw();
  }
  function choose(design){updateQuery("treatment",{contrast:design.contrast});change(design).catch(e=>{if(!ctx.signal.aborted)body.append(h("p",{class:"error",role:"alert"},e.message));});}
  await change(chosen);
}

async function matrix(ctx,body) {
  const {h}=ctx.legacy;
  const data=await ctx.api("/api/research/drift/matrix");
  const rows=data.lines,matrices=data.matrices.map(r=>r.matrix),lines=unique(rows.map(r=>r.line));
  let selected=matrices.includes(ctx.params.matrix)?ctx.params.matrix:matrices[0];
  const rank=plotBox(h,"Measured paclitaxel AUC rank","Rank 1 is the lowest median AUC within the matrix. Select a matrix to inspect its measured values.");
  const agreement=plotBox(h,"Signature agreement by matrix","Concordant line pairs out of the three possible pairs. Hover to inspect the denominator.");
  const sel=control(h,"Culture matrix",matrices.map(m=>[m,m]),selected,m=>pick(m));
  const detail=h("div",{class:"rd-matrix-detail","aria-live":"polite"});
  const books=unique(data.readings.map(r=>r.workbook));
  const asNumber=v=>v==null||v===""?null:Number(v);
  const measure=rows.map(r=>({study:r.study,matrix:r.matrix,line:r.line,donor:r.donor,measured_AUC:asNumber(r.measured_auc),AUC_rank:asNumber(r.auc_rank),source_readings:asNumber(r.n_auc),signature_score:asNumber(r.score),score_rank:asNumber(r.score_rank),qualified_libraries:asNumber(r.qualified_gsm),source_cells:r.source_cells}));
  const readings=data.readings.map(r=>({...r,measured_auc:asNumber(r.measured_auc)}));
  body.replaceChildren(kpis(h,[[lines.length,"Organoid lines"],[unique(rows.map(r=>r.donor)).length,"Donors"],[matrices.length,"Matrices"],["120 h","Paclitaxel exposure"]]),
    h("p",{class:"rd-method"},"GSE232170 uses the authors’ AUC scale. The timing of RNA collection relative to drug exposure is unresolved."),
    h("div",{class:"rd-pair"},rank.card,agreement.card),h("div",{class:"rd-controls"},sel),detail,
    h("p",{class:"rd-note"},"Source workbook"+(books.length===1?"":"s")+": "+books.join(", ")),
    records(ctx,"Matrix line measurements",measure,{formats:{source_cells:v=>worksheetCells(v,books.length===1?books[0]:null)},exportData:objectSheet}),
    records(ctx,"Source AUC readings",readings,{keys:["matrix","assay_matrix","line","donor",...(books.length===1?[]:["workbook"]),"sheet","cell","measured_auc","batch25_pair_row"],exportData:objectSheet}));
  const pl=ctx.chart(rank.el,{grid,legend:{data:lines,bottom:0},tooltip:{trigger:"axis"},xAxis:{type:"category",data:matrices},yAxis:axis("AUC rank",{inverse:true,min:1,max:3,interval:1}),
    series:lines.map((line,i)=>({name:line,type:"line",symbol:["circle","diamond","triangle"][i],symbolSize:10,lineStyle:{width:3,type:["solid","dashed","dotted"][i]},itemStyle:{color:palette[i]},data:matrices.map(m=>{const row=rows.find(r=>r.line===line&&r.matrix===m);return row?Number(row.auc_rank):null;})}))});
  const pl2=ctx.chart(agreement.el,{grid:{...grid,left:62},tooltip:{trigger:"axis",formatter:p=>ctx.esc(p[0].name)+", "+p[0].value+" of 3 pairs"},xAxis:{type:"category",data:matrices},yAxis:axis("Concordant pairs",{min:0,max:3,interval:1}),
    series:[{type:"bar",barMaxWidth:42,itemStyle:{color:cool},label:{show:true,position:"top",formatter:"{c}/3"},data:data.matrices.map(r=>Number(r.signature_correct))}]});
  function draw(){
    const current=rows.filter(r=>r.matrix===selected).sort((a,b)=>Number(a.auc_rank)-Number(b.auc_rank));
    detail.replaceChildren(h("h3",{},"Measured AUC in "+selected),h("div",{},current.map(r=>h("span",{},h("b",{},r.line)," "+num(r.measured_auc)+", signature "+num(r.score)))));
  }
  function pick(value){if(!matrices.includes(value))return;selected=value;sel.querySelector("select").value=value;updateQuery("matrix",{matrix:value});draw();}
  pl.on("click","series",e=>pick(e.name));pl2.on("click","series",e=>pick(e.name));draw();
}

async function culture(ctx,body) {
  const {h}=ctx.legacy;
  const data=await ctx.api("/assets/cell-state-changes.json");
  let study=data.studies.find(s=>s.id===ctx.params.study)||data.studies[0], line=ctx.params.model||"", level=ctx.params.annotation==="subtype"?"subtype":"broad", cell=ctx.params.cell||"", drug=data.drugs.includes(ctx.params.drug)?ctx.params.drug:"Cisplatin", actualWeeks=study.axis==="week"&&!!line&&ctx.params.scale==="week";
  function draw(){
    const lines=unique(study.observations.map(o=>o.line));
    if(!lines.includes(line))line="";
    const obs=study.observations.filter(o=>!line||o.line===line);
    const types=unique(obs.flatMap(o=>Object.keys(o.groups[level]))).sort();
    if(!types.includes(cell))cell=types.find(t=>/neuronal|ductal/i.test(t))||types[0];
    const field=(title,options,value,change)=>control(h,title,options,value,v=>{change(v);draw();});
    const controls=h("div",{class:"rd-controls"},
      field("Study",data.studies.map(s=>[s.id,s.id+", "+s.title]),study.id,v=>{study=data.studies.find(s=>s.id===v);line="";actualWeeks=false;}),
      field("Organoid line",[["","All lines"],...lines.map(l=>[l,l])],line,v=>{line=v;if(!line)actualWeeks=false;}),
      field("Annotation",[["broad","Cell type"],["subtype","Subtype"]],level,v=>{level=v;}),
      field("Population",types.map(t=>[t,t]),cell,v=>{cell=v;}),
      field("Drug signature",data.drugs.map(d=>[d,d]),drug,v=>{drug=v;}));
    if(study.axis==="week") controls.append(h("label",{class:"rd-check"},h("input",{type:"checkbox",checked:actualWeeks,onchange:e=>{actualWeeks=e.target.checked;if(actualWeeks&&!line)line=lines[0];draw();}}),"Use observed week scale"));
    const composition=plotBox(h,"Composition within each library","All annotated populations share the same library denominator. Select a segment to inspect its drug signature.");
    const intervals=plotBox(h,"Signature distribution in "+cell,"Points show the median. Bars span the 25th–75th percentiles of qualified "+drug+" scores.");
    const labels=obs.map(o=>[o.line,o.label,o.replicate].filter(Boolean).join(", "));
    const rows=obs.flatMap(o=>Object.entries(o.groups[level]).map(([cellType,g])=>{
      const s=g.scores?.[drug];
      return {study:study.id,line:o.line,library:o.library,donor:o.donor,condition:o.label,population:cellType,count:g.n,library_total:o.total,percent:100*g.n/o.total,drug,eligible_scores:s?.n??null,q1:s?.q1??null,median:s?.median??null,q3:s?.q3??null};
    }));
    body.replaceChildren(controls,kpis(h,[[unique(obs.map(o=>o.line)).length,"Organoid lines"],[unique(obs.map(o=>o.donor).filter(Boolean)).length,"Known donors"],[obs.length,"Libraries"],[num(obs.reduce((n,o)=>n+o.total,0),0),study.unit]]),
      h("p",{class:"rd-method"},study.description),h("div",{class:"rd-pair"},composition.card,intervals.card),records(ctx,"Library composition and signature summaries",rows));
    const axisX=actualWeeks?axis("Observed culture week",{min:0,minInterval:1}):{type:"category",data:labels,axisLabel:{rotate:28,fontSize:10,width:130,overflow:"truncate",interval:0}};
    const groupGrid={top:22,bottom:actualWeeks?55:88,left:58,right:16};
    const point=(v,i)=>actualWeeks?[obs[i].position,v]:v;
    const pl=ctx.chart(composition.el,{grid:groupGrid,tooltip:{trigger:"item",formatter:p=>ctx.esc(labels[p.dataIndex])+"<br>"+ctx.esc(p.seriesName)+", "+num(Array.isArray(p.value)?p.value[1]:p.value,1)+"%"},
      xAxis:axisX,yAxis:axis("Composition (%)",{max:100,min:0}),series:types.map((t,i)=>({name:t,type:"bar",stack:"cells",barMaxWidth:44,itemStyle:{color:palette[i%palette.length]},data:obs.map((o,j)=>point(100*(o.groups[level][t]?.n||0)/o.total,j))}))});
    pl.on("click","series",e=>{cell=e.seriesName;draw();});
    const pts=obs.flatMap((o,i)=>{const s=o.groups[level][cell]?.scores?.[drug];return s?.n>0 && [s.q1,s.median,s.q3].every(v=>v!=null)?[[actualWeeks?o.position:i,s.q1,s.median,s.q3,s.n,i]]:[];});
    if(pts.length) ctx.chart(intervals.el,{grid:groupGrid,tooltip:{formatter:p=>ctx.esc(labels[p.value[5]])+"<br>Q1 / median / Q3: "+p.value.slice(1,4).map(v=>num(v)).join(" / ")+"<br>"+p.value[4]+" eligible scores"},xAxis:axisX,yAxis:axis("Signature score",{scale:true}),
      series:[{type:"custom",encode:{x:0,y:[1,2,3]},data:pts,renderItem:(_p,a)=>{
        const lo=a.coord([a.value(0),a.value(1)]),mid=a.coord([a.value(0),a.value(2)]),hi=a.coord([a.value(0),a.value(3)]);
        return {type:"group",children:[{type:"line",shape:{x1:lo[0],y1:lo[1],x2:hi[0],y2:hi[1]},style:{stroke:cool,lineWidth:5}},{type:"circle",shape:{cx:mid[0],cy:mid[1],r:5},style:{fill:purple,stroke:"#fff",lineWidth:1}}]};
      }}]});
    else intervals.el.replaceChildren(h("p",{class:"rd-note"},"No qualified scores for this population and drug in the selected libraries."));
    updateQuery("culture",{study:study.id,...(line?{model:line}:{}),annotation:level,...(actualWeeks?{scale:"week"}:{}),drug,cell});
  }
  draw();
}

window.ODRPModules??={};
window.ODRPModules["condition-drift"]=async ctx=>{
  const {h}=ctx.legacy;
  const views={treatment,culture,matrix};
  const tab=Object.hasOwn(views,ctx.params.tab)?ctx.params.tab:"treatment";
  const primaryTabs=[["treatment","Treatment & pathways"],["culture","Culture & therapy"]];
  const nav=h("nav",{class:"rd-view-nav","aria-label":"Condition drift views"},
    h("div",{class:"rd-tabs"},primaryTabs.map(([key,title])=>
      h("a",{href:"#condition-drift?tab="+key,"aria-current":key===tab?"page":null},title))),
    h("a",{class:"rd-case-link",href:"#condition-drift?tab=matrix","aria-current":tab==="matrix"?"page":null},
      h("span",{},h("small",{},"Case study"),h("strong",{},"Paclitaxel response by matrix · GSE232170")),
      h("span",{"aria-hidden":"true"},"→")));
  const examples=h("div",{class:"rd-examples"},"Try",
    h("a",{href:"#condition-drift?tab=treatment&contrast=paired_donors%7CMatrigel"},"5-FU in paired donors"),
    h("a",{href:"#condition-drift?tab=culture&study=GSE202051&model=010&annotation=subtype&cell=ductal-like"},"Line 010 after chemoradiotherapy"));
  const body=h("div",{},h("p",{class:"waiting",role:"status"},"Loading observations…"));
  ctx.root.replaceChildren(nav,examples,body);
  await views[tab](ctx,body);
};
