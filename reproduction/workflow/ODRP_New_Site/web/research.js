import {backToAssays,originatingSearch} from "./assay-navigation.js";
import {withChartTools,attachChartKeys} from "./plot-navigation.js?v=2";
import {loadCharts, thumbnailOption} from "./charts.js?v=10";
import {cellSignaturePreview} from "./cell-workspaces.js?v=2";

export const modules = [
  {id:"pdo-biomarkers", title:"PDO Biomarker Explorer", question:"Find genes and pathways associated with measured drug response.", file:"bulk", count:m=>m.tested+" assay groups",
    kinds:["Bulk"], cover:"bulk.svg", preview:"THBS3 expression and measured gemcitabine sensitivity in Tiriac (−AUC)"},
  {id:"signature-benchmark", title:"Transfer Benchmark", question:"Compare cell-line predictions with measured PDO drug response across cohorts.", file:"bulk", count:()=> "51 drugs across 66 groups",
    kinds:["Bulk"], cover:"paired.svg", preview:"Paclitaxel signature score and measured sensitivity in Tiriac (−AUC)"},
  {id:"custom-scorer", title:"Custom Gene Set Scorer", question:"Test your own gene set against organoid drug screens.", file:"scorer", count:()=> "Gene-set input",
    kinds:["Bulk"], cover:"stocks.svg", preview:"Positive (violet) and negative (teal) genes in each example signature"},
  {id:"single-cell-atlas", title:"Cell-Type & Admixture Explorer", question:"Compare drug signatures across cell types and simulate stromal admixture.", file:"cell", count:m=>m.libraries+" libraries",
    kinds:["Single-cell"], cover:"cell-signatures.webp", preview:"Cisplatin scores by cell type in BLCa98 (median and interquartile range)"},
  {id:"confounding-pathways", title:"Covariate Adjustment Audit", question:"Compare signature–pathway correlations before and after covariate adjustment.", file:"cell", count:m=>m.libraries+" libraries",
    kinds:["Single-cell"], cover:"signature-pathways.svg", preview:"Raw and adjusted oxaliplatin pathway correlations in KG208Ap"},
  {id:"condition-drift", title:"Condition Drift Tracker", question:"Trace treatment, matrix and culture effects within organoid lines.", file:"drift", count:()=> "3 views",
    kinds:["Bulk","Single-cell"], cover:"cell-state-changes.svg", preview:"Paclitaxel AUC ranks across five matrices in GSE232170"}
];
export const legacyTargets = {stocks:"signature-benchmark?view=waterfall",paired:"signature-benchmark?view=matched",bulk:"pdo-biomarkers",pathways:"condition-drift", "cell-signatures":"single-cell-atlas","signature-pathways":"confounding-pathways","cell-state-changes":"condition-drift?tab=culture"};
export const moduleHref = item=>"#"+item.id;

export async function modulePreview(id, read, signal){
  const grid={left:"8%",right:"8%",top:"12%",bottom:"12%"};
  const value={type:"value",show:false,scale:true};
  const scatter=data=>({grid,xAxis:value,yAxis:value,series:[{type:"scatter",data,symbolSize:5,itemStyle:{color:"#5955d7"}}]});
  switch(id){
    case "pdo-biomarkers": {
      // Tiriac uses the versioned Ensembl feature key for THBS3.
      const {points}=await read("research/bulk/detail",{group:"G128",feature:"ENSG00000169231.13"},signal);
      return scatter(points.map(p=>[p.x,p.y]));
    }
    case "signature-benchmark": {
      const {lines}=await read("research/bulk/benchmark",{},signal);
      return scatter(lines.filter(p=>p.study==="Tiriac 2018" && p.drug==="Paclitaxel").map(p=>[p.score,-p.auc]));
    }
    case "custom-scorer": {
      const {examples}=await read("research/scorer/options",{},signal);
      return {grid:{...grid,bottom:22},xAxis:{type:"category",data:examples.map(e=>e.label.replace(" signature","")),axisLabel:{interval:0,fontSize:9},axisTick:{show:false}},
        yAxis:{type:"value",show:false,min:0},series:["up","down"].map((side,i)=>({type:"bar",barMaxWidth:15,data:examples.map(e=>e[side].length),itemStyle:{color:i?"#227995":"#5955d7"}}))};
    }
    case "single-cell-atlas": return cellSignaturePreview(signal);
    case "confounding-pathways": {
      const {rows}=await read("signature-pathways",{},signal);
      return thumbnailOption("signature-pathways",{"signature-pathways":rows});
    }
    case "condition-drift": {
      const {lines,matrices}=await read("research/drift/matrix",{},signal);
      const names=matrices.map(r=>r.matrix);
      return {grid,xAxis:{type:"category",show:false,data:names},yAxis:{type:"value",show:false,inverse:true,min:1,max:3},
        series:[...new Set(lines.map(r=>r.line))].map((line,i)=>({type:"line",name:line,symbolSize:5,itemStyle:{color:["#5955d7","#227995","#be583e"][i]},
          data:names.map(matrix=>{const r=lines.find(p=>p.line===line&&p.matrix===matrix);return r?Number(r.auc_rank):null;})}))};
    }
  }
}
const escapeHTML = value=>String(value??"").replace(/[&<>"']/g, c=>({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;","'":"&#39;"}[c]));
let metricsRequest;
function metrics() {
  if (!metricsRequest) metricsRequest=fetch("/release/p2/data.json").then(r=>{if (!r.ok) throw Error(r.status);return r.json();}).then(r=>r.metrics).catch(e=>{metricsRequest=null;throw e;});
  return metricsRequest;
}
export function typeTags(h,item){
  return item.kinds.map(kind=>h("span",{class:"rx-type-tag","data-kind":kind},kind==="Single-cell"?"Single cell":kind));
}
export function toolGrid(h, compact=false) {
  const grid=h("div",{class:compact?"rx-menu-grid":"rx-directory"});
  for (const item of modules) {
    const meta=h("span",{class:"rx-card-meta"},typeTags(h,item));
    if(!compact) {
      metrics().then(m=>meta.append(h("span",{class:"rx-count"},item.count(m)))).catch(()=>{});
    }
    grid.append(h("a",{class:"rx-tool-link",href:moduleHref(item)},h("strong",{},item.title),h("small",{},item.question),meta));
  }
  return grid;
}
function saveURL(name, url) {
  const a=document.createElement("a");a.download=name;a.href=url;a.click();
}
function downloadCsv(name, rows) {
  if (!rows?.length) return;
  const keys=[...new Set(rows.flatMap(Object.keys))];
  const encode=v=>'"'+String(v??"").replaceAll('"','""')+'"';
  const lines=[keys,...rows.map(r=>keys.map(k=>r[k]))].map(r=>r.map(encode).join(","));
  const url=URL.createObjectURL(new Blob(["\uFEFF",lines.join("\r\n")],{type:"text/csv;charset=utf-8"}));
  saveURL(name.endsWith(".csv")?name:name+".csv",url);
  setTimeout(()=>URL.revokeObjectURL(url),2000);
}
function chartFactory(root, signal, ec) {
  const instances=new Map();
  function release(node, entry) {
    entry.resize.disconnect();entry.releaseKeys?.();
    if (!entry.plot.isDisposed()) entry.plot.dispose();
    instances.delete(node);
  }
  const clean=new MutationObserver(()=>{
    for (const [node,entry] of instances) if (!root.contains(node)) release(node,entry);
  });
  clean.observe(root,{childList:true,subtree:true});
  signal.addEventListener("abort",()=>{clean.disconnect();for(const [node,e] of instances)release(node,e);},{once:true});
  return (node, option) => {
    let entry=instances.get(node);
    if(entry?.plot.isDisposed()){release(node,entry);entry=null;}
    if(!entry) {
      node.dataset.figureName=node.getAttribute("aria-label")||document.title.split(" | ")[0];
      const plot=ec.init(node,null,{renderer:"canvas",locale:"EN"});
      const resize=new ResizeObserver(()=>{if(!plot.isDisposed() && node.clientWidth && node.clientHeight)plot.resize();});
      resize.observe(node);
      entry={plot,resize};instances.set(node,entry);
    }
    const ready=withChartTools({animation:false,...option},node,entry.plot,{research:true});
    entry.plot.setOption(ready,true);
    entry.releaseKeys?.();
    entry.releaseKeys=attachChartKeys(node,entry.plot,ready.toolbox.feature);
    return entry.plot;
  };
}
export async function renderModule(main, item, params, legacy) {
  const {h,signal}=legacy;
  const root=h("div",{class:"rx-body"});
  const header=h("header",{class:"rx-header"},h("a",{href:"#tools"},"Analysis tools"),h("span",{class:"rx-header-tags"},typeTags(h,item)),h("h1",{},item.title),h("p",{},item.question));
  const wrap=h("article",{class:"rx-workspace"},header,root);
  main.replaceChildren(wrap);
  if(params.origin) header.append(h("a",{class:"rx-back",href:backToAssays(originatingSearch(params),params.record)},"← Back to drug screens"));
  if(params.record && !["record","expression"].includes(params.view))header.append(h("a",{class:"rx-back record-scope",href:legacy.url("assay-details",{...originatingSearch(params),id:params.record})},params.record));
  root.append(h("p",{class:"waiting",role:"status"},"Loading study data…"));
  const versions={bulk:5,drift:5,cell:4,scorer:3};
  const [ec]=await Promise.all([loadCharts(),import("./research-"+item.file+".js?v="+versions[item.file])]);
  if(signal.aborted) return;
  const api=async(path,opts={})=>{
    const r=await fetch(path,{...opts,signal:opts.signal||signal});
    if(!r.ok){const body=await r.json().catch(()=>({}));throw new Error(body.error||"Study data unavailable ("+r.status+").");}
    return r.json();
  };
  await window.ODRPModules[item.id]({root,params,legacy,signal,api,esc:escapeHTML,csv:downloadCsv,chart:chartFactory(root,signal,ec)});
}
