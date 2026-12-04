import {objectSheet,exportMenu} from "./data-export.js";
import {matrixTable} from "./data-table.js";
import {showCellSignatures} from "./cell-signatures.js?v=6";
import {readSelection,showSignaturePathways} from "./signature-pathways.js?v=5";
import {figureButtons,intervalFigure} from "./research-cell-export.js?v=2";

const routes={"cell-signatures":"single-cell-atlas","signature-pathways":"confounding-pathways"};
const signed=v=>(v>0?"+":"")+v.toFixed(3);
const short=model=>model.replace("GSE217956/","");
const colors=["#256583","#ab572f","#258469"];

function native(ctx){
  return {...ctx.legacy,signal:ctx.signal,research:true,exports:{csv:ctx.csv,esc:ctx.esc},
    url:(name,params)=>ctx.legacy.url(routes[name]||name,params)};
}

function recordTable(title,labels,rows,options){
  return matrixTable(title,labels,rows,options);
}

function detection(ctx,data){
  const {h}=ctx.legacy;
  let target;
  const label=population=>population.replaceAll("_"," ").replace("T or NK","T/NK");
  function interval(triple,max,title){
    const pct=v=>100*v/max+"%";
    const [q1,med,q3]=triple;
    return h("div",{class:"rc-interval",title:title+", "+triple.map(x=>x.toFixed(2)).join(" / ")},
      h("i",{style:"left:"+pct(q1)+";width:"+pct(q3-q1)}),h("b",{style:"left:"+pct(med)}));
  }
  function panel(s){
    target=h("section",{class:"panel rc-detection"});
    if(s.study.id!=="GSE217956" || !s.stratum.model.endsWith("BLCa98") || s.drug!=="Cisplatin"){
      target.append(h("h2",{},"Gene detection by population"),h("p",{class:"note"},"Select a measured gene under Color by to compare its detection and mean expression."),
        h("button",{class:"subtle",type:"button",onclick:()=>ctx.root.querySelector('[aria-label="Color by"]')?.focus()},"Choose a gene"));
      return target;
    }
    const rows=data.detection;
    const max=Math.max(...rows.map(r=>r.expression[2]))||1;
    target.append(h("div",{class:"figure-heading"},h("h2",{},"Signature detection and expression"),figureButtons(h,"BLCa98-cisplatin-detection",()=>intervalFigure("Cisplatin signature members in BLCa98","Each point is a population median across QC cells; lines span Q1–Q3.",
      rows.map(r=>({...r,name:label(r.population)+", "+r.arm,color:r.arm==="sensitivity"?"#326b86":"#ab572f"})),
      [{key:"detection",min:0,max:100,label:"Detected members (%)"},{key:"expression",min:0,max,label:"Mean member expression (source log units)"}]))),
      h("div",{class:"rc-population-body"},h("div",{},h("p",{class:"note"},"Cisplatin scores in 629 BLCa98 cells. Dots show the median across cells. Bars span the middle 50%."),
      h("div",{class:"rc-arms"},h("span",{},"Sensitivity (18 members)"),h("span",{},"Resistance (42 members)")),
      h("div",{class:"rc-dots"},h("b",{},"Cell type"),h("b",{},"Members detected"),h("b",{},"Mean expression"),
        ...[...new Set(rows.map(r=>r.population))].flatMap(name=>{
          const arms=rows.filter(r=>r.population===name);
          return [h("span",{},label(name)),...["detection","expression"].map(field=>
            h("div",{class:"rc-armpair"},arms.map(r=>interval(r[field],field==="detection"?100:max,r.arm+" "+field+" Q1 / median / Q3"))))];
        }),h("span",{}),h("small",{},"0 – 100%"),h("small",{},"0 – "+max.toFixed(2)+" log units"))),
      recordTable("Values and denominators",["Type","Arm","Cells","Detection Q1 / median / Q3 (%)","Mean expression Q1 / median / Q3"],
        rows.map(r=>Object.assign([label(r.population),r.arm,r.cells,r.detection.map(x=>x.toFixed(1)).join(" / "),r.expression.map(x=>x.toFixed(3)).join(" / ")],{record:r})),{exportData:matches=>objectSheet(matches.map(({record:r})=>({study:s.study.id,library:s.stratum.libraries.join("|"),
        type:r.population,arm:r.arm,members:r.members,cells:r.cells,detected_pct_q1:r.detection[0],detected_pct_median:r.detection[1],detected_pct_q3:r.detection[2],
        mean_log_expression_q1:r.expression[0],mean_log_expression_median:r.expression[1],mean_log_expression_q3:r.expression[2]})))})));
    return target;
  }
  function update(s,geo,layer){
    if(layer.layer!=="gene"||!target?.isConnected)return;
    const populations=s.level==="broad"?geo.types:geo.subtypes,field=s.level==="broad"?2:3;
    const groups=populations.map(name=>({name,n:0,detected:0,sum:0,total:0}));
    geo.points.forEach((p,i)=>{
      const r=groups[p[field]],v=layer.values[i];r.total++;
      if(Number.isFinite(v)){r.n++;r.sum+=v;if(v>0)r.detected++;}
    });
    target.replaceChildren(h("h2",{},"Gene detection by population"),h("p",{class:"note"},layer.unit+", selected embedding"),
      recordTable("Gene detection",["Population","Detected / measured","Detection","Mean expression"],
        groups.filter(r=>r.total).map(r=>[label(r.name),r.detected+" / "+r.n,r.n?(100*r.detected/r.n).toFixed(1)+"%":"—",r.n?(r.sum/r.n).toFixed(3):"—"])));
  }
  return {detectionPanel:panel,updateDetection:update};
}

function simulator(ctx,data){
  const {h}=ctx.legacy;
  const models=["GSE217956/BLCa98","GSE217956/BLCa77","GSE190772/1"];
  const steps=[...new Set(data.gradients.map(r=>r.pct))].sort((a,b)=>a-b);
  const plot=h("div",{class:"rc-sim-plot",role:"img","aria-label":"Cisplatin scores by fibroblast fraction"});
  const summary=h("div",{class:"rc-readout","aria-live":"polite"});
  const range=h("input",{type:"range",min:0,max:steps.length-1,step:1,value:0,"aria-label":"Fibroblast admixture"});
  const output=h("output",{class:"rc-fraction"});
  const reduced=h("input",{type:"checkbox","aria-label":"Remove shared lineage markers"});
  const increment=h("select",{"aria-label":"Fraction grid"},h("option",{value:"observed"},"All released fractions"),
    h("option",{value:"10"},"10% steps"),h("option",{value:"20"},"0 and 20%"),h("option",{value:"30"},"0 and 30%"));
  const sample=h("select",{"aria-label":"Cells per mixture"},[500,100].map(n=>h("option",{value:n},n)));
  const metric=h("select",{"aria-label":"Mixture outcome"},h("option",{value:"median"},"Two-line score comparison"),h("option",{value:"change"},"Within-line shift, all three lines"));
  const raw=h("div",{});
  const panel=h("section",{class:"panel rc-simulator"},h("h2",{},"Stromal admixture simulator"),
    h("p",{class:"note"},"Cisplatin scores use equal-weight cell mixtures on each library’s source log-expression scale. Intervals show the 2.5th–97.5th percentiles across 100 conditional resamples."),
    h("div",{class:"rc-sim-controls"},h("label",{},"Fibroblast admixture ",output,range),
      h("label",{},"Fraction grid",increment),h("label",{},"Cells per mixture",sample),h("label",{},"Outcome",metric),
      h("label",{class:"rc-marker-check"},reduced,"Remove shared lineage markers (EPCAM, KRT20)")),
    h("div",{class:"rc-sim-body"},plot,summary),raw);
  ctx.root.append(panel);
  let sliderSteps=steps;
  function render(){
    const pct=sliderSteps[Number(range.value)],sig=reduced.checked?"without_EPCAM_KRT20":"original",size=Number(sample.value);
    output.textContent=pct+"%";range.setAttribute("aria-valuetext",pct+" percent fibroblasts");
    const grad=data.gradients.filter(r=>r.signature===sig&&r.size===size),level=metric.value==="median";
    const at=(model,p)=>grad.find(r=>r.model===model && r.pct===p);
    const diff=p=>at(models[1],p).median-at(models[0],p).median;
    const gap=diff(pct),reversal=Math.sign(gap)!==Math.sign(diff(0));
    const bounds=data.uncertainty.find(r=>r.signature===sig&&r.size===size&&r.pct===pct);
    const current=level?models.slice(0,2):models;
    const series=[];
    for(const [index,m] of current.entries()){
      const points=steps.map(p=>at(m,p)),color=colors[index];
      if(level){
        // Draw the quantile envelope in value coordinates, including negative scores.
        series.push({type:"custom",name:short(m)+" interval",silent:true,data:[0],renderItem:(params,api)=>({
          type:"polygon",shape:{points:[...points.map(r=>api.coord([r.pct,r.low])),...points.slice().reverse().map(r=>api.coord([r.pct,r.high]))]},
          style:{fill:color,opacity:.15}})});
      }
      series.push({type:"line",name:short(m),symbol:["circle","diamond","triangle"][index],symbolSize:7,
        lineStyle:{color,type:["solid","dashed","dotted"][index]},itemStyle:{color},
        data:points.map(r=>({value:[r.pct,level?r.median:r.change],symbolSize:r.pct===pct?13:6})),
        ...(index===0?{markLine:{silent:true,symbol:"none",label:{show:false},lineStyle:{color:"#50456c"},data:[{xAxis:pct}]}}:{})});
    }
    const fullRange=current.flatMap(m=>steps.flatMap(p=>level?[at(m,p).low,at(m,p).high]:[at(m,p).change]));
    const option={animation:false,legend:{top:4,data:current.map(short)},grid:{left:68,right:22,top:66,bottom:52},
      tooltip:{trigger:"item",formatter:p=>p.seriesName+", "+p.value[0]+"%<br>"+signed(p.value[1])},
      xAxis:{type:"value",name:"Fibroblast fraction (%)",nameLocation:"middle",nameGap:29,min:0,max:30,interval:5},
      yAxis:{type:"value",name:level?"Cisplatin signature score":"Δ median from 0%",min:Math.floor(Math.min(...fullRange)*20)/20,max:Math.ceil(Math.max(...fullRange)*20)/20,
        axisLabel:{formatter:v=>Number(v.toFixed(2))}},series};
    ctx.chart(plot,option);
    const label=gap===0?"BLCa77 = BLCa98":gap>0?"BLCa77 > BLCa98":"BLCa98 > BLCa77";
    summary.replaceChildren(h("span",{class:"rc-rank-label"},reversal?"Median rank reversed":"Median score order"),h("strong",{},label),
      h("p",{},"BLCa77 minus BLCa98 ",h("b",{},signed(gap))),
      bounds?h("p",{},"Conditional difference interval ",h("b",{},signed(bounds.low)+" to "+signed(bounds.high))):null,
      h("small",{},"Same-study comparison at equal fibroblast fractions. GSE190772/1 has its own expression background."),
      h("small",{},reduced.checked?"GSE190772/1 has a unique mapping for EPCAM only.":"The original signature retains shared lineage markers."));
    raw.replaceChildren(recordTable("Mixture values and sources",["Model","Library","Fibroblasts","Median","2.5%","97.5%","Change from 0%","Eligible / draws"],
      grad.map(r=>Object.assign([short(r.model),r.library,r.pct+"%",signed(r.median),signed(r.low),signed(r.high),signed(r.change),r.n+" / "+r.draws],{record:r})),{exportData:matches=>objectSheet(matches.map(r=>r.record))}),
      h("p",{class:"note"},"P1 figure 5C/D, Three libraries contain ≥20 eligible epithelial and fibroblast cells per group. Common-support fibroblast / epithelial denominators: "+
        data.effects.map(r=>short(r.model)+" "+r.fibroblast+" / "+r.epithelial).join(", ")+"."));
  }
  render();
  for(const control of [metric,sample,reduced])control.onchange=render;
  increment.onchange=()=>{
    const prior=sliderSteps[Number(range.value)];
    sliderSteps=increment.value==="observed"?steps:steps.filter(p=>p%Number(increment.value)===0);
    range.max=sliderSteps.length-1;
    range.value=sliderSteps.indexOf(sliderSteps.reduce((best,p)=>Math.abs(p-prior)<Math.abs(best-prior)?p:best));
    render();
  };
  range.oninput=render;
}

async function singleCell(ctx){
  const data=await ctx.api("/api/research/cell/admixture");
  if(ctx.signal.aborted)return;
  const host=ctx.legacy.h("div",{class:"rc-atlas"});ctx.root.replaceChildren(host);
  await showCellSignatures(host,ctx.params,{...native(ctx),...detection(ctx,data)});
  if(!ctx.signal.aborted)simulator(ctx,data);
}

async function confounding(ctx){
  const {h}=ctx.legacy;
  const data=await ctx.api("/api/research/cell/pathway-overview");
  if(ctx.signal.aborted)return;
  const options=await ctx.legacy.frozen("signature-pathways/options",{},ctx.signal);
  if(ctx.signal.aborted)return;
  let selected=readSelection(options,ctx.params);
  let request, selectedColumn=-1;
  const graph=h("div",{class:"rc-heatmap",role:"img","aria-label":"Heatmap of median adjusted minus raw correlation across libraries and drug signatures"});
  const full=data.cells.reduce((n,c)=>n+c.full,0),partial=data.cells.reduce((n,c)=>n+c.partial,0);
  const within=data.cells.filter(c=>!data.libraries[c.column].libraryOnly).reduce((n,c)=>n+c.full,0);
  const scroller=h("div",{class:"rc-heat-scroll"},graph);
  const labels=new Map(),groups=[];
  data.libraries.forEach((lib,i)=>{
    if(!i||lib.study!==data.libraries[i-1].study){groups.push(lib.study);labels.set(i,groups.length);}
  });
  const available=data.cells.filter(c=>c.delta!==null);
  const overview=h("section",{class:"panel rc-overview"},h("div",{class:"figure-heading"},h("h2",{},"Pan-atlas overview")),
    h("p",{class:"note"},"Median adjusted minus raw correlation on common observations. Select a library and drug to inspect its Hallmark pathways."),
    h("div",{class:"rc-stats"},h("span",{},h("b",{},data.libraries.length)," libraries"),h("span",{},h("b",{},groups.length)," studies"),
      h("span",{},h("b",{},within.toLocaleString("en-US"))," within-line, full adjustment"),
      h("span",{title:full.toLocaleString("en-US")+" full-adjustment results across both scopes"},h("b",{},partial.toLocaleString("en-US"))," partial, both scopes")),
    scroller,h("p",{class:"rc-heat-key"},h("i",{}),"Unavailable. "+available.length.toLocaleString("en-US")+" of "+data.cells.length+" library–drug medians estimable."));
  const selectionLabel=h("strong",{class:"rc-current-scope","aria-live":"polite"});
  overview.querySelector(".rc-heat-key").prepend(selectionLabel);
  const detail=h("section",{class:"rc-associations",tabindex:"-1","aria-label":"Selected Hallmark associations"});
  const libraryView=h("div",{hidden:true});
  const toggle=h("button",{type:"button",class:"subtle","aria-pressed":"false"},"Library table");
  overview.firstChild.append(toggle);
  overview.append(libraryView);
  ctx.root.replaceChildren(overview,detail);
  const unavailable=data.cells.filter(c=>c.delta===null);
  ctx.signal.addEventListener("abort",()=>request?.abort(),{once:true});
  async function update(params, navigate=false, column=-1){
    request?.abort();request=new AbortController();
    const signal=request.signal;
    selected=readSelection(options,params);
    selectedColumn=column>=0?column:data.libraries.findIndex(l=>l.strata.some(s=>s.id===selected?.stratum) && (!params.library||l.library===params.library));
    if(selectedColumn<0)selectedColumn=data.libraries.findIndex(l=>l.strata.some(s=>s.id===selected?.stratum));
    const library=data.libraries[selectedColumn];
    selectionLabel.textContent=library?library.library+", "+selected.drug:"";
    if(navigate){
      const query={...selected,library:data.libraries[selectedColumn]?.library,mode:new URLSearchParams(location.hash.split("?")[1]).get("mode")};
      const url=ctx.legacy.url("confounding-pathways",query);
      if(url!==location.hash)history.pushState(null,"",url);
    }
    plot.setOption({series:[{data:available.map(cellStyle)},{data:unavailable.map(cellStyle)}]});
    detail.replaceChildren();
    try{
      await showSignaturePathways(detail,params,{...native(ctx),signal,options,onSelectionChange:next=>update(next,true)});
      if(navigate&&!signal.aborted){detail.focus({preventScroll:true});detail.scrollIntoView({block:"start"});}
    }catch(error){if(!signal.aborted)detail.replaceChildren(h("p",{class:"error",role:"alert"},error.message));}
  }
  function go(i,j){
    const col=data.libraries[i];
    const stratum=col.strata.find(s=>s.id===selected?.stratum)||col.strata[0];
    if(stratum)update({technology:col.technology,study:col.study,stratum:stratum.id,drug:data.drugs[j]},true,i);
  }
  const escaped=ctx.esc;
  const value=c=>[c.column,c.drug,c.delta??0];
  const cellStyle=c=>({value:value(c),itemStyle:{
    ...(c.delta===null?{color:"#dedee7"}:{}),
    ...(c.column===selectedColumn&&data.drugs[c.drug]===selected?.drug?{borderWidth:2,borderColor:"#241346"}:{})}});
  const limit=Math.max(...available.map(c=>Math.abs(c.delta)));
  function placeHeatmapTip(point,params,tip,cell,size){
    // ECharts supplies the rendered cell rectangle in chart coordinates, including after zoom.
    const origin=graph.getBoundingClientRect(),margin=8,gap=10;
    const left=origin.left+(cell?.x??point[0]),top=origin.top+(cell?.y??point[1]);
    const right=left+(cell?.width??0),bottom=top+(cell?.height??0);
    const viewport=document.documentElement;
    const [width,height]=size.contentSize;
    const clamp=(value,min,max)=>Math.max(min,Math.min(value,max));
    const centeredX=clamp((left+right-width)/2,margin,viewport.clientWidth-width-margin);
    const centeredY=clamp((top+bottom-height)/2,margin,viewport.clientHeight-height-margin);
    let x=centeredX,y;
    if(top-gap-height>=margin)y=top-gap-height;
    else if(bottom+gap+height<=viewport.clientHeight-margin)y=bottom+gap;
    else if(right+gap+width<=viewport.clientWidth-margin){x=right+gap;y=centeredY;}
    else if(left-gap-width>=margin){x=left-gap-width;y=centeredY;}
    else y=top>viewport.clientHeight-bottom?top-gap-height:bottom+gap;
    return [x-origin.left,y-origin.top];
  }
  const plot=ctx.chart(graph,{animation:false,grid:{left:93,right:12,top:36,bottom:78},
    visualMap:{type:"continuous",seriesIndex:0,dimension:2,min:-limit,max:limit,precision:2,
      orient:"horizontal",bottom:1,left:"center",text:["Positive","Negative"],calculable:false,
      inRange:{color:["#326898","#a7c9d6","#f7f5ef","#e7aa93","#ad403f"]}},
    tooltip:{renderMode:"html",appendTo:document.body,confine:false,enterable:false,transitionDuration:0,
      className:"rc-heat-tip",position:placeHeatmapTip,formatter:p=>{
      const [i,j]=p.value,c=data.cells[i*data.drugs.length+j],l=data.libraries[i];
      return [escaped(l.study)+", "+escaped(l.library),escaped(data.drugs[j])+", Δ "+(c.delta===null?"unavailable":signed(c.delta)),
        c.comparable+" / "+c.candidates+" comparable, "+c.full+" full, "+c.partial+" partial",l.libraryOnly?"Library descriptive":"Within line"].join("<br>");
    }},
    xAxis:{type:"category",data:data.libraries.map(l=>l.library),name:"Study groups",nameLocation:"middle",nameGap:24,
      axisLabel:{interval:0,formatter:(_,i)=>labels.get(i)||""},axisTick:{alignWithLabel:true,interval:i=>labels.has(i)},
      splitLine:{show:true,interval:i=>labels.has(i),lineStyle:{color:"#4f4d66",width:1.2}}},
    yAxis:{type:"category",data:data.drugs,axisLabel:{fontSize:11,interval:0},axisTick:{show:false}},
    series:[{name:"Median Δ",type:"heatmap",data:available.map(cellStyle)},
      {name:"Unavailable",type:"heatmap",data:data.cells.filter(c=>c.delta===null).map(cellStyle)}]});
  plot.on("click","series",e=>{if(e.value)go(e.value[0],e.value[1]);});
  // Scrolling the narrow chart moves the cell under a stationary pointer.
  scroller.addEventListener("scroll",()=>plot.dispatchAction({type:"hideTip"}),{passive:true,signal:ctx.signal});
  function record(c){
    const l=data.libraries[c.column];
    return {release:data.release,study:l.study,technology:l.technology,library:l.library,scope:l.libraryOnly?"library descriptive":"within line",
      drug:data.drugs[c.drug],median_adjusted_minus_raw:c.delta,comparable:c.comparable,candidates:c.candidates,full:c.full,partial:c.partial};
  }
  const download=exportMenu("Library and drug estimates",()=>objectSheet(data.cells.map(record)));
  overview.firstChild.append(download);
  toggle.onclick=()=>{
    const table=libraryView.hidden;
    libraryView.hidden=!table;scroller.hidden=table;overview.querySelector(".rc-heat-key").hidden=table;download.hidden=table;
    toggle.textContent=table?"Heatmap":"Library table";toggle.setAttribute("aria-pressed",String(table));
    if(!table){plot.resize();return;}
    if(!libraryView.childElementCount)libraryView.append(recordTable("Library and drug estimates",["Study group","Study","Library","Scope",...data.drugs],
      data.libraries.map((col,i)=>Object.assign([groups.indexOf(col.study)+1,col.study,col.library,col.libraryOnly?"Library descriptive":"Within line",...data.drugs.map((d,j)=>{
        const v=data.cells[i*data.drugs.length+j].delta;
        return h("button",{type:"button",class:"rc-cell-link",onclick:()=>go(i,j),"aria-label":col.library+", "+d},v===null?"Unavailable":signed(v));
      })],{column:i})),{pageSize:6,exportData:rows=>objectSheet(rows.flatMap(r=>data.cells.slice(r.column*data.drugs.length,(r.column+1)*data.drugs.length).map(record)))}));
  };
  await update(ctx.params);

}

window.ODRPModules??={};
window.ODRPModules["single-cell-atlas"]=singleCell;
window.ODRPModules["confounding-pathways"]=confounding;
