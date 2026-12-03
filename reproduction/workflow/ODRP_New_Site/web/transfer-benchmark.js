import {exportMenu,objectSheet} from "./data-export.js";
import {bindFigureHover} from "./figure-hover.js?v=1";
const COHORTS = [
  {id:"GSE103990", name:"GSE103990", material:"Bladder, intact organoids"},
  {id:"GSE280749", name:"GSE280749", material:"Urinary tract, dissociated cells"},
  {id:"Tiriac 2018", name:"Tiriac 2018", material:"Pancreas, intact organoids"},
  {id:"HRA002013", name:"Changhai", material:"Pancreas, dissociated cells"},
];
const MODELS = {Ridge:"Ridge", ElasticNet:"ElasticNet", Rank50:"50-gene signature"};
const LINES = {solid:"Solid-tumor", all:"Pan-cancer"};
const BASES = {e2f:"vs. E2F proliferation", chance:"vs. 50% chance"};
const KINASE = "Kinase & signaling modulators";
const pct = x => (100*x).toFixed(1)+"%";
const pp = x => (Math.abs(x)<0.0005?"":x>0?"+":"−")+(100*Math.abs(x)).toFixed(1)+" pp";
const above = x => x>1e-10;
const median = xs => {
  const sorted = [...xs].sort((a,b)=>a-b);
  return (sorted[(sorted.length-1)>>1]+sorted[sorted.length>>1])/2;
};
const unique = xs => [...new Set(xs)];
const bounds = xs => {
  const low=Math.min(...xs), high=Math.max(...xs);
  return low===high?String(low):low+"–"+high;
};
function comparison(v, base) {
  if(base==="e2f") return {value:v.delta, lo:v.delta_lo, hi:v.delta_hi, donor:v.donor_delta};
  return {value:v.concordance-.5, lo:v.c_lo-.5, hi:v.c_hi-.5, donor:v.donor_c-.5};
}

function scaleFor(rows) {
  const min=Math.min(-10,10*Math.floor(10*Math.min(...rows.map(r=>r.effect.lo))));
  const max=Math.max(10,10*Math.ceil(10*Math.max(...rows.map(r=>r.effect.hi))));
  return value => 100*(100*value-min+1)/(max-min+2);
}

function scaleLabels(scale) {
  return [-80,-40,0,40,80].filter(n=>scale(n/100)>=1 && scale(n/100)<=99)
    .map(n=>`<span style="left:${scale(n/100)}%">${n<0?"−"+(-n):n>0?"+"+n:n}</span>`).join("");
}

function interval(r, scale) {
  const {lo,hi,value}=r.effect;
  return `<span class="bt-track" aria-hidden="true" style="--zero:${scale(0)}%;--lo:${scale(lo)}%;--hi:${scale(hi)}%;--point:${scale(value)}%">
    <i class="bt-zero"></i><i class="bt-ci"></i><i class="bt-dot"></i></span>`;
}

function effectLabel(r) {
  return `${r.drug} in ${r.study}, ${pp(r.effect.value)} (95% CI ${pp(r.effect.lo)} to ${pp(r.effect.hi)}), ${r.donors} donors`;
}

function forest(rows, fixedDrugs, esc) {
  const eligible=rows.filter(r=>r.v.eligible);
  const scale=scaleFor(eligible);
  const byCell=new Map(rows.map(r=>[r.cid+"/"+r.study,r]));
  const header=COHORTS.map(c=>{
    const donors=eligible.filter(r=>r.study===c.id).map(r=>r.donors);
    return `<th scope="col">${c.name}<small>${c.material}</small><small>${donors.length?bounds(donors)+" donors":"No eligible groups"}</small></th>`;
  }).join("");
  const body=fixedDrugs.map(drug=>{
    const cells=COHORTS.map(c=>{
      const r=byCell.get(drug.cid+"/"+c.id);
      if(!r) return '<td class="bt-missing" aria-label="No matched assay"></td>';
      if(!r.v.eligible) return `<td class="bt-missing" title="Sensitive and resistant arms: ${r.v.arms.join(" / ")} of 25 genes">Low coverage</td>`;
      const label=esc(effectLabel(r));
      return `<td><button type="button" class="bt-cell ${above(r.effect.value)?"bt-gain":"bt-loss"}" data-group="${r.id}" aria-label="${label}">${interval(r,scale)}</button></td>`;
    }).join("");
    return `<tr><th scope="row">${esc(drug.drug)}</th>${cells}</tr>`;
  }).join("");
  return `<div class="bt-pan" tabindex="0" aria-label="Four-cohort forest plot"><table class="bt-forest" style="--zero:${scale(0)}%">
    <thead><tr><th scope="col">Drug</th>${header}</tr></thead><tbody>${body}</tbody>
    <tfoot aria-hidden="true"><tr><th></th>${COHORTS.map(()=>`<td><div class="bt-axis">${scaleLabels(scale)}</div></td>`).join("")}</tr></tfoot>
    </table></div>`;
}

function rankings(rows, esc) {
  const eligible=rows.filter(r=>r.v.eligible);
  const scale=scaleFor(eligible);
  const kinase=eligible.filter(r=>r.className===KINASE);
  const bladder=kinase.filter(r=>r.study===COHORTS[0].id);
  const concentration=`${bladder.length}/${kinase.length} groups from 1 bladder cohort, n = ${bounds(bladder.map(r=>r.donors))} donors`;
  const panels=COHORTS.map(c=>{
    const subset=rows.filter(r=>r.study===c.id);
    const classes=unique(subset.map(r=>r.className)).sort((a,b)=>(a===KINASE?-1:b===KINASE?1:a.localeCompare(b)));
    const facets=classes.map(name=>{
      const sorted=subset.filter(r=>r.className===name).sort((a,b)=>Number(b.v.eligible)-Number(a.v.eligible)||b.effect.value-a.effect.value||a.drug.localeCompare(b.drug));
      const bars=sorted.map(r=>{
        if(!r.v.eligible) return `<div class="bt-omitted"><span>${esc(r.drug)}</span><small>Low coverage, ${r.v.arms.join("/")} of 25 genes per arm</small></div>`;
        const label=esc(effectLabel(r));
        return `<button type="button" data-group="${r.id}" class="bt-rank ${above(r.effect.value)?"bt-gain":"bt-loss"}" aria-label="${label}">
          <span>${esc(r.drug)}</span>${interval(r,scale)}<b>${pp(r.effect.value)}</b></button>`;
      }).join("");
      return `<section class="bt-facet"><h5>${esc(name)}</h5>${name===KINASE?`<p class="bt-sampling">${concentration} across the full benchmark.</p>`:""}${bars}</section>`;
    }).join("");
    return `<section class="bt-cohort"><header><h4>${c.name}</h4><small>${c.material}, ${subset.filter(r=>r.v.eligible).length}/${subset.length} eligible groups</small>
      <div class="bt-rank-axis" aria-hidden="true"><span>Drug</span><div class="bt-axis">${scaleLabels(scale)}</div><span>Δ (pp)</span></div></header>${facets}</section>`;
  }).join("");
  return `<div class="bt-rankscroll" tabindex="0" aria-label="Ranked drugs by cohort and pharmacological class">${panels}</div>`;
}

function donorPoints(points) {
  const donors=new Map();
  for(const p of points){
    if(!donors.has(p.donor)) donors.set(p.donor,[]);
    donors.get(p.donor).push(p);
  }
  return [...donors].map(([donor,stocks])=>({
    id:donor, donor, measured:median(stocks.map(p=>p.measured)), prediction:median(stocks.map(p=>p.prediction)),
    e2f:median(stocks.map(p=>p.e2f)), members:stocks.map(p=>p.id).join(", "),
  }));
}

function plotScores(ctx,node,points,key,xName,yName,color) {
  const {esc}=ctx;
  const axis=name=>({type:"value",name,nameLocation:"middle",nameGap:35,scale:true,
    splitNumber:4,axisLabel:{fontSize:10},splitLine:{lineStyle:{color:"#e9e9ef"}}});
  ctx.chart(node,{
    grid:{top:18,left:63,right:22,bottom:60},aria:{enabled:true},
    xAxis:axis(xName),yAxis:{...axis(yName),nameGap:45},
    tooltip:{trigger:"item",confine:true,className:"bt-score-tip",borderColor:color,formatter:({data})=>{
      const p=points[data[2]];
      const rows=[[p.members?"Stocks":"Donor",p.members||p.donor],[xName,p[key].toPrecision(4)],[yName,p.measured.toPrecision(4)]];
      return `<strong><i style="background:${color}"></i>${esc(p.id)}</strong><dl>${rows.map(([label,value])=>`<dt>${esc(label)}</dt><dd>${esc(value)}</dd>`).join("")}</dl>`;
    }},
    series:[{type:"scatter",symbolSize:8,itemStyle:{color,opacity:.82},
      data:points.map((p,i)=>[p[key],p.measured,i])}],
  });
}

function drawDetail(ctx, detail, r, state, focus=false) {
  const {esc}=ctx, label=MODELS[state.method], v=r.v;
  const stocks=r.stocks.map(([id,donor,measured,e2f],i)=>({id,donor,measured,e2f,prediction:v.predictions[i]}));
  const points=state.equal?donorPoints(stocks):stocks;
  const unit=state.equal?"donors":"stocks";
  const charts=[["prediction",label+" 2D score","#5651a6"],["e2f","E2F proliferation score","#177866"]];
  const cohort=COHORTS.find(c=>c.id===r.study);
  detail.hidden=false;
  detail.innerHTML=`<header class="bt-detail-head"><div><h3 tabindex="-1">${esc(r.drug)} in ${esc(cohort.name)}</h3>
    <p>${esc(cohort.material)}, ${esc(LINES[state.lineage])} training, ${stocks.length} stocks / ${r.donors} donors</p></div>
    <label class="bt-toggle"><input type="checkbox" data-equal ${state.equal?"checked":""}> Equal donor weighting</label><span data-download></span></header>
    <div class="bt-detail-stats"><span>${esc(label)} <b>${pct(state.equal?v.donor_c:v.concordance)}</b></span>
      <span>E2F <b>${pct(state.equal?v.donor_base:v.baseline)}</b></span>
      <span>Δ ${BASES[state.base]} <b>${pp(state.equal?r.effect.donor:r.effect.value)}</b></span></div>
    <p class="bt-precision">Stock estimate ${pp(r.effect.value)} (95% CI ${pp(r.effect.lo)} to ${pp(r.effect.hi)}), donor estimate ${pp(r.effect.donor)}</p>
    <div class="bt-scatters">${charts.map(([key,name])=>`<figure><figcaption>${esc(name)} vs. measured ${r.outcome}</figcaption><div data-score="${key}" class="rb-chart" role="img" aria-label="${esc(r.drug+" "+r.study+" "+name+" vs. "+r.outcome)}"></div></figure>`).join("")}</div>
    <p class="bt-precision">${state.equal?"Each point is one donor, using within-donor medians for both scores and measured response.":"Each point is one stock with both scores and a measured response."} Higher ${r.outcome} indicates greater measured sensitivity.</p>`;
  detail.querySelector("[data-download]").replaceWith(exportMenu("Paired "+unit,()=>objectSheet(points.map(p=>({id:p.id,donor:p.donor,...(p.members?{stocks:p.members}:{}),model_score:p.prediction,E2F:p.e2f,[r.outcome]:p.measured}))),{filename:[r.id,state.method,state.lineage,unit].join("-")}));
  for(const [key,name,color] of charts) plotScores(ctx,detail.querySelector('[data-score="'+key+'"]'),points,key,name,r.outcome,color);
  if(focus) {
    detail.querySelector("h3").focus({preventScroll:true});
    detail.scrollIntoView({block:"start"});
  }
}

function overview(ctx, root, data) {
  const {esc}=ctx;
  const state={method:"Ridge",lineage:"solid",base:"e2f",scope:"rep",equal:false,selected:null};
  const drugGroups=new Map();
  for(const g of data.groups){
    if(!drugGroups.has(g.cid)) drugGroups.set(g.cid,[]);
    drugGroups.get(g.cid).push(g);
  }
  // Use the frozen primary forest's order across controls so rows stay comparable.
  const repeated=[...drugGroups.values()].filter(gs=>unique(gs.map(g=>g.study)).length>=2)
    .map(gs=>({...gs[0],worst:Math.min(...gs.map(g=>g.variants["solid-Ridge"].delta))}))
    .sort((a,b)=>b.worst-a.worst||a.drug.localeCompare(b.drug));
  const repIds=new Set(repeated.map(g=>g.cid));
  const landing=data.groups.find(g=>g.id===ctx.params.group && g.study===ctx.params.study);
  if(landing){state.selected=landing.id;if(!repIds.has(landing.cid))state.scope="all";}
  const scopes={rep:repeated.length+" replicated drugs (≥2 cohorts)",all:"All "+drugGroups.size+" drugs"};
  function select(name,key,items) {
    return `<label>${name}<select data-option="${key}">${Object.entries(items).map(([v,t])=>`<option value="${v}"${v===state[key]?" selected":""}>${esc(t)}</option>`).join("")}</select></label>`;
  }
  root.innerHTML=`<div class="bt-controls"><div class="bt-fields">${select("Model","method",MODELS)}${select("Training Lineage","lineage",LINES)}
    ${select("Reference Baseline","base",BASES)}${select("Filter","scope",scopes)}</div>
    <div class="bt-lineage"><strong>Solid-tumor vs. pan-cancer</strong><span><b>${Math.round(100*data.replacement)}%</b> median 50-gene signature replacement</span>
    <span><b>${pp(data.ridgeChange)}</b> median paired change in Ridge concordance</span></div></div>
    <div class="bt-kpis" aria-live="polite"></div><section class="bt-chart-card"></section><section class="bt-detail" hidden></section>`;
  const kpis=root.querySelector(".bt-kpis"), chart=root.querySelector(".bt-chart-card"), detail=root.querySelector(".bt-detail");
  let displayed=[];
  const preview=bindFigureHover(chart,"[data-group]",el=>{
    const r=displayed.find(row=>row.id===el.dataset.group);
    return {title:r.drug+" in "+r.study,rows:[["Stocks / donors",r.stocks.length+" / "+r.donors],
      [MODELS[state.method]+" concordance",pct(r.v.concordance)],["E2F baseline",pct(r.v.baseline)],
      ["Δ "+BASES[state.base],pp(r.effect.value)],["95% CI",pp(r.effect.lo)+" to "+pp(r.effect.hi)],["Donor-weighted Δ",pp(r.effect.donor)]]};
  },ctx.signal,"Tap again for paired scatterplots.");
  function redraw() {
    preview.hide();
    const all=data.groups.map(g=>{
      const v=g.variants[state.lineage+"-"+state.method];
      return {...g,v,effect:comparison(v,state.base)};
    });
    const eligible=all.filter(r=>r.v.eligible), label=MODELS[state.method], e2f=state.base==="e2f";
    const stats=[
      ["Evaluated Groups",String(eligible.length),unique(eligible.map(r=>r.cid)).length+" drugs across all cohorts"],
      ["Median "+label+" Concordance",pct(median(eligible.map(r=>r.v.concordance))),LINES[state.lineage]+" training"],
      [e2f?"Median E2F Baseline":"Chance Baseline",e2f?pct(median(eligible.map(r=>r.v.baseline))):"50.0%",e2f?"Fixed proliferation score":"Random pair ordering"],
      [label+" > "+(e2f?"E2F":"chance"),eligible.filter(r=>above(r.effect.value)).length+" / "+eligible.length,"Median Δ "+pp(median(eligible.map(r=>r.effect.value)))],
    ];
    kpis.innerHTML=stats.map(([title,value,note])=>`<div><span>${esc(title)}</span><strong>${esc(value)}</strong><small>${esc(note)}</small></div>`).join("");
    const rep=state.scope==="rep";
    displayed=rep?all.filter(r=>repIds.has(r.cid)):all;
    const qualified=displayed.filter(r=>r.v.eligible);
    const ref=e2f?"E2F":"50% chance";
    chart.innerHTML=`<div class="bt-figure-head"><div><h2>${rep?"Replicated drugs across cohorts":"Drug rankings by cohort and class"}</h2>
      <p>${esc(label)} minus ${ref} (concordance difference in percentage points)</p></div>
      <div class="bt-key"><span class="bt-up">Higher</span><span class="bt-down">Equal or lower</span></div></div>
      ${rep?forest(displayed,repeated,esc):rankings(displayed,esc)}
      <div class="bt-figure-foot"><strong>${qualified.length} of ${displayed.length} displayed groups eligible</strong>
      <span>Pointwise 95% donor-bootstrap intervals. Hover for concordance and donor estimates. Select for paired scatterplots.${rep?" Blank cells have no matched assay.":""}${qualified.length<displayed.length?" Low coverage requires review (minimum 20/25 genes in each arm).":""}</span></div>
      <p class="bt-source">Exploratory benchmark, ${esc(data.training)}, ${esc(data.date)}</p>`;
    const selected=qualified.find(r=>r.id===state.selected);
    if(selected) choose(selected,false);
    else {state.selected=null;detail.hidden=true;detail.replaceChildren();}
  }
  function choose(row,focus){
    preview.hide();
    state.selected=row.id;
    chart.querySelectorAll("[data-group]").forEach(b=>b.setAttribute("aria-pressed",String(b.dataset.group===row.id)));
    drawDetail(ctx,detail,row,state,focus);
  }
  chart.addEventListener("click",e=>{
    const button=e.target.closest("[data-group]");
    if(button) choose(displayed.find(r=>r.id===button.dataset.group),true);
  });
  root.addEventListener("change",e=>{
    const key=e.target.dataset.option;
    if(key){state[key]=e.target.value;redraw();return;}
    if(e.target.hasAttribute("data-equal")){
      state.equal=e.target.checked;
      drawDetail(ctx,detail,displayed.find(r=>r.id===state.selected),state);
      detail.querySelector("[data-equal]").focus({preventScroll:true});
    }
  });
  redraw();
}

export async function renderBenchmark(ctx,renderStressTest,recordEvidence) {
  const {root,params}=ctx;
  const deep=["stress","matched","waterfall","provenance","record"].includes(params.view)||
    (!params.view && Boolean(params.study||params.drug||params.model||params.signature));
  const href=view=>{
    const query=new URLSearchParams();
    if(view==="stress") query.set("view","stress");
    if(params.origin) query.set("origin",params.origin);
    if(params.record) query.set("record",params.record);
    return "#signature-benchmark"+(query.size?"?"+query:"");
  };
  root.innerHTML=`<nav class="bt-nav" aria-label="Signature Benchmark views"><a href="${ctx.esc(href("overview"))}" ${deep?"":'aria-current="page"'}>2D-to-PDO Transfer Overview</a>
    <a href="${ctx.esc(href("stress"))}" ${deep?'aria-current="page"':""}>Cohort Stress-Test Deep Dive</a></nav><div class="bt-body"></div>`;
  const body=root.querySelector(".bt-body");
  if(params.view==="record"){await recordEvidence({...ctx,root:body});return;}
  if(deep){await renderStressTest({...ctx,root:body});return;}
  const data=await ctx.api("/assets/transfer-benchmark-data.json?v=1");
  if(!ctx.signal.aborted) overview(ctx,body,data);
}
