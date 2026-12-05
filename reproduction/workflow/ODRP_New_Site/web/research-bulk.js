import {exportMenu,objectSheet} from "./data-export.js";
import {originatingSearch} from "./assay-navigation.js";
import {dataTable} from "./data-table.js";
(() => {
  "use strict";
  const modules = window.ODRPModules ||= {};
  const prefix = "/api/research/bulk/";
  const palette = ["#5954aa", "#1a7777", "#ad592e", "#4e72aa", "#8f527b", "#8a7226", "#42714b", "#79583e", "#647187"];
  const escape = value => String(value ?? "").replace(/[&<>"']/g, c => ({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;","'":"&#39;"}[c]));
  const num = (value, digits = 3) => value == null || value === "" ? "—" : Number(value).toLocaleString("en-US", {maximumFractionDigits:Number.isInteger(digits) ? digits : 3});
  const pct = value => num(100 * value, 1) + "%";
  const uniq = values => [...new Set(values)].sort((a,b) => a.localeCompare(b, "en", {numeric:true}));
  const options = (items, current) => items.map(x => {
    const [id,label] = Array.isArray(x) ? x : [x,x];
    return `<option value="${escape(id)}"${id === current ? " selected" : ""}>${escape(label)}</option>`;
  }).join("");
  const field = (caption, key, items, value) => `<label>${escape(caption)}<select data-field="${key}">${options(items,value)}</select></label>`;
  const qurl = (action, obj) => prefix + action + "?" + new URLSearchParams(obj);
  const graph = (id, text, tall = false) => `<div class="rb-chart${tall ? " rb-tall" : ""}" data-chart="${id}" role="img" aria-label="${escape(text)}"></div>`;
  const panel = (title, content) => `<section class="rb-card"><h3>${escape(title)}</h3>${content}</section>`;
  const note = text => `<p class="rb-note">${escape(text)}</p>`;
  const badge = arr => `<div class="rb-badges">${arr.map(v => `<span>${escape(v)}</span>`).join("")}</div>`;
  const empty = text => `<p class="rb-empty" role="status">${escape(text)}</p>`;
  const chip = (key,text) => `<button type="button" data-preset="${key}">${escape(text)}</button>`;
  const kpis=items=>`<div class="rb-kpis">${items.map(([title,value,sub])=>`<div><small>${escape(title)}</small><strong>${escape(value)}</strong><small>${escape(sub)}</small></div>`).join("")}</div>`;
  const base = {animation:false, color:palette, grid:{top:32,bottom:57,left:68,right:22,containLabel:true},
    textStyle:{fontFamily:'system-ui, sans-serif',color:'#44465e',fontSize:11},tooltip:{confine:true},
    aria:{enabled:true,decal:{show:false}}};
  const axis = (name,extra={}) => ({type:"value",name,nameLocation:"middle",nameGap:31,splitLine:{lineStyle:{color:"#ebedf5"}},
    nameTextStyle:{fontSize:11},...extra});
  const labelPath = name => name.replace(/^HALLMARK_/,"").replace(/_/g," ").toLowerCase();
  const studyLabel = s => s === "HRA002013" ? "Changhai (HRA002013)" : s;
  function err(section,e){section.innerHTML=empty(e.message || String(e));}
  function sourceLink(id,params={}) {return "#assay-details?"+new URLSearchParams({id,...originatingSearch(params)});}
  function addTable(ctx,node,title,rows,columns,onPick) {
    return dataTable({host:node,title,rows,onPick,exportData:objectSheet,
      columns:columns.map(([key,label,format])=>({key,label,format,render:r=>{
        const value=format?format(r[key],r):r[key];
        let href;
        if(key==="model" && r.records) href=sourceLink(r.records.split(" | ")[0]);
        if(key==="origin_record" && r[key]) href=sourceLink(r[key]);
        if(key==="benchmark_link" && r[key]) href=r[key];
        return href?ctx.legacy.h("a",{href},key==="benchmark_link"?"Compare signatures":value):value;
      }}))});
  }
  function trend(points){
    if(points.length<2)return [];
    const mx=points.reduce((s,p)=>s+p.x,0)/points.length,my=points.reduce((s,p)=>s+p.y,0)/points.length;
    const den=points.reduce((s,p)=>s+(p.x-mx)**2,0);if(!den)return [];
    const slope=points.reduce((s,p)=>s+(p.x-mx)*(p.y-my),0)/den;
    return [Math.min(...points.map(p=>p.x)),Math.max(...points.map(p=>p.x))].map(x=>[x,my+slope*(x-mx)]);
  }
  function scatter(ctx, node, points, xName, yName, category, describe, targetModel){
    const cats=uniq(points.map(category));
    const series=cats.map((c,i)=>({name:c,type:"scatter",symbol:["circle","diamond","triangle","rect"][i%4],symbolSize:9,
      data:points.filter(p=>category(p)===c).map(p=>({value:[p.x,p.y],point:p,
        itemStyle:targetModel && (targetModel===p.model||p.model.split("/").pop()===targetModel.split("/").pop())?{borderWidth:3,borderColor:"#171729"}:undefined}))}));
    series.push({type:"line",name:"Linear trend",symbol:"none",silent:true,lineStyle:{width:1.6,type:"dashed",color:"#7b7895"},data:trend(points)});
    ctx.chart(node,{...base,grid:{...base.grid,left:82},legend:{type:"scroll",top:0,data:cats},xAxis:axis(xName,{scale:true}),yAxis:axis(yName,{scale:true,nameGap:58}),
      tooltip:{confine:true,formatter:p=>p.data.point ? describe(p.data.point).map(escape).join("<br>") : "Linear trend"},series});
  }
  async function recordEvidence(ctx) {
    const {params,root}=ctx,{h,display}=ctx.legacy;
    const info=await ctx.api("/api/catalog/record?"+new URLSearchParams({id:params.record}));
    const row=info.record,query=new URLSearchParams({record:row.record_id,groups:"0",size:"100"});
    const [paired,stocks]=await Promise.all(["paired","stocks"].map(k=>ctx.api("/api/records/"+k+"?"+query)));
    if(ctx.signal.aborted)return;
    const scope={study:row.study,drug:row.signature||row.drug,model:row.model,record:row.record_id};
    if(params.origin)scope.origin=params.origin;
    const links=h("nav",{class:"rb-chips","aria-label":"Related benchmark views"});
    function benchmarkLink(title,extra){links.append(h("a",{href:"#signature-benchmark?"+new URLSearchParams({...scope,...extra})},title));}
    if(params.group)benchmarkLink("Compare 2D predictions in this cohort",{view:"transfer",group:params.group});
    if(["HRA002013","Tiriac 2018"].includes(row.study)&&["Paclitaxel","Oxaliplatin"].includes(scope.drug))
      benchmarkLink("Compare signatures in this cohort",{view:"matched"});
    if(["GSE172016","GSE217956"].includes(row.study))benchmarkLink("View dose and readout evidence",{view:"provenance"});
    root.replaceChildren(h("h2",{},row.drug+" in "+row.model),h("p",{class:"record-scope"},row.study+", "+row.endpoint+" (",h("a",{href:sourceLink(row.record_id,params)},row.record_id),")"),links);
    const fields=[["研究","Study"],["来源株号","Line"],["签名","Signature"],["终点","Endpoint"],["实测汇总","Measured response"],["作者实测组","Author group"],["Score","Signature score"],["Group","Expression group"],["原因","Eligibility note"]];
    for(const [title,result,cols] of [["Measured assay and signature",paired,fields],["Line signature scores",stocks,[["研究","Study"],["来源株号","Line"],["条件","Condition"],["签名","Signature"],["Score","Signature score"],["Group","Expression group"],["RNA时序","RNA timing"]]]]){
      if(result.rows.length)root.append(dataTable({title,rows:result.rows,columns:cols.map(([key,label])=>({
        key,label,value:r=>typeof r[key]==="string" && r[key]!==""?display(r[key],key):r[key],format:v=>display(v,key)
      }))}));
    }
  }
  async function expressionRecord(ctx){
    const {h,display}=ctx.legacy,{params,root}=ctx;
    const info=await ctx.api("/api/catalog/record?"+new URLSearchParams({id:params.record}));
    if(ctx.signal.aborted)return;
    const row=info.record,gene=params.gene||"ABCB1";
    const input=h("input",{type:"search",value:gene,required:true,"aria-label":"Gene symbol or Ensembl ID"});
    const form=h("form",{class:"rb-filters"},h("label",{},"Gene symbol or Ensembl ID",input),h("button",{type:"submit"},"Look up gene"));
    form.onsubmit=e=>{e.preventDefault();location.hash="#pdo-biomarkers?"+new URLSearchParams({...params,gene:input.value.trim()});};
    const heading=h("h2",{},gene+" expression in "+row.model),result=h("div",{});
    root.replaceChildren(heading,h("p",{class:"record-scope"},row.study+", "+row.drug+" (",h("a",{href:sourceLink(row.record_id,params)},row.record_id),")"),form,result);
    try{
      const data=await ctx.api("/api/bulk?"+new URLSearchParams({gene}));
      if(ctx.signal.aborted)return;
      const rows=data.rows.filter(r=>r.model===row.model_id && row.study===data.study && row.drug===data.drug);
      heading.textContent=(data.gene.symbol||data.gene.gene_id)+" expression in "+row.model;
      result.append(dataTable({title:"Expression and measured response",rows,columns:[["line","Line"],["raw_count","Raw count"],["tmm_cpm","TMM CPM"],["author_group","Author group"],["exact","Reported EC₅₀ (nM)"],["estimated","Figure EC₅₀ (nM)"],["score","Signature score"]].map(([key,label])=>({key,label,value:r=>key==="author_group"?display(r[key],key):r[key],format:v=>display(v,key)}))}));
    }catch(e){if(!ctx.signal.aborted)result.append(h("p",{role:"alert"},"Gene lookup failed. Check the symbol or use an Ensembl ID."));}
  }
  modules["pdo-biomarkers"]=async ctx=>{
    if(ctx.params.view==="expression")return expressionRecord(ctx);
    const {root,params}=ctx;
    const catalog=await ctx.api(prefix+"catalog"),groups=catalog.groups;
    const allGroups=Object.values(groups), mechs=uniq(allGroups.map(g=>g.mechanism)), materials=uniq(allGroups.map(g=>g.material));
    let term=params.gene||params.pathway||params.drug||"THBS3", mode=params.gene?"gene":params.pathway?"pathway":params.drug?"drug":"auto";
    let sequence=0,selection=0,picked=null;
    root.innerHTML=`<div class="rb-workspace"><div class="rb-bar"><form class="rb-filters">${field("Search by","kind",[["auto","Gene, pathway or drug"],["gene","Gene / feature ID"],["pathway","Hallmark pathway"],["drug","Drug"]],mode)}
      <label>Search term<input name="term" list="rb-examples" value="${escape(term)}" required maxlength="180"></label><datalist id="rb-examples">${options([...catalog.hallmarks,...uniq(allGroups.map(g=>g.drug)),"ABCB1","THBS3"],"")}</datalist>
      ${field("Mechanism","mechanism",[["","All mechanisms"],...mechs],"")}${field("Assay material","material",[["","Both materials"],...materials],"")}
      ${field("Study","study",[["","All studies"],...uniq(allGroups.map(g=>g.study))],params.study||"")}
      <label class="rb-tick"><input type="checkbox" name="sig"> BH q &lt; 0.05</label><button class="rb-primary">Search</button></form>
      <div class="rb-chips"><small>Try</small>${chip("hit","THBS3 in Tiriac")}${chip("gene","ABCB1 across groups")}${chip("drug","Oxaliplatin Hallmarks")}</div></div><div data-results aria-live="polite"></div></div>`;
    const form=root.querySelector("form"),results=root.querySelector("[data-results]"),get=k=>form.querySelector('[data-field="'+k+'"]').value;
    const run=async()=>{
      const token=++sequence;selection++;results.replaceChildren(ctx.legacy.h("p",{class:"rb-note is-loading",role:"status"},"Loading association estimates…"));
      const request={kind:get("kind"),q:form.elements.term.value.trim(),sig:form.elements.sig.checked?"1":"0",study:get("study"),material:get("material"),mechanism:get("mechanism")};
      try{
        const res=await ctx.api(qurl("search",request));if(token!==sequence||ctx.signal.aborted)return;
        const all=[...res.effects,...res.top];
        if(!all.length){results.innerHTML=empty("No estimated feature matches these filters. Try a gene symbol, a full Hallmark name, or a source drug name.");return;}
        picked=all.find(r=>r.group===params.group)||res.effects[0]||res.top[0];
        const label=r=>`${groups[r.group].study}, ${groups[r.group].drug}, ${r.group}`;
        const toRow=r=>({...r,study:groups[r.group].study,drug:groups[r.group].drug,material:groups[r.group].material,mechanism:groups[r.group].mechanism,arm:groups[r.group].arm});
        results.innerHTML=`<div data-kpis></div><div class="rb-columns">${panel(res.kind==="drug"?"Hallmark profile by study–drug group":"Association across eligible groups",note(res.kind==="drug"?"Color shows donor-level Spearman ρ. Select a tile to inspect its paired lines.":"Position shows effect and groupwise BH q. Filled symbols pass q < 0.05. Diamonds denote organoid-derived cells.")+graph("overview","Study–drug associations"))}<section class="rb-card" data-detail></section></div><div data-top></div><div data-hits></div><div data-lines></div>`;
        const chartNode=results.querySelector("[data-chart=overview]");
        function inspect(r){picked=r;drawDetails();if(res.kind==="drug")drawTop();}
        const choose=p=>{if(p.data?.row)inspect(p.data.row);};
        if(res.kind==="drug" && res.effects.length){
          const paths=uniq(res.effects.map(r=>r.symbol)),ids=uniq(res.effects.map(r=>r.group));
          ctx.chart(chartNode,{...base,grid:{top:14,bottom:115,left:14,right:12,containLabel:true},
            xAxis:{type:"category",data:paths.map(labelPath),axisLabel:{rotate:35,width:105,overflow:"truncate",interval:0}},
            yAxis:{type:"category",data:ids.map(k=>groups[k].study+", "+k)},
            dataZoom:[{type:"slider",xAxisIndex:0,startValue:0,endValue:Math.min(9,paths.length-1),bottom:22,height:15}],
            visualMap:{min:-1,max:1,orient:"horizontal",bottom:0,left:"center",itemWidth:8,itemHeight:92,inRange:{color:["#23747f","#f8f6f5","#b05234"]}},
            tooltip:{confine:true,formatter:p=>[label(p.data.row),labelPath(p.data.row.symbol),"ρ "+num(p.data.row.rho)+", q "+num(p.data.row.q)].map(escape).join("<br>")},
            series:[{type:"heatmap",data:res.effects.map(r=>({value:[paths.indexOf(r.symbol),ids.indexOf(r.group),r.rho],row:r}))}]}).on("click","series",choose);
        }else if(res.effects.length){
          const selected=mechs.filter(m=>res.effects.some(r=>groups[r.group].mechanism===m));
          ctx.chart(chartNode,{...base,legend:{type:"scroll",top:0,data:selected,textStyle:{fontSize:10}},xAxis:axis("Spearman ρ vs sensitivity",{min:-1,max:1}),yAxis:axis("−log₁₀ (BH q)",{min:0}),
            tooltip:{confine:true,formatter:p=>[label(p.data.row),p.data.row.symbol+", "+groups[p.data.row.group].mechanism,"ρ "+num(p.data.row.rho)+", q "+num(p.data.row.q,5)].map(escape).join("<br>")},
            series:selected.map(m=>({type:"scatter",name:m,symbolSize:9,data:res.effects.filter(r=>groups[r.group].mechanism===m).map(r=>{
              const color=palette[mechs.indexOf(m)%palette.length];return {value:[r.rho,-Math.log10(Math.max(r.q,1e-300))],row:r,symbol:groups[r.group].material===materials.find(x=>x.includes("derived"))?"diamond":"circle",itemStyle:{borderWidth:1.6,borderColor:color,color:r.q<.05?color:"white"}};})}))}).on("click","series",choose);
        }else{chartNode.outerHTML=empty("No Hallmark passes the selected filter.");}
        const cols=[["study","Study"],["drug","Drug"],["group","Group"],["symbol","Symbol / pathway"],["feature","Source feature"],["rho","Spearman ρ",num],["q","BH q",v=>num(v,6)],["p","p",v=>num(v,6)],["material","Assay material"],["mechanism","Mechanism"]];
        addTable(ctx,results.querySelector("[data-hits]"),"Association estimates",all.map(toRow),cols,inspect);
        function drawTop(){
          const node=results.querySelector("[data-top]"),gid=picked.group;
          const rows=res.top.filter(r=>r.group===gid);
          node.innerHTML=panel("Leading expression features in "+gid,note("Up to 20 features per direction, ranked by within-family BH q and p. Select a bar to inspect the underlying lines.")+(rows.length?graph("top","Leading expression associations",true):empty("No leading features meet this filter.")));
          if(!rows.length)return;
          const sorted=[...rows].sort((a,b)=>a.rho-b.rho);
          ctx.chart(node.querySelector(".rb-chart"),{...base,grid:{top:12,bottom:44,left:106,right:35},xAxis:axis("Spearman ρ",{min:-1,max:1}),yAxis:{type:"category",data:sorted.map(r=>r.symbol),axisLabel:{interval:0,fontSize:10}},
            tooltip:{confine:true,formatter:p=>escape(p.data.row.symbol)+", ρ "+num(p.data.row.rho)+", q "+num(p.data.row.q,5)},
            series:[{type:"bar",data:sorted.map(r=>({value:r.rho,row:r,itemStyle:{color:r.rho<0?"#297c84":"#b05234"}}))}]}).on("click","series",choose);
        }
        async function drawDetails(){
          const r=picked,g=groups[r.group],part=results.querySelector("[data-detail]"),lines=results.querySelector("[data-lines]"),n=++selection;
          const bench=["HRA002013","Tiriac 2018"].includes(g.study)&&["Paclitaxel","Oxaliplatin"].includes(g.drug);
          results.querySelector("[data-kpis]").innerHTML=kpis([["Selected group",g.models+" lines / "+g.donors+" donors",g.study+", "+g.group_id],["Exposure",g.hours+" h",g.material],["Spearman ρ",num(r.rho),"BH q "+num(r.q,6)],["Timing evidence","Retrospective","Pre-exposure RNA unconfirmed"]]);
          part.innerHTML=`<h3>${escape(r.symbol)} and ${escape(g.drug)}</h3>${note(studyLabel(g.study)+", "+g.arm)}${graph("detail","Line-level expression and negative measured AUC")}<div class="rb-chart-notes">${note("Each point represents a line. The published ρ and q use one median per donor. The dashed line is a descriptive line-level fit.")}</div>`;
          lines.replaceChildren(ctx.legacy.h("p",{class:"rb-note is-loading",role:"status"},"Loading matched lines…"));
          try{const d=await ctx.api(qurl("detail",{group:r.group,feature:r.feature}));if(n!==selection||ctx.signal.aborted)return;
            if(d.bootstrap)part.querySelector(".rb-chart-notes").insertAdjacentHTML("beforeend",note("Leading feature, exploratory 95% donor-bootstrap interval for ρ, "+num(d.bootstrap[0])+" to "+num(d.bootstrap[1])+" (post-selection)."));
            scatter(ctx,part.querySelector(".rb-chart"),d.points,d.unit,"−"+d.endpoint,p=>p.evidence,
              p=>[p.model,p.donor,`Expression ${num(p.x)}, −${d.endpoint} ${num(p.y)}`,p.material+", "+p.hours+" h",p.condition,"Source rows "+p.source_rows],params.model);
            const lineRows=bench?d.points.map(p=>({...p,benchmark_link:"#signature-benchmark?"+new URLSearchParams({study:g.study,drug:g.drug,model:p.model})})):d.points;
            addTable(ctx,lines,"Matched lines and source records",lineRows,[["model","Organoid line"],...(bench?[["benchmark_link","Same-line benchmark"]]:[]),["donor","Donor"],["x",d.unit,num],["y","−"+d.endpoint,num],["rna","Expression measurements"],["condition","Assay context"],["hours","Hours"],["evidence","Readout evidence"],["source_rows","Source rows"],["records","Release record IDs"]]);
          }catch(e){if(n===selection&&!ctx.signal.aborted)err(lines,e);}
        }
        if(res.kind==="drug")drawTop();await drawDetails();
      }catch(e){if(token===sequence&&!ctx.signal.aborted)err(results,e);}
    };
    form.onsubmit=e=>{e.preventDefault();run();};form.onchange=e=>{if(e.target.tagName==="SELECT"||e.target.type==="checkbox")run();};
    root.querySelectorAll("[data-preset]").forEach(b=>b.onclick=()=>{
      const preset=b.dataset.preset;form.elements.term.value=({hit:"THBS3",gene:"ABCB1",drug:"Oxaliplatin"})[preset];
      for(const key of ["mechanism","material","study"])form.querySelector('[data-field="'+key+'"]').value="";
      form.querySelector("[data-field=kind]").value=preset==="drug"?"drug":"gene";form.elements.sig.checked=false;run();
    });
    await run();
  };
  modules["signature-benchmark"]=async ctx=>{
    const {renderBenchmark}=await import("./transfer-benchmark.js?v=4");
    if(!ctx.signal.aborted) await renderBenchmark(ctx,renderStressTest,recordEvidence);
  };
  async function renderStressTest(ctx){
    const {root,params}=ctx,d=await ctx.api(prefix+"benchmark");
    const matchedStudies=uniq(d.lines.map(r=>r.study)), wfStudies=uniq(d.waterfalls.map(v=>v[0]));
    const provenanceStudies=["GSE217956","GSE172016"];
    let view=["matched","waterfall","provenance"].includes(params.view)?params.view:
      provenanceStudies.includes(params.study)?"provenance":wfStudies.includes(params.study)?"waterfall":"matched";
    let study=params.study||"Tiriac 2018",drug=params.drug||"Paclitaxel",signature=params.signature||"",color="None",control="Raw";
    let condition="",provenanceStudy=provenanceStudies.includes(study)?study:"GSE217956",sequence=0;
    root.innerHTML=`<div class="rb-workspace"><div class="rb-nav" role="group" aria-label="Stress-test analyses">${[["matched","Matched responses"],["waterfall","Line rankings"],["provenance","Dose & readout evidence"]].map(([v,t])=>`<button data-view="${v}">${t}</button>`).join("")}</div><div data-body></div></div>`;
    const node=root.querySelector("[data-body]");
    const matchDefaults=()=>{
      if(!matchedStudies.includes(study))study="Tiriac 2018";
      const drugs=uniq(d.lines.filter(r=>r.study===study).map(r=>r.drug));if(!drugs.includes(drug))drug="Paclitaxel";
      const sources=d.forest.filter(r=>r.study===study&&r.drug===drug).map(r=>r.source);
      if(!sources.includes(signature))signature=sources[0];
      return {drugs,sources};
    };
    const chartAt=k=>node.querySelector('[data-chart="'+k+'"]');
    function forestPlot(node,rows){
      const labels=rows.map(r=>(r.study==="Tiriac 2018"?"Tiriac":"Changhai")+", "+r.source+(r.coverage?"":"*"));
      const detail=p=>{const r=p.data.row;return [studyLabel(r.study),r.source,pct(r.concordance)+" (95% CI "+pct(r.conc_lo)+"–"+pct(r.conc_hi)+")",r.n+" lines, "+r.units+" donors",r.coverage?"Primary estimate":"Coverage sensitivity only"].map(escape).join("<br>");};
      const chart=ctx.chart(node,{...base,grid:{left:6,right:18,top:22,bottom:44,containLabel:true},
        xAxis:axis("Concordance (%)",{min:0,max:100}),yAxis:{type:"category",inverse:true,data:labels,axisLabel:{fontSize:10,width:115,overflow:"break"}},
        tooltip:{confine:true,formatter:detail},series:[
          {type:"custom",silent:true,renderItem:(p,api)=>{const y=api.value(0),a=api.coord([api.value(1),y]),b=api.coord([api.value(2),y]);
            return {type:"group",children:[[a[0],a[1],b[0],b[1]],[a[0],a[1]-5,a[0],a[1]+5],[b[0],b[1]-5,b[0],b[1]+5]].map(([x1,y1,x2,y2])=>({type:"line",shape:{x1,y1,x2,y2},style:{stroke:"#69718c",lineWidth:2}}))};},
            data:rows.map((r,i)=>[i,100*r.conc_lo,100*r.conc_hi])},
          {type:"scatter",symbolSize:12,markLine:{symbol:"none",silent:true,label:{show:false},lineStyle:{type:"dashed",color:"#858799"},data:[{xAxis:50}]},
            data:rows.map((r,i)=>({value:[100*r.concordance,i],row:r,symbol:r.coverage?"circle":"diamond",itemStyle:{color:r.study===study&&r.source===signature?"#ad502b":"#5954aa"}}))}]});
      chart.on("click","series",p=>{if(p.data?.row){study=p.data.row.study;signature=p.data.row.source;control="Raw";render();}});
    }
    function drawMatched(){
      const {drugs,sources}=matchDefaults(),gdsc=signature==="GDSC2 25+25";
      if(gdsc)control="Raw";
      const forest=d.forest.filter(r=>r.drug===drug),r=forest.find(x=>x.study===study&&x.source===signature);
      const lines=d.lines.filter(x=>x.study===study&&x.drug===drug).map(l=>({...l,x:gdsc?l.gdsc:l.score,y:-l.auc,signature}));
      const cohort=study==="Tiriac 2018", filtered=lines.filter(x=>Number.isFinite(x.x));
      const adj=d.cycles.find(x=>x.study===study&&x.drug===drug&&x.control===control);
      node.innerHTML=`<div class="rb-bar"><div class="rb-filters">${field("Study","study",matchedStudies.map(s=>[s,studyLabel(s)]),study)}${field("Drug","drug",drugs,drug)}
        ${field("Signature source","signature",sources,signature)}${field("Color by","color",["None","PurIST","Moffitt"],color)}
        ${field("Cell-cycle adjustment","control",gdsc?["Raw"]:["Raw","G2M","E2F","S"],control)}</div><div class="rb-chips"><small>Try</small>${chip("tiriac","Paclitaxel in Tiriac")}${chip("changhai","PDO S5B in Changhai")}${chip("gdsc","GDSC2 oxaliplatin signature")}</div></div>
        ${kpis([["Matched lines / donors",r.n+" / "+r.units,"Within-study comparisons"],["Material / duration",cohort?"Organoids (120 h)":"Derived cells (72 h)","Source "+(cohort?"AUC":"normalized AUC")],["Concordance",pct(r.concordance),"95% CI "+pct(r.conc_lo)+"–"+pct(r.conc_hi)],["Timing evidence","Retrospective","RNA before exposure unconfirmed"]])}
        <div class="rb-columns">${panel("Same-line measured response",badge(["Raw ρ "+num(r.rho),...(adj?[control+" partial ρ "+num(adj.partial_rho),"95% CI "+num(adj.lo)+" to "+num(adj.hi)]:[])])+graph("matched","Signature score and negative measured AUC by organoid line")+note(gdsc&&!r.coverage?"Coverage sensitivity analysis using available GDSC2 genes.":adj?"Adjustment uses donor-resampled rank partial correlation. Points retain the observed score and AUC.":"The dashed line summarizes the displayed lines."))}
        ${panel("Cross-cohort rank concordance",graph("forest","Concordance with 95% donor-bootstrap intervals")+note("Intervals use 2,000 donor-cluster bootstrap draws. The dashed reference is 50%. * marks incomplete signature coverage. Select an estimate to inspect its cohort."))}</div><div data-table></div>`;
      const forestTitle=chartAt("forest").closest("section,article,.rb-card").querySelector("h2,h3");
      forestTitle.classList.add("figure-heading");forestTitle.append(exportMenu("Benchmark concordance",()=>objectSheet(forest)));
      scatter(ctx,chartAt("matched"),filtered,"Signature score",cohort?"−AUC":"−normalized AUC",p=>color==="None"?"Organoid lines":p[color]||"Unavailable",p=>[p.model,p.donor,"Score "+num(p.x)+", AUC "+num(p.auc),p.PurIST+" / "+p.Moffitt],params.model);
      forestPlot(chartAt("forest"),forest);
      addTable(ctx,node.querySelector("[data-table]"),"Matched benchmark observations",filtered,[["model","Line"],["donor","Donor"],["signature","Score source"],["x","Signature score",num],["auc",cohort?"AUC":"Normalized AUC",num],["PurIST","PurIST"],["Moffitt","Moffitt"]]);
      if(params.model){
        const target=params.model.split("/").pop(), hit=filtered.some(r=>r.model===target),input=node.querySelector("[data-table] input");
        if(hit){input.value=target;input.dispatchEvent(new Event("input"));}
        else node.querySelector("[data-table]").insertAdjacentHTML("afterbegin",note("The requested line has no paired score in this benchmark."));
      }
    }
    async function drawWaterfall(token){
      const studies=uniq([...matchedStudies,...wfStudies]);if(!studies.includes(study))study="GSE292601";
      const matched=matchedStudies.includes(study);let choices,rows,subsets,active,drugs;
      if(matched){
        const vals=matchDefaults();choices=vals.sources;drugs=vals.drugs;
        rows=d.lines.filter(r=>r.study===study&&r.drug===drug).map(r=>({...r,x:signature==="GDSC2 25+25"?r.gdsc:r.score})).filter(r=>r.x!=null);
      }else{
        drugs=uniq(d.waterfalls.filter(v=>v[0]===study).map(v=>v[1]));if(!drugs.includes(drug))drug=drugs.includes("Paclitaxel")?"Paclitaxel":drugs[0];
        subsets=d.waterfalls.filter(v=>v[0]===study&&v[1]===drug);
        active=subsets.find(v=>JSON.stringify(v.slice(2))===condition)||subsets[0];
        condition=JSON.stringify(active.slice(2));
      }
      node.innerHTML=`<div class="rb-bar"><div class="rb-filters">${field("Study","study",studies.map(s=>[s,studyLabel(s)]),study)}${field("Drug signature","drug",drugs,drug)}${matched?field("Signature source","signature",choices,signature):field("RNA condition / platform","condition",subsets.map(v=>[JSON.stringify(v.slice(2)),v[2]+", "+v[3]]),condition)}</div><div class="rb-chips"><small>Try</small>${chip("water","Untreated GSE292601 lines")}</div></div><div data-wf-result>Looking up qualified line scores…</div>`;
      if(!matched){
        const res=await ctx.api(qurl("waterfall",{study,drug,condition:active[2],platform:active[3]}));
        if(token!==sequence||ctx.signal.aborted)return;
        rows=res.rows.map(r=>({...r,model:r.model_id,donor:r.donor_id,x:Number(r.Score),category:r.Group||"Below grouping threshold"}));
      }
      rows.sort((a,b)=>a.x-b.x);const n=rows.length;
      if(!n){node.querySelector("[data-wf-result]").innerHTML=empty("No eligible rows in this condition.");return;}
      const median=matched?(rows[(n-1)>>1].x+rows[n>>1].x)/2:rows[0].median_cutoff===""?null:Number(rows[0].median_cutoff);
      for(const r of rows)if(matched)r.category=r.x===median?"Tied at the median":r.x>median?"High":"Low";
      const title="Ranked organoid lines";
      node.querySelector("[data-wf-result]").innerHTML=panel(title,badge([n+" lines",median==null?"Grouping threshold unavailable":"Median "+num(median),matched?"Matched AUC available":"Expression scores"])+graph("water","Signature scores in ascending order",matched)+note(matched?"Bottom strip shows measured AUC on the same line order.":"Ranking is scoped to the selected study, platform and RNA condition. Missing grouping thresholds remain unassigned."))+'<div data-table></div>';
      const categories=rows.map(r=>r.model),xBase={type:"category",data:categories,axisLabel:{show:n<15,rotate:35,fontSize:9}};
      const colors={"High":"#7061ad","Low":"#278083","Tied at the median":"#a76d32"};
      const grids=matched?[{top:35,left:60,right:20,bottom:147},{left:60,right:20,height:23,bottom:92}]:[{top:35,left:65,right:20,bottom:65}];
      const option={...base,grid:grids,xAxis:[{...xBase,axisLabel:{show:!matched&&n<15,rotate:30}},...(matched?[{...xBase,gridIndex:1}]:[])],
        yAxis:[axis("Score",{nameGap:40}),...(matched?[{type:"category",gridIndex:1,data:["AUC"]}]:[])],
        tooltip:{confine:true,formatter:p=>[p.data.row.model,"Score "+num(p.data.row.x),p.data.row.category,...(matched?["Measured AUC "+num(p.data.row.auc)]:[])].map(escape).join("<br>")},
        dataZoom:[{type:"slider",xAxisIndex:matched?[0,1]:[0],bottom:matched?12:5,height:16,filterMode:"filter"}],
        series:[{type:"bar",data:rows.map(r=>({value:r.x,row:r,itemStyle:{color:colors[r.category]||"#748295"}})),
          markLine:median==null?undefined:{silent:true,symbol:"none",data:[{yAxis:median}],label:{show:false},lineStyle:{color:"#424653",type:"dashed"}}}]};
      if(matched){
        option.visualMap={dimension:2,seriesIndex:1,min:Math.min(...rows.map(r=>r.auc)),max:Math.max(...rows.map(r=>r.auc)),orient:"horizontal",bottom:38,left:"center",itemWidth:8,itemHeight:100,text:["Higher AUC","Lower AUC"],inRange:{color:["#e6f1ef","#20686c"]}};
        option.series.push({type:"heatmap",xAxisIndex:1,yAxisIndex:1,data:rows.map((r,i)=>({value:[i,0,r.auc],row:r}))});
      }
      ctx.chart(chartAt("water"),option);
      addTable(ctx,node.querySelector("[data-table]"),"Line rankings",rows,[["model","Line"],["donor","Donor"],["x","Signature score",num],["category","Grouping"],...(matched?[["auc","Measured AUC",num]]:[["condition","Expression condition"],["eligible_measurements","Eligible measurements"]])]);
    }
    function drawProvenance(){
      const ovarian=provenanceStudy==="GSE172016";
      const drugs=ovarian?["Paclitaxel"]:uniq(d.dose.map(r=>r.drug_signature));
      if(!drugs.includes(drug))drug=ovarian?"Paclitaxel":"Cisplatin";
      const points=ovarian?d.ovary:d.dose.filter(r=>r.drug_signature===drug);
      node.innerHTML=`<div class="rb-bar"><div class="rb-filters">${field("Source study","provenanceStudy",provenanceStudies,provenanceStudy)}${field("Drug","drug",drugs,drug)}</div></div>
        ${panel(ovarian?"Paclitaxel EC₅₀ in ovarian organoids":"Concentration and viability in bladder organoids",note(ovarian?"72 h EC₅₀ values in nM. Solid points are text-reported. Hollow points are estimates digitized from the publication figure.":"Each point shows the median across measured wells at its recorded dose. Values are relative to matched vehicle (1×).")+graph("dose",ovarian?"Ovarian EC50 by line and evidence type":"Concentration–response by line"))}<div data-table></div>`;
      if(ovarian){
        const rows=[...points].sort((a,b)=>Number(a.endpoint)-Number(b.endpoint));
        ctx.chart(chartAt("dose"),{...base,legend:{top:0},grid:{top:40,bottom:48,right:24,left:65,containLabel:true},
          xAxis:{type:"category",data:rows.map(r=>r.stock)},yAxis:axis("EC₅₀ (nM; log₁₀ axis)",{type:"log",nameGap:50}),
          tooltip:{confine:true,formatter:p=>[p.data.row.stock,p.data.row.endpoint+" nM",p.data.row.evidence,p.data.row.origin_record].map(escape).join("<br>")},
          series:["Reported numeric value","Estimate from figure"].map((ev,i)=>({name:ev,type:"scatter",symbol:i?"diamond":"circle",symbolSize:13,itemStyle:{color:i?"white":palette[0],borderColor:i?palette[1]:palette[0],borderWidth:2},data:rows.filter(r=>r.evidence===ev).map(r=>({value:[r.stock,Number(r.endpoint)],row:r}))}))});
        addTable(ctx,node.querySelector("[data-table]"),"Ovarian EC50 source records",rows,[["stock","Line"],["sample","RNA sample"],["endpoint","EC₅₀ (nM)"],["evidence","Readout evidence"],["origin_record","Source record"]]);
      }else{
        const names=uniq(points.map(r=>r.model_id)),doses=[...new Set(points.map(r=>Number(r.dose_uM)))].sort((a,b)=>a-b);
        ctx.chart(chartAt("dose"),{...base,legend:{top:0,data:names.map(n=>n.split("/").pop())},xAxis:{type:"category",data:doses.map(x=>drug+" ["+x+" µM]")},
          yAxis:axis("Viability / vehicle",{min:0}),tooltip:{confine:true,formatter:p=>[p.data.row.model_id,drug+" ["+p.data.row.dose_uM+" µM]",num(p.data.row.median_across_wells)+" × vehicle",p.data.row.valid_wells+" wells",p.data.row.source_table_locator].map(escape).join("<br>")},
          series:names.map((name,i)=>({type:"line",name:name.split("/").pop(),symbol:i?"diamond":"circle",symbolSize:12,connectNulls:false,
            markLine:i?undefined:{silent:true,symbol:"none",data:[{yAxis:1}],label:{show:false}},data:doses.map(x=>{const r=points.find(v=>v.model_id===name&&Number(v.dose_uM)===x);return r?{value:Number(r.median_across_wells),row:r}:null;})}))});
        addTable(ctx,node.querySelector("[data-table]"),"Dose-resolved measurements",points,[["model_id","Line"],["drug_signature","Drug"],["dose_uM","Dose (µM)"],["median_across_wells","Median × vehicle",num],["valid_wells","Wells"],["library","Library"],["Score","Median signature",num],["source_rows","Source rows"],["source_table_locator","Source locator"]]);
      }
      if(params.model && provenanceStudy===params.study && drug===params.drug){
        const input=node.querySelector("[data-table] input");input.value=params.model.split("/").pop();input.dispatchEvent(new Event("input"));
      }
    }
    async function render(){
      const token=++sequence;
      root.querySelectorAll("[data-view]").forEach(b=>b.setAttribute("aria-pressed",String(b.dataset.view===view)));
      try{if(view==="matched")drawMatched();else if(view==="waterfall")await drawWaterfall(token);else drawProvenance();}
      catch(e){if(token===sequence&&!ctx.signal.aborted)err(node,e);}
    }
    root.querySelector(".rb-nav").onclick=e=>{const b=e.target.closest("[data-view]");if(!b)return;view=b.dataset.view;if(view==="provenance"&&provenanceStudy==="GSE217956")drug="Cisplatin";render();};
    node.onchange=e=>{
      const key=e.target.dataset.field,v=e.target.value;
      if(key==="study"){study=v;condition="";control="Raw";}else if(key==="drug"){drug=v;control="Raw";}else if(key==="signature"){signature=v;control="Raw";}
      else if(key==="color")color=v;else if(key==="control")control=v;else if(key==="condition")condition=v;
      else if(key==="provenanceStudy"){provenanceStudy=v;drug=v==="GSE217956"?"Cisplatin":"Paclitaxel";}else return;render();
    };
    node.addEventListener("click",e=>{
      const preset=e.target.closest("[data-preset]")?.dataset.preset;if(!preset)return;
      if(preset==="water"){study="GSE292601";drug="Paclitaxel";condition="";}
      else{study=preset==="changhai"?"HRA002013":"Tiriac 2018";drug=preset==="gdsc"?"Oxaliplatin":"Paclitaxel";signature=preset==="gdsc"?"GDSC2 25+25":"";control="Raw";}
      render();
    });
    await render();
  }
})();
