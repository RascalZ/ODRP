import {exportMenu,objectSheet} from "./data-export.js";
import {dataTable} from "./data-table.js";
const scorerModules = window.ODRPModules ||= {};
const format = (n, d=2) => n == null ? "—" : Number(n).toFixed(d);
const label = g => g.drug + " in " + g.study;
const shade = (value, neutral=0) => value >= neutral ? "#cc694e" : "#287e91";
const sourceName = "Custom signature score";

scorerModules["custom-scorer"] = async function ({root, signal, api, chart, esc}) {
  const setup = await api("/api/research/scorer/options");
  if (signal.aborted) return;
  const optionList = values => values.map(v => '<option value="' + esc(v) + '">' + esc(v) + "</option>").join("");
  root.innerHTML = `<div class="cs-module">
    <form class="cs-card cs-form">
      <div class="cs-form-head"><h2>Signature input</h2><div class="cs-examples" aria-label="Example signatures"></div></div>
      <div class="cs-arms">
        <label>Positive genes <span>5–200 symbols</span><textarea name="up" required rows="2" spellcheck="false"></textarea></label>
        <label>Negative genes <span>Optional, 5–200 symbols</span><textarea name="down" rows="2" spellcheck="false"></textarea></label>
      </div>
      <div class="cs-controls"><label>Cancer type<select name="cancer"><option value="">All cancer types</option>${optionList(setup.cancers)}</select></label>
        <label>Drug class<select name="drug_class"><option value="">All classes</option>${optionList(setup.classes)}</select></label>
        <button type="submit" class="cs-primary">Evaluate signature</button>
        <span class="cs-status" role="status"></span></div>
    </form>
    <div class="cs-results"></div>
  </div>`;
  const el = q => root.querySelector(q);
  const form = el(".cs-form");
  const resultNode = el(".cs-results");
  const status = el(".cs-status");
  let selected, latest, pending, metric = "rho", range = "best";

  function setGenes(example) {
    form.elements.up.value = example.up.join(", ");
    form.elements.down.value = example.down.join(", ");
  }
  function addButton(parent, text, handler) {
    const button = document.createElement("button");
    button.type = "button"; button.textContent = text; button.onclick = handler;
    parent.append(button);
    return button;
  }
  setup.examples.forEach(example => addButton(el(".cs-examples"), example.label, () => {
    setGenes(example);
    run();
  }));
  function exportRows(rows) {
    const meta = {positive_genes:latest.up.join(" "), negative_genes:latest.down.join(" "),
      expression_release:latest.release, response_release:latest.result_release, bootstrap_draws:latest.resamples};
    return objectSheet(rows.map(r => ({...r,...meta})));
  }
  function renderScatter() {
    const g = selected;
    const summary = el(".cs-focus-summary");
    const plotNode = el(".cs-scatter");
    const table = el(".cs-focus-table");
    if (!g) {
      summary.textContent = "No protocol group matches these filters.";
      plotNode.hidden = true;
      table.innerHTML = "";
      return;
    }
    plotNode.hidden = false;
    const select = el(".cs-group");
    select.value = g.id;
    const rho = g.rho_ci.map(x=>format(x)).join(" to ");
    summary.textContent = g.material + ", " + g.hours + " h, " + g.lines + "/" + g.source_lines +
      " lines, " + g.donors + "/" + g.source_donors + " donors, " +
      (g.rho == null ? g.status : "ρ " + format(g.rho) + " (95% CI " + rho + ")");
    const coord = g.points.map(p=>[p.score,p.response,p.donor,p.models]);
    chart(plotNode,{
      grid:{top:20,left:64,right:18,bottom:62},
      tooltip:{trigger:"item",confine:true,formatter:p=>esc(p.data[2])+"<br>"+esc(p.data[3])+
        "<br>Score "+format(p.data[0],4)+", "+esc(g.endpoint)+" "+format(p.data[1],4)},
      xAxis:{name:sourceName,nameLocation:"middle",nameGap:31,type:"value",scale:true,splitNumber:4},
      yAxis:{name:g.endpoint,nameLocation:"middle",nameGap:45,type:"value",scale:true,splitNumber:5},
      series:[{name:"Independent donors",type:"scatter",symbolSize:8,data:coord,
        itemStyle:{color:"#5653b2",opacity:.83,borderColor:"#fff",borderWidth:.9}}]
    });
    table.replaceChildren();
    if(g.points.length)table.prepend(dataTable({title:"Donor values and source rows",rows:g.points,exportData:rows=>exportRows(rows.map(p=>({group:g.id,study:g.study,drug:g.drug,endpoint:g.endpoint,...p}))),columns:[
      {key:"donor",label:"Donor"},{key:"models",label:"Organoid lines"},{key:"score",label:"Score",format:v=>format(v,5)},
      {key:"response",label:g.endpoint,format:v=>format(v,5)},{key:"source_rows",label:"Source rows"}]}));
  }

  function renderForest() {
    const values = latest.groups.filter(g=>g[metric]!=null);
    values.sort((a,b)=>(range==="best"?b[metric]-a[metric]:a[metric]-b[metric]) || a.id.localeCompare(b.id));
    const shown = values.slice(0,20);
    const forest = el(".cs-forest");
    forest.hidden = !shown.length;
    el(".cs-no-forest").hidden = !!shown.length;
    if (!shown.length) return;
    const caption = metric==="rho" ? "Spearman ρ" : "Concordance";
    const neutral = metric==="rho" ? 0 : .5;
    const data = shown.map((g,i)=>({value:[g[metric],i,...g[metric+"_ci"]],groupId:g.id,
      itemStyle:{color:shade(g[metric],neutral),borderColor:selected?.id===g.id?"#292448":"#fff",
        borderWidth:selected?.id===g.id?2.4:1}}));
    forest.style.height = Math.max(260,shown.length*25+67)+"px";
    const renderInterval = (params, api) => {
      if (api.value(2)==null || api.value(3)==null) return;
      const low=api.coord([api.value(2),api.value(1)]), high=api.coord([api.value(3),api.value(1)]);
      return {type:"group",children:[
        {type:"line",shape:{x1:low[0],y1:low[1],x2:high[0],y2:high[1]},style:{stroke:"#9b9bad",lineWidth:1.6}},
        ...[low,high].map(([x,y])=>({type:"line",shape:{x1:x,y1:y-3,x2:x,y2:y+3},style:{stroke:"#9b9bad"}}))
      ]};
    };
    const narrow = forest.clientWidth<500;
    const plot = chart(forest,{grid:{left:narrow?116:172,right:17,top:12,bottom:54},
      tooltip:{trigger:"item",confine:true,formatter:p=>{
        const g=shown[p.dataIndex];
        return esc(label(g))+"<br>"+caption+" "+format(g[metric],3)+", 95% CI "+
          g[metric+"_ci"].map(x=>format(x,3)).join(" to ")+"<br>Matched E2F "+format(g["e2f_"+metric],3)+"<br>"+g.donors+" donors, "+g.lines+" lines";
      }},
      xAxis:{type:"value",min:metric==="rho"?-1:0,max:1,name:caption,nameLocation:"middle",nameGap:28,splitNumber:4},
      yAxis:{type:"category",inverse:true,data:shown.map(label),axisTick:{show:false},axisLine:{show:false},
        axisLabel:{interval:0,width:narrow?103:158,overflow:"truncate",fontSize:11}},
      series:[{type:"custom",renderItem:renderInterval,data,encode:{x:[0,2,3],y:1},silent:true,z:1},
        {name:"Matched E2F",type:"scatter",silent:true,symbol:"rect",symbolSize:[3,16],
          itemStyle:{color:"#4b3280",opacity:1},z:4,
          data:shown.flatMap((g,i)=>g["e2f_"+metric]==null?[]:[[g["e2f_"+metric],i]])},
        {name:"Custom signature",type:"scatter",data,encode:{x:0,y:1},symbolSize:10,z:3,
          markLine:{silent:true,symbol:"none",label:{show:false},data:[{xAxis:neutral}],lineStyle:{color:"#9794a4",type:"dashed"}}}]
    });
    plot.off("click");
    plot.on("click","series",p=>{
      const g=shown[p.dataIndex];
      if (!g) return;
      selected=g; renderScatter(); renderForest();
    });
  }

  function renderResults() {
    const groups=latest.groups;
    selected=groups.find(g=>g.id===selected?.id && g.rho!=null) || groups.find(g=>g.id==="G138" && g.rho!=null) ||
      groups.find(g=>g.rho!=null) || groups[0];
    const byStudy=new Map();
    for (const g of groups) {
      if (!byStudy.has(g.study)) byStudy.set(g.study, {coverage:g.coverage,count:0,estimated:0});
      const rec=byStudy.get(g.study);
      rec.count++; rec.estimated+=Number(g.rho!=null); rec.coverage=Math.min(g.coverage,rec.coverage);
    }
    const unknown=[...latest.unknown_up,...latest.unknown_down];
    const coverageRows=[...byStudy].map(([s,b])=>`<div class="cs-coverage ${b.coverage<.5?"cs-low":""}">
      <div><strong>${esc(s)}</strong><span>${Math.round(b.coverage*100)}%</span></div>
      <progress value="${b.coverage}" max="1"></progress><small>${b.estimated}/${b.count} groups estimated</small></div>`).join("");
    resultNode.innerHTML=`<div class="cs-kpis">
        <div><strong>${latest.catalogue_scored} / ${setup.catalogue}</strong><span>Bulk measurements scored</span></div>
        <div><strong>${latest.groups_estimated} / ${groups.length}</strong><span>Filtered protocols estimated</span></div>
        <div><strong>${byStudy.size}</strong><span>Measured-response studies</span></div>
        <div><strong>${latest.up.length} ↑, ${latest.down.length} ↓</strong><span>Submitted gene symbols</span></div>
      </div>
      <section class="cs-card cs-qc"><h2>Gene coverage</h2>
        <p>Lowest mapped fraction per arm across matched RNA measurements.</p>
        <div class="cs-coverage-grid">${coverageRows || "No matching study."}</div>
        ${unknown.length ? "<p>Unmapped across all inputs: "+esc(unknown.join(", "))+"</p>":""}
      </section>
      <div class="cs-plots">
        <section class="cs-card"><h2>Protocol ranking</h2>
          <div class="cs-plot-controls"><select class="cs-metric" aria-label="Ranking statistic"><option value="rho">Spearman ρ</option><option value="cindex">Concordance</option></select>
            <select class="cs-range" aria-label="Ranking range"><option value="best">Highest 20</option><option value="worst">Lowest 20</option></select></div>
          <div class="cs-forest" role="img" aria-label="Custom signature protocol ranking"></div>
          <p class="cs-no-forest" hidden>No estimable protocol for this signature and filter.</p>
          <p>Points show signature estimates with 95% intervals from 1,000 donor resamples. Purple ticks show fixed E2F estimates on the same donors where matched RNA is available.</p>
        </section>
        <section class="cs-card"><h2>Same-donor response</h2>
          <select class="cs-group" aria-label="Study and drug">${groups.map(g=>'<option value="'+g.id+'">'+esc(label(g))+'</option>').join("")}</select>
          <div class="cs-scatter" role="img" aria-label="Custom signature and measured response"></div><p class="cs-focus-summary"></p>
        </section>
      </div><div class="cs-focus-table"></div>
      <div class="cs-card cs-output"><h2>Result downloads</h2><div class="cs-downloads"></div>
        <details><summary>Score, inclusion and uncertainty</summary>
        <p>The catalogue contains ${setup.catalogue} eligible bulk expression measurements. Measured-response evaluation uses separately verified RNA inputs linked to ${setup.groups} study–drug protocols. Results are retrospective and exploratory.</p>
        <p>Each arm requires five mapped genes and one detected gene per measurement. With minimum ranks for ties, the normalized arm score is (mean rank − (m + 1)/2) / (N − m) for m mapped genes among N background genes. The signed score subtracts the negative arm when provided. Mapping uses the frozen human gene-symbol dictionary.</p>
        <p>For each protocol, RNA scores are aggregated by their within-line median. Multiple lines from one donor contribute one median score and one median measured response. At least eight scoreable lines, three complete donors and variation in both quantities are required. Higher −AUC indicates greater measured sensitivity. Concordance excludes tied responses and gives half credit to tied scores. Percentile intervals describe individual exploratory effects before ranking.</p>
        <p>Paclitaxel uses the frozen RNAactDrug gene sets. The EMT and ABC examples are marker panels. Coverage below 50% is highlighted. Missing scores are blank in downloads.</p>
        </details></div>`;
    el(".cs-metric").value=metric;
    el(".cs-range").value=range;
    el(".cs-metric").onchange=e=>{metric=e.target.value;renderForest();};
    el(".cs-range").onchange=e=>{range=e.target.value;renderForest();};
    el(".cs-group").onchange=e=>{selected=groups.find(g=>g.id===e.target.value);renderScatter();renderForest();};
    const downloads=el(".cs-downloads");
    const protocolRows=()=>groups.map(({points,rho_ci,cindex_ci,...g})=>({...g,rho_lo:rho_ci[0],rho_hi:rho_ci[1],cindex_lo:cindex_ci[0],cindex_hi:cindex_ci[1]}));
    for(const [name,rows] of [["Protocol results",protocolRows],["Bulk scores",()=>latest.samples]]){
      const label=document.createElement("span");label.textContent=name;
      label.append(exportMenu(name,()=>exportRows(rows())));downloads.append(label);
    }
    renderForest(); renderScatter();
  }
  async function run() {
    pending?.abort();
    const controller=new AbortController();
    pending=controller;
    const onAbort=()=>controller.abort();
    signal.addEventListener("abort",onAbort,{once:true});
    status.classList.add("is-loading");status.textContent="Scoring bulk measurements and evaluating protocols…";
    resultNode.hidden=true;
    try {
      const payload=Object.fromEntries(new FormData(form));
      const result=await api("/api/research/scorer/evaluate",{method:"POST",headers:{"Content-Type":"application/json"},
        body:JSON.stringify(payload),signal:controller.signal});
      if(controller.signal.aborted || signal.aborted)return;
      latest=result; resultNode.hidden=false;
      renderResults(); status.textContent="Evaluation complete.";
    } catch(e) {
      if (!controller.signal.aborted) status.textContent=e.message;
    } finally {
      if(pending===controller)status.classList.remove("is-loading");
      signal.removeEventListener("abort",onAbort);
    }
  }
  form.onsubmit=e=>{e.preventDefault();run();};
  setGenes(setup.examples[0]);
  await run();
};
