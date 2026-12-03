const app=document.querySelector("#app");
const esc=v=>String(v??"").replace(/[&<>"']/g,c=>({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;","'":"&#39;"}[c]));
const f=v=>Number(v).toLocaleString("en-US");
const unique=v=>Array.from(new Set(v));
const num=(v,d=3)=>v===null||v===undefined?"—":Number(v).toFixed(d);
const $=id=>document.getElementById(id);
const head=(a,b)=>'<div class="head"><h1>'+esc(a)+'</h1><p>'+esc(b)+'</p></div>';
const stat=(n,label)=>'<div class="stat"><b>'+f(n)+'</b><span>'+esc(label)+'</span></div>';
const tile=(route,title,desc)=>'<a class="tile" href="#'+route+'"><b>'+esc(title)+' ↗</b><span>'+esc(desc)+'</span></a>';
const opts=(arr,initial)=>arr.map(x=>'<option value="'+esc(x)+'"'+(x===initial?" selected":"")+'>'+esc(x)+'</option>').join("");
const label=(title,id,arr,initial)=>'<label>'+esc(title)+'<select id="'+id+'">'+opts(arr,initial)+'</select></label>';
function table(headers,rows){return '<div class="tablebox"><table><thead><tr>'+headers.map(x=>'<th scope="col">'+esc(x)+'</th>').join("")+'</tr></thead><tbody>'+rows.map(row=>'<tr>'+row.map(x=>'<td>'+esc(x)+'</td>').join("")+'</tr>').join("")+'</tbody></table></div>';}
function link(route,text){return '<a href="#'+route+'">'+esc(text)+' ↗</a>';}
function pager(idx,n,size){const pages=Math.max(1,Math.ceil(n/size));return '<div class="pager"><button id="prev"'+(idx<=0?' disabled':'')+'>Previous</button><span>Page '+(idx+1)+' of '+pages+'</span><button id="next"'+(idx+1>=pages?' disabled':'')+'>Next</button></div>';}
function bindPager(idx,fn){$("prev").onclick=()=>fn(idx-1);$("next").onclick=()=>fn(idx+1);}
const [data,files]=await Promise.all(["data.json","catalog.json"].map(async url=>{const r=await fetch(url);if(!r.ok)throw Error("Could not load release metadata");return r.json();}));
const M=data.metrics;
$("edition").textContent=data.version+(data.edition==="local"?" · Local review":" · Public edition");
function overview(){
  app.innerHTML='<div id="home-capture"><section class="hero"><h1>Organoid Drug<br>Response Atlas</h1><p>Explore measured drug responses alongside expression, native-assay associations and cell-state effects in human cancer organoids.</p><form id="search"><input id="term" aria-label="Search a drug or study" placeholder="Search a drug or study" autocomplete="off"><button type="submit">Search</button></form></section><div class="stats">'+stat(M.pairs,"Distinct single-agent pairs")+stat(M.models,"Screened models")+stat(M.profiled,"Expression measurements")+stat(M.cells,"QC-filtered cells and nuclei")+'</div></div><section><div class="sectionhead"><h2>Explore the atlas</h2>'+link("download","Browse downloads")+'</div><div class="tiles">'+tile("associations","Native associations","Study–drug groups, material and endpoint")+tile("pathways","Hallmark pathways","Raw and adjusted ranks on common observations")+tile("ranking","External ranking","Independent 2D training and whole-study tests")+tile("composition","Cell composition","Cisplatin scores across fibroblast mixtures")+tile("pharmacology","Drug mechanisms","Traceable compound identities and class counts")+tile("statistics","Statistics","Coverage, uncertainty and study boundaries")+'</div></section>';
  $("search").onsubmit=e=>{e.preventDefault();location.hash="associations?q="+encodeURIComponent($("term").value.trim());};
}
function associations(q){
  const studies=unique(data.native.map(x=>x.study)).sort(), materials=unique(data.native.map(x=>x.material)).sort();
  app.innerHTML='<section id="assoc-capture">'+head("Native drug-screen associations","Gene and Hallmark correlations are estimated within each source study and drug. Donors, assay material and endpoint stay visible.")+
    '<div class="stats">'+stat(M.tested,"Study–drug groups tested")+stat(M.intact,"Intact-organoid groups")+stat(M.derived,"Organoid-derived cell groups")+stat(M.recurrence,"Cross-study group pairs")+'</div><div class="filters">'+label("Source study","study",["All studies",...studies])+label("Assay material","material",["All materials",...materials])+'<label class="grow">Drug or study<input id="query" placeholder="Filter within these groups" value="'+esc(q.get("q")||"")+'"></label></div><div id="hits"></div></section><div class="inline-links">'+link("download?section=Native%20associations","Download source tables")+link("pharmacology","Drug mechanisms")+'</div>';
  function render(idx=0){const term=$("query").value.toLowerCase(),study=$("study").value,mat=$("material").value;
    const rows=data.native.filter(x=>(study==="All studies"||x.study===study)&&(mat==="All materials"||x.material===mat)&&[x.study,x.drug].join(" ").toLowerCase().includes(term));
    $("hits").innerHTML='<p class="meta">'+f(rows.length)+' matching study–drug groups</p>'+table(["Study","Drug","Material","Endpoint","Models","Donors","Genes q < .05","Hallmarks q < .05"],rows.slice(idx*6,idx*6+6).map(r=>[r.study,r.drug,r.material,r.endpoint,r.models,r.donors,r.genes,r.pathways]))+pager(idx,rows.length,6);
    bindPager(idx,render);}
  ["study","material","query"].forEach(id=>$(id).addEventListener(id==="query"?"input":"change",()=>render()));render();
}
function pharmacology(){
  const values=[...data.drug_classes].sort((a,b)=>b[1]-a[1]),max=values[0][1];
  app.innerHTML='<section id="class-capture">'+head("Drug mechanisms","Each distinct model–drug pair contributes once. Source compounds retain their original identity and naming evidence.")+
  '<div class="stats">'+stat(M.pairs,"Distinct pairs")+stat(M.mapped,"Mechanistically classified")+stat(M.pairs-M.mapped,"Unresolved identity")+stat(data.drug_classes.length,"Display categories")+'</div><div class="panel"><h2>Model–drug pairs by mechanism</h2>'+values.map(([s,v])=>'<div class="barrow"><span>'+esc(s)+'</span><i style="width:'+100*v/max+'%"></i><b>'+f(v)+'</b></div>').join("")+'</div></section><div class="inline-links">'+link("download?section=Pharmacology","Download compound tables")+'</div>';
}
function pathways(){
  const initial=Math.max(0,data.map.findIndex(x=>x.study==="GSE217956"&&(x.library+" "+x.model).includes("98")));
  app.innerHTML='<section id="map-capture">'+head("Hallmark pathway map","Compare ranks on shared observations within each stratum. "+(data.edition==="public"?"Five named libraries illustrate the map. Downloads cover all 38,800 coefficient records.":"All 97 strata are available in this local edition.")+"")+
  '<div class="controls"><label>Study and library<select id="lib">'+data.map.map((s,i)=>'<option value="'+i+'"'+(i===initial?' selected':'')+'>'+esc(s.study+' / '+s.library+(data.map.filter(x=>x.study===s.study&&x.library===s.library).length>1?' / '+s.model:''))+'</option>').join("")+'</select></label>'+
  label("Coefficient","coef",["Adjusted rank correlation","Raw rank correlation"])+label("Hallmark set","block",["1–10","11–20","21–30","31–40","41–50"])+'</div><div class="dark"><h2 id="map-title"></h2><div class="sub" id="map-scope"></div><div class="heat-wrap"><div id="heat" class="heat"></div></div><div class="legend"><span>≤ −0.5</span><span class="ramp"></span><span>≥ +0.5</span><span>· Gray = not estimable</span></div><p class="callout" id="map-readout" aria-live="polite">Select a tile to inspect its correlation and shared denominator.</p></div></section><div class="inline-links">'+link("download?section=Depth%20%26%20QC","Download pathway and QC tables")+'</div>';
  function plot(){const s=data.map[Number($("lib").value)],ix=$("coef").selectedIndex===0?3:2;
    const drugs=unique(s.values.map(v=>v[0])).sort(),sets=unique(s.values.map(v=>v[1])).sort(),start=$("block").selectedIndex*10;
    const dataCell=new Map(s.values.map(v=>[v[1]+"|"+v[0],v]));
    const color=v=>{if(v===null)return "#6b7774";const t=Math.min(1,Math.abs(v)*2);const lo=[39,60,64],hi=v>=0?[91,204,142]:[185,129,215];return 'rgb('+lo.map((u,i)=>Math.round(u+(hi[i]-u)*t)).join(",")+')';};
    $("map-title").textContent=s.study+" · "+s.library;$("map-scope").textContent=s.scope==="within_model"?"Within-model stratum · 50 Hallmark gene sets":"Library-level description · 50 Hallmark gene sets";
    const part=sets.slice(start,start+10),buttons=[];
    let html='<span></span><div class="r">'+drugs.map(d=>'<span class="xlabel" title="'+esc(d)+'">'+esc(d)+'</span>').join("")+'</div>';
    part.forEach(set=>{html+='<span class="ylabel" title="'+esc(set)+'">'+esc(set)+'</span><div class="r">'+drugs.map(drug=>{const a=dataCell.get(set+"|"+drug);const i=buttons.push(a)-1;
      return '<button data-cell="'+i+'" style="background:'+color(a[ix])+'" aria-label="'+esc(drug+' and '+set+', '+num(a[ix]))+'" title="'+esc(drug+' · '+set+' · '+num(a[ix]))+'"></button>';}).join("")+'</div>';});
    $("heat").innerHTML=html;
    function inspect(a){$("map-readout").textContent=a[0]+" · "+a[1]+"    |    Raw ρ "+num(a[2])+"    ·    Adjusted ρ "+num(a[3])+"    ·    Shared n = "+f(a[4])+"    ·    Adjustment "+a[5];}
    $("heat").querySelectorAll("button").forEach(btn=>btn.onclick=()=>inspect(buttons[btn.dataset.cell]));if(buttons.length)inspect(buttons[0]);}
  ["lib","coef","block"].forEach(id=>$(id).onchange=plot);plot();
}
function ranking(){
  app.innerHTML='<section id="rank-capture">'+head("Whole-study external ranking","GDSC2-trained drug signatures were evaluated in two pancreatic organoid studies. Concordance counts correctly ordered model pairs, with half credit for ties.")+
  '<div class="controls">'+label("Drug","rankdrug",["Both drugs",...unique(data.rank.map(x=>x.drug))])+'</div><div class="panel"><h2>Pairwise concordance and 95% interval</h2><div id="ranges" class="rangebox"></div><p class="callout">RNA collection relative to the drug screen remains unconfirmed for both studies. These results describe independent cross-platform ranking.</p></div></section><div class="inline-links">'+link("download?section=External%20ranking","Download ranking and subtype tables")+'</div>';
  function plot(){const r=data.rank.filter(x=>$("rankdrug").value==="Both drugs"||x.drug===$("rankdrug").value);
    $("ranges").innerHTML='<div class="rangegrid"><span></span><div class="axislabel"><span>0</span><span>0.25</span><span>0.50</span><span>0.75</span><span>1</span></div><span class="tiny">Estimate</span></div>'+r.map(x=>'<div class="rangegrid"><div class="cohort"><b>'+esc(x.study)+'</b><small>'+esc(x.drug)+' · n = '+x.n+'</small></div><div class="track"><i style="left:'+x.lo*100+'%;width:'+(x.hi-x.lo)*100+'%"></i><b class="'+(x.primary?'':'sensitivity')+'" style="left:'+x.value*100+'%"></b></div><div>'+num(x.value)+'<small> ['+num(x.lo,2)+', '+num(x.hi,2)+']</small></div></div>').join("")+'<div class="tiny">Filled points indicate primary coverage. The open point uses available genes only.</div>';}
  $("rankdrug").onchange=plot;plot();
}
function composition(){
  app.innerHTML='<section id="mix-capture">'+head("Cisplatin and cell composition","Source-scale mixtures of epithelial cells and fibroblasts were rescored within each model. The reference is the model’s own mixture with 0% fibroblasts.")+
  '<div class="panel"><h2>Change in median rank score</h2><p class="tiny">500 cells per draw · 100 draws per mixture · fibroblast share shown below</p><div class="mixg">'+data.mix.map(s=>'<div class="panel"><h3>'+esc(s.model)+'</h3><div class="mixgroup">'+s.series.map(([p,v])=>'<div class="mixcol"><span>'+num(v,2)+'</span><i title="'+num(v)+'" style="height:'+Math.max(2,v*300)+'px"></i><span>'+p+'%</span></div>').join("")+'</div></div>').join("")+'</div><p class="callout">Differences are conditional on the chosen library and observed cell types. Download the resampling intervals and cell-level common-support counts.</p></div></section><div class="inline-links">'+link("download?section=Cell%20composition","Download composition analyses")+'</div>';
}
function statistics(){
  app.innerHTML=head("Atlas statistics","Counts retain their measurement units across assays, transcriptomes and cells.")+'<div class="stats">'+stat(M.studies,"Drug-screen studies")+stat(M.models,"Screened models")+stat(M.libraries,"Single-cell/nucleus libraries")+stat(M.cells,"Post-QC cells or nuclei")+'</div><div class="panel">'+table(["Resource or comparison","Count","Unit"],[["Native associations",M.tested,"Study–drug groups"],["Cross-study comparison",M.recurrence,"Group pairs"],["Shared chemical identities",M.shared,"Compounds"],["Whole-study external ranking",M.comparisons,"Study–drug tests"],["Coverage-qualified external ranking",M.primary,"Study–drug tests"]])+'</div><div class="inline-links">'+link("download","Open release files and checksums")+'</div>';
}
function downloads(q){
  const sections=unique(files.map(x=>x.section)).sort();
  app.innerHTML='<section id="download-capture">'+head("Download atlas data","Each file has a recorded size and SHA-256 fingerprint. Source-access entries link to the original provider and explain the file’s reuse scope.")+
  '<div class="filters">'+label("Collection","dl-group",["All collections",...sections],q.get("section"))+label("Access","dl-access",["All entries","Download","Source access"])+
  '<label class="grow">Find a table<input id="dl-query" placeholder="Search by table title"></label></div><p class="public-note"><a href="release.json" download>Download release checksums</a></p><div id="file-results"></div></section>';
  function listings(page=0){
    const rows=files.filter(x=>($("dl-group").value==="All collections"||x.section===$("dl-group").value)&&($("dl-access").value==="All entries"||x.access===$("dl-access").value)&&x.title.toLowerCase().includes($("dl-query").value.toLowerCase()));
    $("file-results").innerHTML='<p class="meta">'+f(rows.length)+' matching entries · '+esc(data.version)+'</p><div class="files">'+rows.slice(page*5,page*5+5).map(x=>{
      const links=x.sources.map((u,i)=>'<a rel="noreferrer" href="'+esc(u)+'">Source '+(i+1)+'</a>').join(' · ');
      const description=[x.section,x.format,x.rows==null?"":f(x.rows)+' data rows',x.bytes?((x.bytes/1024/1024)>=1?num(x.bytes/1024/1024,1)+' MB':num(x.bytes/1024,1)+' KB'):""].filter(Boolean).join(' · ');
      return '<article class="file"><div><h3>'+esc(x.title)+'</h3><p>'+esc(description)+'</p></div>'+(x.url?'<a class="action" download href="'+esc(x.url)+'">Download ↓</a>':'<a class="action" href="'+esc(x.sources[0])+'" rel="noreferrer">Source access ↗</a>')+'<details><summary>Provenance and reuse</summary><p>'+esc(x.scope)+'</p>'+links+(x.sha256?'<br><code>SHA-256 '+esc(x.sha256)+'</code>':'')+'</details></article>';}).join("")+'</div>'+pager(page,rows.length,5);
    bindPager(page,listings);
  }["dl-group","dl-access","dl-query"].forEach(id=>$(id).addEventListener(id==="dl-query"?"input":"change",()=>listings()));listings();
}
const views={overview,associations,pathways,ranking,composition,pharmacology,statistics,download:downloads};
function route(){const [name,query]=(location.hash.slice(1)||"overview").split("?");const chosen=views[name]?name:"overview";views[chosen](new URLSearchParams(query||""));document.querySelectorAll("nav a").forEach(a=>{if(a.hash==="#"+chosen)a.setAttribute("aria-current","page");else a.removeAttribute("aria-current");});document.title=(app.querySelector("h1")?.textContent||"Atlas")+" · ODRP";window.scrollTo(0,0);}
window.addEventListener("hashchange",route);route();
