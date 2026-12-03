async function read(file, signal){
  const response=await fetch("/release/p2/"+file,{signal});
  if(!response.ok) throw Error("The verified local manuscript release is unavailable.");
  return response.json();
}
const fmt=n=>Number(n).toLocaleString("en-US");
export function manuscriptCoverage(el,signal){
  const root=el("section",{class:"rd-card rx-release"});root.append(el("h2",{},"Manuscript analysis coverage"));
  Promise.all([read("release.json",signal),read("data.json",signal)]).then(([release,data])=>{
    const m=data.metrics;
    root.append(el("p",{class:"rd-note"},release.release+", "+m.intact+" intact-organoid and "+m.derived+" dissociated-cell assay groups."),
      el("div",{class:"rd-kpis"},[[m.tested,"Study–drug protocol groups"],[m.mapped,"Mechanism-classified line–drug pairs"],[m.comparisons,"Whole-study external comparisons"],[m.libraries,"QC-filtered RNA libraries"]].map(([n,l])=>el("div",{},el("strong",{},fmt(n)),el("span",{},l)))),
      el("p",{class:"rd-note"},fmt(m.cells)+" QC-filtered cells and nuclei. "+m.primary+" of the "+m.comparisons+" external comparisons met the primary coverage requirement."));
  }).catch(e=>{if(!signal.aborted)root.append(el("p",{role:"alert"},e.message));});
  return root;
}
export function manuscriptDownloads(el,params){
  const root=el("section",{class:"rd-card rx-release"},el("h2",{},"Manuscript release tables"));
  const status=el("p",{class:"rd-note is-loading",role:"status"},"Loading the local file manifest…");root.append(status);
  read("release_manifest.json").then(release=>{
    const entries=release.downloads;
    if(!root.isConnected)return;

    const search=el("input",{type:"search",placeholder:"Filter files by title","aria-label":"Filter manuscript files"});
    const groups=el("select",{"aria-label":"File collection"},["All collections",...new Set(entries.map(r=>r.section))].map(s=>el("option",{value:s},s)));
    if([...groups.options].some(o=>o.value===params.collection))groups.value=params.collection;
    const list=el("div",{class:"rx-files"}),pages=el("div",{class:"rd-tools"});let page=0;
    function draw(){
      const rows=entries.filter(r=>(groups.value==="All collections"||r.section===groups.value)&&r.title.toLowerCase().includes(search.value.trim().toLowerCase()));
      list.replaceChildren();
      for(const record of rows.slice(page*6,page*6+6)){
        const file=record;
        const copy=el("button",{type:"button"},"Copy SHA-256");
        copy.onclick=async()=>{try{await navigator.clipboard.writeText(file.sha256);copy.textContent="Copied";}catch{copy.textContent="Select the checksum below";}};
        list.append(el("article",{class:"dc-file"},el("div",{},el("h3",{},record.title),
          el("p",{},[record.section,record.format,record.rows==null?null:fmt(record.rows)+" rows",fmt(file.bytes)+" bytes"].filter(Boolean).join(", ")),
          el("details",{},el("summary",{},"Provenance and checksum"),el("p",{},record.scope),
            el("code",{},file.sha256),el("div",{class:"rd-tools"},copy,(record.sources||[]).map((url,i)=>el("a",{href:url,rel:"noreferrer"},"Source "+(i+1)))))),
          el("a",{class:"btn dc-download",href:"/release/p2/"+record.url,download:true},"Download ↓")));
      }
      const prev=el("button",{type:"button",disabled:page===0},"Previous"),next=el("button",{type:"button",disabled:6*(page+1)>=rows.length},"Next");
      prev.onclick=()=>{page--;draw();};next.onclick=()=>{page++;draw();};
      pages.replaceChildren(prev,el("span",{},rows.length?(page*6+1)+"–"+Math.min(page*6+6,rows.length)+" of "+rows.length:"No matching files"),next);
    }
    search.oninput=groups.onchange=()=>{page=0;draw();};
    status.classList.remove("is-loading");status.textContent=release.download_version+", "+entries.length+" local files, verified SHA-256";
    root.append(el("a",{href:"/release/p2/release_manifest.json",download:"release_manifest.json"},"Download release manifest (JSON)"),el("div",{class:"rd-tools"},groups,search),list,pages);draw();
  }).catch(e=>{status.classList.remove("is-loading");status.textContent=e.message;});
  return root;
}
