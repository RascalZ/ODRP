import {iconTools} from "./figure-icons.js?v=1";
import {downloadFigure} from "./figure-export.js?v=1";

const xml=value=>String(value??"").replace(/[&<>"']/g,c=>({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;","'":"&apos;"}[c]));

// One line per group. Coordinates retain the scale of each numerical field.
export function intervalFigure(title,caption,rows,fields){
  const width=920,left=235,top=110,bottom=52,gap=40;
  const span=(width-left-30-gap*(fields.length-1))/fields.length;
  const height=top+rows.length*27+bottom;
  const mark=(x,y,text,size=13)=>'<text x="'+x+'" y="'+y+'" font-size="'+size+'">'+xml(text)+'</text>';
  let body=mark(20,28,title,19)+mark(20,53,caption,12);
  fields.forEach((field,j)=>{
    const start=left+j*(span+gap),end=start+span,base=top+rows.length*27;
    const X=value=>start+span*(value-field.min)/(field.max-field.min||1);
    body+=mark(start,85,field.label)+mark(start,base+22,Number(field.min.toPrecision(3)),11)+mark(end-24,base+22,Number(field.max.toPrecision(3)),11);
    body+='<path d="M'+start+' '+base+'H'+end+'" stroke="#b2afbf"/>';
    if(field.min<=0&&field.max>=0)body+='<path d="M'+X(0)+' '+(top-10)+'V'+base+'" stroke="#c9c5d1" stroke-dasharray="3 3"/>';
    rows.forEach((r,i)=>{
      const y=top+i*27,values=r[field.key],color=r.color||"#514398";
      if(!j)body+=mark(20,y+4,r.name,12);
      if(!values||!values.every(Number.isFinite))return;
      const [lo,mid,hi]=values;
      body+='<path d="M'+X(lo)+' '+y+'H'+X(hi)+'" stroke="'+color+'" stroke-width="4"/><circle cx="'+X(mid)+'" cy="'+y+'" r="4" fill="'+color+'"/>';
    });
  });
  return '<svg xmlns="http://www.w3.org/2000/svg" width="'+width+'" height="'+height+'" viewBox="0 0 '+width+' '+height+'"><rect width="100%" height="100%" fill="#fff"/><g font-family="Arial,sans-serif" fill="#28253d">'+body+'</g></svg>';
}

export function figureButtons(h,name,makeSvg){
  const status=h("span",{role:"status",class:"note"});
  async function save(format){
    let source;
    try{
      const svg=makeSvg();
      if(!svg)throw Error("Open the plot to download it.");
      source=URL.createObjectURL(new Blob([svg],{type:"image/svg+xml"}));
      if(format==="svg")h("a",{href:source,download:name+".svg"}).click();
      else await downloadFigure({source,title:name.replaceAll("-"," "),filename:name+".png",width:920});
      status.textContent="";
    }catch(e){status.textContent=e.message;}
    finally{if(source)setTimeout(()=>URL.revokeObjectURL(source),2000);}
  }
  return iconTools(h("div",{class:"rc-export"},...["svg","png"].map(format=>h("button",{type:"button",onclick:()=>save(format)},format.toUpperCase())),status));
}
