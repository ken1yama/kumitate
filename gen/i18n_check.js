// Lists the Japanese UI strings in the sources and checks them against gen/en.json (run: node gen/i18n_check.js)
const acorn=require('acorn'),walk=require('acorn-walk'),fs=require('fs');
const JA=/[ぁ-んァ-ヶ一-龠ー々・]/;const norm=s=>s.replace(/\s+/g,' ').trim();
const keys=new Map();const add=(k,src)=>{k=norm(k);if(JA.test(k)&&!keys.has(k))keys.set(k,src);};
const dyn=[];
function html(str,src){ // str uses \0 for ${}
  str=str.replace(/<script[\s\S]*?<\/script>|<style[\s\S]*?<\/style>|<!--[\s\S]*?-->/g,'');
  for(const m of str.matchAll(/\b(title|aria-label|placeholder|alt)="([^"]*)"/g)){ if(JA.test(m[2])){ if(m[2].includes('\0'))dyn.push([src,m[2]]); else add(m[2],src+' attr');}}
  const text=str.replace(/<[^>]*>/g,'\u0001');
  for(const seg of text.split(/[\u0001]/)){ if(!JA.test(seg))continue; for(const part of seg.split('\0')) { if(JA.test(part)) { if(seg.includes('\0')) dyn.push([src,seg]); add(part,src+' html'); } } }
}
for(const f of ['src/ui.js','src/sketch.js','src/core.js','src/cif.js']){
  const src=fs.readFileSync(__dirname+'/../'+f,'utf8');
  const ast=acorn.parse(src,{ecmaVersion:2022});
  walk.fullAncestor(ast,(n,anc)=>{
    const par=anc[anc.length-2];
    if(n.type==='TaggedTemplateExpression'&&n.tag.name==='TR'){add(n.quasi.quasis.map((q,i)=>(i?'{'+(i-1)+'}':'')+q.value.cooked).join(''),f+':'+n.loc?.start);return;}
    if(n.type==='Literal'&&typeof n.value==='string'&&JA.test(n.value)){
      if(n.value.includes('<'))html(n.value,f);else add(n.value,f+' lit');
    }else if(n.type==='TemplateLiteral'&&!(par&&par.type==='TaggedTemplateExpression')&&n.quasis.some(q=>JA.test(q.value.cooked))){
      html(n.quasis.map(q=>q.value.cooked).join('\0'),f+' tpl');
    }
  });
}
html(fs.readFileSync(__dirname+'/../src/template.html','utf8'),'template');
const d=JSON.parse(fs.readFileSync(__dirname+'/data.json','utf8'));
JSON.stringify(d).replace(/"([^"]*)"/g,(m,v)=>{if(JA.test(v))add(v,'data');return m;});
const en=JSON.parse(fs.readFileSync(__dirname+'/en.json','utf8'));
const miss=[...keys.keys()].filter(k=>!(k in en)), unused=Object.keys(en).filter(k=>!keys.has(k));
const ph=Object.entries(en).filter(([k,v])=>JSON.stringify((k.match(/\{\d+\}/g)||[]).sort())!==JSON.stringify((v.match(/\{\d+\}/g)||[]).sort())).map(([k])=>k);
console.log(`i18n: ${keys.size} strings, ${miss.length} without English, ${unused.length} unused, ${ph.length} placeholder mismatches`);
miss.forEach(k=>console.log('  missing: '+k));unused.forEach(k=>console.log('  unused:  '+k));ph.forEach(k=>console.log('  placeholders: '+k));
if(dyn.length)dyn.forEach(x=>console.log('  mixed text node (wrap in TR):',x[0],JSON.stringify(x[1]).slice(0,160)));
process.exitCode=miss.length||ph.length||dyn.length?1:0;
