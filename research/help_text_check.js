// Checks every Help-me sentence against the boards before and after the hop.
// Usage: node help_text_check.js lib.js [games per level]   (lib.js = the game's script up to its self-test; see mklib.sh)
const fs=require('fs'),GAMES=+process.argv[3]||250;eval(fs.readFileSync(process.argv[2],'utf8')+`
setSize(4);const kinds={},ex={},steps={};let n=0,chg=0,cstat=0,t0=Date.now(),order=0;
const fail=(w,e)=>{throw new Error(w+' '+JSON.stringify(e))};
for(const level of ['simple','inter'])for(let t=0;t<GAMES;t++){let S=fresh(30,4,'all');if(isSolved(S))continue;let prev=null;
  for(let k=0;k<20&&!isSolved(S);k++){const h=TM.hint(S,level),e=TM.explain(S,h,level),T=h.train.T,x=e.e,m=h.train.m;n++;
    const key=h.st+' '+e.kind;kinds[key]=(kinds[key]||0)+1;if(!ex[e.kind])ex[e.kind]=e.why;steps[e.step]=(steps[e.step]||0)+1;
    if(prev&&prev.st===h.st&&e.pond!==undefined&&(prev.pond!==e.pond||prev.color!==e.color))chg++;
    if(prev&&prev.st===h.st&&prev.step>e.step)order++;
    prev={st:h.st,pond:e.pond,color:e.color,step:e.step};
    const moved=new Set(m.map.map(([f])=>S.c[f]));
    if(/trap|dead end|stuck|avoid|never/.test(e.head+e.why))fail('word',e);
    if(x.kind==='three'){if(TM.cnt(S,x.pond,x.color)!==3||TM.cnt(T,x.pond,x.color)>=3||TM.three(T).length>=TM.three(S).length)fail('three',e);
      if(!m.map.some(([f,t2])=>box(f)===x.pond&&box(t2)!==x.pond&&S.c[f]===x.color))fail('three color',e)}
    if(x.kind==='twos'||(x.kind==='three'&&x.two)){if(TM.cnt(T,e.pond,e.color)!==2||TM.cnt(T,x.other,e.color)!==2)fail('twos',e);if(!moved.has(e.color))fail('twos color',e)}
    if(x.kind==='setup'){const h2=TM.hint(T,level).train.m;if([h2.a,h2.b].sort().join()!==[x.a,x.b].join()||h2.mode!==x.mode||TM.cat(h2)!==1)fail('setup next',e);
      for(const q of x.fresh)if(!TM.placed(T,q,x.a,x.b,x.mode)||TM.placed(S,q,x.a,x.b,x.mode))fail('setup placed',e)}
    if(x.kind==='finish'){const st=h.st;if(!(st===1?TM.fin(T).length>0:st===3?isSolved(T):TM.side(TM.fin(T))))fail('finish',e)}
    if(x.kind==='reopen'){if(!TM.done(S,x.pond)||TM.done(T,x.pond))fail('reopen',e)}
    if(e.step&&!/^(1[abc]|2[abc]|3)$/.test(e.step))fail('step',e);
    if(e.why.split('. ').length>2)fail('long',e);
    S=T}}
console.log('steps',n,'| ms per step',((Date.now()-t0)/n).toFixed(1),'| pond or color changed inside a stage',chg,'| step label went backwards',order);
console.log(Object.entries(kinds).sort().map(([k,v])=>k+' '+v).join(' | '));console.log(JSON.stringify(steps));
for(const k in ex)console.log(' ',k.padEnd(7),ex[k]);
`);
