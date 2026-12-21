// Builds the Help-me table for the 4x4 game from the game's own move code.
// Usage: node gen_help.js lib.js > help64.txt   (lib.js = the game's script up to its self-test)
// One character per canon4 index: value = simple + 8*inter, where each is the number of hops to the goal of the
// position's stage (first pond / second pond next to the first / solved) using only hops of that level,
// finished ponds protected in stages 2 and 3.  Diagonal positions and solved ones get 0.
const fs=require('fs');eval(fs.readFileSync(process.argv[2],'utf8')+`
setSize(4);
const id=new Map(),st=[],reps=[];
let fr=G12.map(h=>({g:h.split('').map(Number),c:[...Array(16).keys()].map(box)}));
for(const S of fr){id.set(canon4(S.g,S.c),reps.length);reps.push(S)}
const out=[];                      // out[u] = list of [v,cat,protected]
for(let u=0;u<reps.length;u++){const S=reps[u],F=TM.fin(S),L=[];
  for(const m of allMoves(S,16)){const T=after(S,m),k=canon4(T.g,T.c);let v=id.get(k);
    if(v===undefined){v=reps.length;id.set(k,v);reps.push(T)}
    L.push([v,TM.cat(m),F.every(K=>TM.done(T,K))?1:0])}
  out.push(L)}
const n=reps.length,stage=reps.map(S=>TM.stage(S));
process.stderr.write('classes '+n+'\\n');
const rev=Array.from({length:n},()=>[]);
for(let u=0;u<n;u++)for(const [v,c,p] of out[u])rev[v].push([u,c,p]);
function bfs(target,ok){const d=new Int8Array(n).fill(-1);let q=[];for(let u=0;u<n;u++)if(target(u)){d[u]=0;q.push(u)}
  while(q.length){const nx=[];for(const v of q)for(const [u,c,p] of rev[v])if(d[u]<0&&ok(u,c,p)){d[u]=d[v]+1;nx.push(u)}q=nx}return d}
const tab=new Uint8Array(165888);
[1,2].forEach((mx,li)=>{
  const d1=bfs(u=>stage[u]!==1,(u,c,p)=>c<=mx);
  const d2=bfs(u=>stage[u]===3||stage[u]===0,(u,c,p)=>c<=mx&&p);
  const d3=bfs(u=>stage[u]===0,(u,c,p)=>c<=mx&&p);
  const h={1:[],2:[],3:[]};
  for(let u=0;u<n;u++){const s=stage[u];if(s===0||s==='D')continue;const v=s===1?d1[u]:s===2?d2[u]:d3[u];
    if(v<1||v>6)throw new Error('bad distance '+v+' stage '+s);h[s][v]=(h[s][v]||0)+1;
  }

  process.stderr.write('level '+mx+' stage histograms '+JSON.stringify(h)+'\\n');
  let i=0;for(const [k,u] of id){const s=stage[u];if(s===0||s==='D')continue;const v=s===1?d1[u]:s===2?d2[u]:d3[u];tab[k]|=v<<(3*li)}});
let s='';for(let i=0;i<165888;i++)s+=B64U[tab[i]];
process.stdout.write(s);
`);
