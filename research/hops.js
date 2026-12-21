// How often does a big-board deal start with a pond of one color?  node hops.js lib.js
const fs=require('fs');eval(fs.readFileSync(process.argv[2],'utf8')+`
const stats=S=>{let mx=0,mono=0;for(let b=0;b<N;b++){const cnt=new Array(N).fill(0);for(let i=0;i<N*N;i++)if(box(i)===b)cnt[S.c[i]]++;const m=Math.max(...cnt);mx=Math.max(mx,m);if(m===N)mono++}return [mx,mono]};
const raw=(hops,mixed)=>{const S={c:[]};do{S.g=makeGrid()}while(mixed&&!mixedGrid(S.g));S.c=solvedColors();
  for(let t=0;t<hops;t++){const ms=crossHops(S.g);if(!ms.length)break;applyMap(S,ms[Math.floor(Math.random()*ms.length)])}return S};
const line=(name,cnt,gen)=>{let mono=0,near=0,rej=0;const h={},t0=Date.now();for(let t=0;t<cnt;t++){const S=gen();const [mx,m]=stats(S);h[mx]=(h[mx]||0)+1;if(m)mono++;if(mx>=N-1)near++;if(!bigOK(S))rej++}
  console.log(name.padEnd(46),'deals',String(cnt).padStart(6),'| pond of one color',String(mono).padStart(5),'| N-1 or N of a color',String(near).padStart(5),'| fails the check',(100*rej/cnt).toFixed(1).padStart(5)+'%','| largest group',JSON.stringify(h),'|',((Date.now()-t0)/cnt).toFixed(0)+' ms')};
for(const [size,list,cnt,cnt2] of [[6,[2,5,12,20,40,60,150],20000,30000],[9,[5,12,20,40,80,150],2000,4000]].filter(x=>x[0]==process.argv[3])){setSize(size);
  for(const hp of list)line(size+'x'+size+' no check, '+hp+' hops',hp>=150?cnt/4:cnt,()=>raw(hp,true));
  line(size+'x'+size+' the game (New Puzzle)',cnt2,()=>fresh(5,size,'pair'))}
`);
