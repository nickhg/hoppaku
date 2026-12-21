// Shuffle quality on the big boards.  Usage: node shuffle_stats.js lib.js [count]
const fs=require('fs'),CNT=+process.argv[3]||1000;eval(fs.readFileSync(process.argv[2],'utf8')+`
const big=S=>{let mx=0,mono=0;for(let b=0;b<N;b++){const cnt=new Array(N).fill(0);for(let i=0;i<N*N;i++)if(box(i)===b)cnt[S.c[i]]++;const m=Math.max(...cnt);mx=Math.max(mx,m);if(m===N)mono++}return [mx,mono]};
for(const size of [6,9])for(const n of (typeof bigShuffle==='function'?[5]:[2,5,12])){
  const h={},t0=Date.now();let tries=0,anyMono=0,nearly=0,modes={row:0,col:0},sizes={},steps=0;
  for(let t=0;t<CNT;t++){const S=fresh(n,size,'pair');const [mx,mono]=big(S);h[mx]=(h[mx]||0)+1;if(mono)anyMono++;if(mx>=N-1)nearly++;
    tries+=(S.tries||1);if(S.path)for(const p of S.path){steps++;sizes[p.map.length]=(sizes[p.map.length]||0)+1}}
  console.log(size+'x'+size,'scramble',n,': a pond already one color',(100*anyMono/CNT).toFixed(1)+'%','| a pond with N-1 or N of one color',(100*nearly/CNT).toFixed(1)+'%','| largest group in a pond',JSON.stringify(h),'| hops made',(steps/CNT).toFixed(1),'frogs per hop',JSON.stringify(sizes),'| deals per accepted shuffle',(tries/CNT).toFixed(2),'| ms per shuffle',((Date.now()-t0)/CNT).toFixed(1))}
`);
