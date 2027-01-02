"use strict";
(() => {
  const el = id => document.getElementById(id);
  const live = el("experiment");
  const task = Number(live?.dataset.task);
  const inputs = Array.from(document.querySelectorAll(".controls select"));
  const names = Array.from(document.querySelectorAll(".legend span"), s=>s.textContent.slice(2));
  const num = n => n.toLocaleString("en-US");
  const ms = t => t<1 ? (1000*t).toFixed(2)+" µs" : t.toFixed(3)+" ms";
  const pct = f => (f*100).toFixed(2)+"%";
  const graph = [[2,1,2],[1,1,1],[1,10,1],[3,1,3,1]];
  const colors = ["var(--blue)","var(--rust)","var(--muted)"];
  const text = (x,y,label,anchor="start",cl="") =>
    `<text x="${x}" y="${y}" class="${cl}" text-anchor="${anchor}">${label}</text>`;
  const line = (x,y,u,v,stroke,w=1) =>
    `<line x1="${x}" y1="${y}" x2="${u}" y2="${v}" stroke="${stroke}" stroke-width="${w}"/>`;
  const svg = (w,h,description,content) =>
    `<svg viewBox="0 0 ${w} ${h}" role="img" aria-label="${description}">${content}</svg>`;
  const marker = (x,y,i) => i===0 ?
    `<circle cx="${x}" cy="${y}" r="5.5" fill="${colors[0]}"/>` :
    `<path d="M ${x} ${y-6.5} l 6.5 6.5 -6.5 6.5 -6.5 -6.5 Z" fill="${colors[1]}"/>`;

  function bars(rows, format=num, desc="") {
    const w = Math.max(300,Math.min(600,el("diagram").clientWidth));
    const top = Math.max(1,...rows.map(r=>r[1]));
    let s = "";
    rows.forEach(([label,value],i)=>{
      const y=i*53+18, end=3+(w-8)*value/top;
      s+=text(3,y,label)+text(w-5,y,format(value),"end",["blue","red","muted"][i]);
      s+=line(3,y+14,w-5,y+14,"var(--rule)",7);
      if (value>0) s+=line(3,y+14,end,y+14,colors[i],7);
    });
    return svg(w,53*rows.length, desc+" "+rows.map(([l,v])=>l+" "+format(v)).join(", "),s);
  }

  function scoreRanks(k,m,t) {
    let p=0n,q=1n;
    for (let i=1n;i<=BigInt(k);i++) { p=p*i+q; q*=i; }
    const harmonic = Number(BigInt(t*(m+1))*q/(100n*p));
    const min = Number((100n*p+BigInt(t)*q-1n)/(BigInt(t)*q))-1;
    const bon = Math.floor(t*(m+1)/(100*k));
    let r=0;
    const L = 693148n*BigInt(Math.log2(k));
    for (let j=1; j<=m; j++) {
      const b = BigInt(j)*1000000n, a = BigInt(t*(m+1))*10000n-b-L;
      if (a<0n || a*a<2n*b*L) break;
      r=j;
    }
    return {h:harmonic, b:bon, r, min};
  }

  function decision(eyebrow, big, copy) {
    el("decision").innerHTML = `<div class="kicker">${eyebrow}</div><strong>${big}</strong><p>${copy}</p>`;
  }

  function preview() {
    const [x,y,t] = inputs.map(e=>Number(e.value));
    let out="";
    if (task===0) {
      const {h,b,r,min}=scoreRanks(x,y,t), j=Math.max(h,r);
      out=bars([["Harmonic rank",h],["Bonferroni rank",b],["Race bound rank",r]],num,"Descending ranks.");
      const other=Math.ceil(100*x/t)-1;
      decision("Harmonic vs Bonferroni · observations to first finite cutoff", min===other?"Equal":pct(Math.abs(min/other-1))+(min<other?" fewer":" more"),
        `Largest certified rank now: ${j||"none"}. At ${100-t}% coverage the harmonic rule first gives a finite cutoff with <b>${num(min)}</b> observations. Bonferroni needs <b>${num(Math.ceil(100*x/t)-1)}</b>. A larger rank gives a smaller or equal cutoff.`);
    } else if (task===1) {
      const n=x*y, p=y===1?1:n-2, q=y===1?1:n-y-1;
      const a=Math.floor((200*q+t*(n*q+p)-100*p)/(200*q));
      const prev=(u,v)=>Math.floor(Math.max(0,t*v-100*u)*(n+1)/(200*v));
      const b=Math.max(prev(2*(x-1),x*(y+1)),prev(y-1,y*(x+1)));
      out=bars([["Finite-sample rank",a],["Earlier rank",b]]);
      decision(num(n)+" observations",a&&!b?"Finite vs unbounded":a?"Rank "+num(a)+" vs "+num(b):"Both unbounded",
        `At ${100-t}% coverage, ${b ? "the earlier correction certifies rank "+num(b) : "the earlier correction certifies only the whole line"}. ${a ? "Use the lower and upper endpoints "+num(a)+" places in from each end, counting from one." : "Neither bound yields a finite interval."}`);
    } else if (task===2) {
      const w=graph[x], cycle=w.length===4;
      const expected=base=>w.reduce((sum,a,i)=>{
        const l=w[i-1] ?? (cycle?w[3]:0), r=w[i+1] ?? (cycle?w[0]:0);
        const u=a/(a+l), v=a/(a+r);
        return sum+a*(base ? u*v/(u+v-u*v) : u*v*(2-u-v)/(1-u*v));
      },0);
      const a=expected(false),b=expected(true);
      out=bars([[names[0],a],[names[1],b]],v=>v.toFixed(4),"Expected matched weight.");
      const delta=(a-b)/b;
      decision("Expected matched weight",Math.abs(delta)<1e-10?"Tie":pct(Math.abs(delta))+(delta>0?" more":" less"),
        `Relative to the shared clocks. The weights run along the ${cycle?"cycle":"path"} in order. The calculation sums the exact edge marginals. Run the simulation to see sampling variation.`);
    } else if (task===3) {
      const draws=(x-1)**2, queries=x*(x-1)/2;
      out=bars([[names[0],queries],[names[1],draws]],num,"Expected paid queries.");
      decision("Paid queries vs querying every draw",pct((draws-queries)/draws)+" fewer",
        `Both rules draw ${num(draws)} pairs on average. The probability of returning the first candidate is 4/${x+3}, or ${pct(4/(x+3))}.`);
    }
    el("diagram").innerHTML=out;
  }

  let worker;
  function cancel() {
    worker?.terminate(); worker=null;
    el("run").disabled=false;
    el("live").hidden=true;
    el("status").textContent="WebAssembly · runs locally";
  }

  function explain([x,y],answers) {
    const [a,b,old]=answers;
    if (task===0) {
      const format=o=>o[0]?`cutoff ${num(o[1])}, column ${o[2]}`:"no finite cutoff";
      return `Selected rule: ${format(a)}. Bonferroni: ${format(old)}. Sorting confirmed the selected answer.`;
    }
    if (task===1) {
      const interval=o=>o[0]?`[${(o[1]/o[3]-65536).toFixed(2)}, ${(o[2]/o[3]-65536).toFixed(2)}]`:"whole line";
      return `CV+ interval: ${interval(a)}. Earlier correction: ${interval(old)}. Sorting confirmed both selected endpoints when finite.`;
    }
    if (task===2) return `Mean matched weight over ${num(y)} trials: ${(a[0]/y).toFixed(4)} for the tournament and ${(b[0]/y).toFixed(4)} for shared clocks.`;
    return `Over ${num(y)} trials, ${num(a[1])} queries instead of ${num(b[1])}. Both returned label zero ${num(a[2])} times.`;
  }

  if (live) el("run").onclick=()=>{
    const [x,y,t=0]=inputs.map(e=>Number(e.value));
    el("live").hidden=true;
    el("run").disabled=true;
    el("status").textContent="Running paired trials…";
    function fail(message) {
      cancel();
      el("status").textContent=message;
    }
    try {
      worker=new Worker("worker.js");
      worker.onerror=()=>fail("Could not run locally. Serve the page over HTTP and enable WebAssembly.");
      worker.onmessage=({data})=>{
        if (data.error) { fail(data.error); return; }
        const summary=data.samples.map(s=>s.slice().sort((a,b)=>a-b));
        const output=explain([x,y],data.answers);
        cancel();
        el("live").replaceChildren();
        const ratio=summary[0][2]/summary[1][2];
        const diff=Number.isFinite(ratio)&&ratio>0?names[0]+" vs "+names[1]+" · "+pct(Math.abs(ratio-1))+(ratio<=1?" less":" more")+" median time":"Below clock resolution";
        for (const sentence of [diff,output,...summary.map((v,i)=>names[i]+" · "+ms(v[2])+" median ("+ms(v[0])+" – "+ms(v[4])+")")]) {
          const line=document.createElement("p"); line.textContent=sentence; el("live").append(line);
        }
        el("live").hidden=false;
        el("status").textContent="Completed locally · five paired rounds";
      };
      worker.postMessage({args:[task,x,task===1?x*y:y,t]});
    } catch { fail("This browser could not start a worker."); }
  };
  for (const input of inputs) input.onchange=()=>{cancel(); preview();};
  if (live) el("reset").onclick=()=>{
    for (const s of inputs) s.value=Array.from(s.options).find(o=>o.defaultSelected).value;
    cancel(); preview();
  };

  const rows=JSON.parse(el("plot").dataset.series);
  function plot(relative) {
    el("relative").setAttribute("aria-pressed",String(relative));
    el("absolute").setAttribute("aria-pressed",String(!relative));
    const w=Math.max(305,el("plot").clientWidth);
    const mobile=w<550, step=mobile?94:73;
    const data=rows.map(([key,a,b])=>[key,...[a,b].map(s=>s.map(x=>x/(relative?a[1]:1)))]);
    const all=data.flatMap(r=>r.slice(1).flat());
    const left=mobile?8:Math.max(95,...rows.map(r=>r[0].length*9+20)),right=w-(mobile?94:117);
    const low=Math.log2(Math.min(...all)), high=Math.log2(Math.max(...all));
    const margin=Math.max(0.05,(high-low)*0.1);
    const pos=x=>left+(Math.log2(x)-low+margin)*(right-left)/(high-low+margin*2);
    const height=step*rows.length+26;
    let s="";
    for (let i=0;i<=(mobile?2:4);i++) {
      const val=2**(low+(high-low)*i/(mobile?2:4)), px=pos(val);
      if (!mobile) s+=line(px,10,px,height-25,"var(--rule)");
      else for (let j=0;j<rows.length;j++) s+=line(px,step*j+34,px,step*j+81,"var(--rule)");
      s+=text(px,height-6,relative?val.toFixed(2)+"×":ms(val),mobile && !i?"start":"middle","muted");
    }
    if(relative && !mobile) s+=line(pos(1),10,pos(1),height-25,"var(--muted)",1.5);
    if(relative && mobile) for (let j=0;j<rows.length;j++)
      s+=line(pos(1),step*j+34,pos(1),step*j+81,"var(--muted)",1.5);
    data.forEach(([key,...sides],index)=>{
      const y=step*index+12;
      s+=text(mobile?2:left-15,y+(mobile?11:26),key,mobile?"start":"end");
      sides.forEach(([min,med,max],i)=>{
        const v=y+(mobile?31:10)+24*i,c=colors[i];
        s+=line(pos(min),v,pos(max),v,c,2);
        for(const a of [min,max])s+=line(pos(a),v-5,pos(a),v+5,c);
        s+=marker(pos(med),v,i);
        s+=text(w-2,v+5,relative?med.toFixed(2)+"×":ms(med),"end",i?"red":"blue");
      });
    });
    el("plot").innerHTML=svg(w,height,"Native medians and full ranges. Values follow in the table.",s);
    el("scale-note").textContent=(relative?"Each row divides both times by the featured median. Above 1× is slower.":"Elapsed time per call. Lower is faster.")+" Log scale. Whiskers show the minimum and maximum.";
  }
  el("relative").onclick=()=>plot(true);
  el("absolute").onclick=()=>plot(false);
  if (live) preview();
  plot(Boolean(live));
  window.addEventListener("resize",()=>{if (live) preview();plot(el("relative").getAttribute("aria-pressed")==="true");});
})();
