// Linear forms f = (f_0; f_1..f_r) mod p on types, f(A) = f_0 + sum_{j in A} f_j.  weight(f) = number of rankings (K = r+1) whose type has f(A) = 0.
// Enumerates all f with some f_j != 0, up to scaling (one f_j is 1) and permutation of the opponents, with f(xi) = f_0 + (1/2) sum f_j != 0,
// and prints those of weight >= cut, largest first: weight, number of types in the kernel, f.
// An optional fourth argument is an upper limit for the weight.
// Replay: rustc -O kernels.rs -o DIR/kernels; DIR/kernels r p cut [top [filter]]
// Necessary conditions for a vertex with all margins zero and r+1 types: rational rank r+1 of the kernel (tested mod 1000003), and no functional
// h in {-1,0,1}^r with at most three nonzero entries is positive on all kernel sign vectors.  Used when a fifth argument is given.
fn good(s:&[u8],q:u8,r:usize)->bool{ let t:Vec<usize>=(0..s.len()).filter(|&i|s[i]==q).collect(); if t.len()<r+1 {return false;}
  let sg=|a:usize,j:usize|if a>>j&1==1 {1i32} else {-1}; for i in 0..r { for j in i..r { for k in j..r { for m in 0..8 { let e=[1-2*(m&1),1-(m&2),1-2*(m>>2&1)];
    let val=|a:usize|{ let mut v=e[0]*sg(a,i); if j>i {v+=e[1]*sg(a,j);} if k>j {v+=e[2]*sg(a,k);} v }; if t.iter().all(|&a|val(a)>0) {return false;} } } } }
  const P:i64=1000003; let mut rows:Vec<Vec<i64>>=vec![]; for &a in &t { let mut v=vec![1i64]; for j in 0..r {v.push((a>>j&1) as i64);}
    for b in &rows { let l=b.iter().position(|&x|x!=0).unwrap(); let c=v[l]; if c!=0 { for i in 0..=r { v[i]=(v[i]-c*b[i]).rem_euclid(P); } } }
    if let Some(l)=v.iter().position(|&x|x!=0) { let (mut e,mut b,mut iv)=(P-2,v[l],1i64); while e>0 { if e&1==1 {iv=iv*b%P;} b=b*b%P; e>>=1; } for x in v.iter_mut(){*x=*x*iv%P;} rows.push(v); if rows.len()==r+1 {return true;} } } false }
fn main(){ let a:Vec<usize>=std::env::args().skip(1).map(|x|x.parse().unwrap()).collect(); let (r,p,cut)=(a[0],a[1],a[2] as u32);
  let fa=|n:usize|(1..=n as u32).product::<u32>(); let al:Vec<u32>=(0..1usize<<r).map(|t|{let k=t.count_ones() as usize; fa(k)*fa(r-k)}).collect();
  let half=(p+1)/2; let filt=a.len()>4; let mut out:Vec<(u32,u32,Vec<usize>)>=vec![]; let mut f=vec![0usize;r-1]; let mut n=0u64; let top=a.get(3).map_or(u32::MAX,|x|*x as u32);
  loop { n+=1; let mut s=vec![0u8;1<<r]; let mut g=vec![1usize]; g.extend(&f); let mut w=vec![0u32;p];
    for j in 0..r { let (lo,hi)=s.split_at_mut(1<<j); for i in 0..1<<j { let x=lo[i] as usize+g[j]; hi[i]=(if x>=p {x-p} else {x}) as u8; } }
    for (x,y) in s.iter().zip(&al) { w[*x as usize]+=y; }
    let tot:usize=g.iter().sum(); for q in 0..p { if w[q]>=cut && w[q]<=top && ((p-q)+half*tot)%p!=0 { if filt && !good(&s,q as u8,r) {continue;} let mut h=vec![(p-q)%p]; let mut gs=g.clone(); gs.sort(); h.extend(gs); out.push((w[q],s.iter().filter(|&&x|x as usize==q).count() as u32,h)); } }
    let mut i=r-1; while i>0 && f[i-1]==p-1 {i-=1;} if i==0 {break;} let v=f[i-1]+1; for k in i-1..r-1 {f[k]=v;} }
  out.sort(); out.dedup(); out.reverse(); println!("# r={} p={} forms (normalised) {} listed {}",r,p,n,out.len()); for (w,k,h) in out { println!("{} {} {:?}",w,k,h); } }
