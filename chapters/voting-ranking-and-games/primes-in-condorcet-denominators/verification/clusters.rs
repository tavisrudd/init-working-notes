// r opponents, odd prime p.  A p-bad vertex is a set S of r+1 types with sum c_A sigma_A = 0, c > 0 primitive, p | T = sum c.
// Checks for every p-bad vertex: p^2 does not divide T, p divides no c_A, p^2 does not divide 2^-r det; every edge that brings in a further type ends in a
// vertex whose coordinates are p-integral, or is counted.  p-bad vertices joined by edges form clusters; the program lists, for K=r+1 candidates,
// the number of rankings whose type is in the union of the supports of a cluster: (rankings, vertices in cluster, types in union) -> number of clusters.
// Edges that make a margin nonzero lead to vertices given by minors of order < r and are treated in the text.
// Sets are normalised to contain the empty type (negate coordinates).  Replay: rustc -O clusters.rs -o DIR/clusters && DIR/clusters 4 3 ; DIR/clusters 6 7
fn gcd(a:i64,b:i64)->i64{ if b==0 {a.abs()} else {gcd(b,a%b)} }
fn det(mut m:Vec<Vec<i64>>)->i64{ let n=m.len(); let (mut s,mut prev)=(1,1);
  for k in 0..n { match (k..n).find(|&i|m[i][k]!=0) { None=>return 0, Some(f)=> if f!=k {m.swap(k,f); s=-s;} }
    for i in k+1..n { for j in k+1..n { m[i][j]=(m[i][j]*m[k][k]-m[i][k]*m[k][j])/prev; } } prev=m[k][k]; } s*m[n-1][n-1] }
fn col(a:usize,r:usize)->Vec<i64>{ let mut v=vec![1]; for j in 0..r { v.push(if a>>j&1==1 {1} else {-1}); } v }
fn mat(c:&[Vec<i64>])->Vec<Vec<i64>>{ let n=c.len(); (0..n).map(|i|(0..n).map(|j|c[j][i]).collect()).collect() }
struct R{idx:std::collections::HashMap<u64,usize>,sets:Vec<u64>,ed:Vec<(u64,u64)>,n:u64,adj:u64,odd:u64,sup:std::collections::BTreeMap<i64,u64>}
fn visit(c:&[usize],r:usize,p:i64,o:&mut R){ let cs:Vec<Vec<i64>>=c.iter().map(|&a|col(a,r)).collect(); let d=det(mat(&cs)); if d==0||(d>>0)%p!=0 {return;}
  let mut e0=vec![0;r+1]; e0[0]=1; let rep=|v:&Vec<i64>|->Vec<i64>{ (0..=r).map(|i|{let mut q=cs.clone(); q[i]=v.clone(); det(mat(&q))*d.signum()}).collect() }; let d=d.abs();
  let z=rep(&e0); if z.iter().any(|&x|x<=0) {return;} let g=z.iter().fold(d,|a,&b|gcd(a,b)); if d/g%p!=0 {return;}
  o.n+=1; if d%(p*p)==0 || z.iter().any(|x|(x/g)%p==0) {o.odd+=1;}
  for a in 0..1usize<<r { if c.contains(&a) {continue;} let w=rep(&col(a,r)); // direction: z - t w, new coordinate t
    let mut b:Option<(i64,i64)>=None; for i in 0..=r { if w[i]>0 { let q=(z[i],w[i]); if b.map_or(true,|x|q.0*x.1<x.0*q.1) {b=Some(q);} } } let (tn,td)=b.unwrap();
    let mut bad=(tn/gcd(tn,td),td/gcd(tn,td)).1%p==0; for i in 0..=r { let nu=z[i]*td-tn*w[i]; let de=d*td; if (de/gcd(nu,de))%p==0 {bad=true;} } if bad {o.adj+=1; let mut ns=vec![a]; for i in 0..=r { if z[i]*td-tn*w[i]!=0 {ns.push(c[i]);} }
        for x in 0..1usize<<r { let q=|v:&[usize]|v.iter().fold(0u64,|m,&t|m|1<<(t^x)); o.ed.push((q(c),q(&ns))); } } }
  for x in 0..1usize<<r { let q=c.iter().fold(0u64,|m,&t|m|1<<(t^x)); if !o.idx.contains_key(&q) {o.idx.insert(q,o.sets.len()); o.sets.push(q);} }
  let f=|n:usize|(1..=n as i64).product::<i64>(); for x in 0..1usize<<r { let v=c.iter().map(|&a|{let k=((a^x) as u32).count_ones() as usize; f(k)*f(r-k)}).sum(); *o.sup.entry(v).or_insert(0)+=1; } }
fn rec(c:&mut Vec<usize>,from:usize,r:usize,p:i64,o:&mut R){ if c.len()==r+1 { visit(c,r,p,o); return; } for a in from..1<<r { c.push(a); rec(c,a+1,r,p,o); c.pop(); } }
fn main(){ let a:Vec<usize>=std::env::args().skip(1).map(|x|x.parse().unwrap()).collect(); let (r,p)=(a[0],a[1] as i64);
  let mut o=R{idx:Default::default(),sets:vec![],ed:vec![],n:0,adj:0,odd:0,sup:Default::default()}; rec(&mut vec![0],1,r,p,&mut o);
  println!("r={} p={}: {} p-bad vertices containing the empty type; {} irregular; {} edges to another p-bad vertex; rankings in the support (value: count, all negations) {:?}",r,p,o.n,o.odd,o.adj,o.sup.iter().rev().take(4).collect::<Vec<_>>()); 
  let k=o.sets.len(); let mut par:Vec<usize>=(0..k).collect(); fn find(p:&mut Vec<usize>,mut a:usize)->usize{ while p[a]!=a {p[a]=p[p[a]]; a=p[a];} a }
  for (x,y) in &o.ed { let (a,b)=(find(&mut par,o.idx[x]),find(&mut par,o.idx[y])); par[a]=b; }
  let mut un:std::collections::HashMap<usize,(u64,u64)>=Default::default(); for i in 0..k { let a=find(&mut par,i); let e=un.entry(a).or_insert((0,0)); e.0|=o.sets[i]; e.1+=1; }
  let f=|n:usize|(1..=n as i64).product::<i64>(); let mut h:std::collections::BTreeMap<(i64,u64,u32),u64>=Default::default();
  for (_,(u,m)) in &un { let v=(0..1usize<<r).filter(|&t|u>>t&1==1).map(|t|{let q=(t as u32).count_ones() as usize; f(q)*f(r-q)}).sum::<i64>(); *h.entry((v,*m,u.count_ones())).or_insert(0)+=1; }
  println!("{} p-bad vertices in {} clusters; largest unions {:?}",k,un.len(),h.iter().rev().take(6).collect::<Vec<_>>());
  println!("over all clusters: most vertices {}, largest (vertices minus types in union) {}",h.keys().map(|x|x.1).max().unwrap(),h.keys().map(|x|x.1 as i64-x.2 as i64).max().unwrap()); }
