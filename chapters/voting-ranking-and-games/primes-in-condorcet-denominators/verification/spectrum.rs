// Determinants of 0/1 matrices of order r, and the vertices of the "loses to all r opponents" polytope with all r margins zero.
// All (r+1)-subsets of sign vectors of length r that contain (-1,..,-1) are visited (negating coordinates makes this general).
// Output: spectrum {2^-r |det|}; then, for nonsingular sets whose linear dependency sum c_A sigma_A = 0 has c_A > 0 for all A
// (these are the vertices, z_A = c_A / T, T = sum c), the values of T/gcd(c); and for each odd prime p | T/gcd(c) the largest
// number of rankings, over all negations of coordinates, whose type is in the support, for K = r+1 candidates.
// Replay: rustc -O spectrum.rs -o DIR/spectrum && DIR/spectrum 6
use std::collections::BTreeMap;
fn gcd(a:i64,b:i64)->i64{ if b==0 {a.abs()} else {gcd(b,a%b)} }
// signed maximal minors of the r x (r+1) matrix via fraction-free elimination of the square matrix with adjugate column
fn det(m:&mut Vec<Vec<i64>>)->i64{ let n=m.len(); let mut s=1; let mut prev=1;
  for k in 0..n { if m[k][k]==0 { let mut f=n; for i in k+1..n { if m[i][k]!=0 {f=i;break;} } if f==n {return 0;} m.swap(k,f); s=-s; }
    for i in k+1..n { for j in k+1..n { m[i][j]=(m[i][j]*m[k][k]-m[i][k]*m[k][j])/prev; } } prev=m[k][k]; } s*m[n-1][n-1] }
struct S{r:usize,spec:BTreeMap<i64,u64>,tot:BTreeMap<i64,u64>,best:BTreeMap<i64,(i64,Vec<(Vec<usize>,Vec<i64>)>)>,al:Vec<i64>,adj:u64}
fn visit(s:&mut S,c:&[usize]){ let r=s.r; let sg=|a:usize,j:usize| if a>>j&1==1 {1i64} else {-1};
  let mut m:Vec<Vec<i64>>=vec![vec![1;r+1]]; for j in 0..r { m.push(c.iter().map(|&a|sg(a,j)).collect()); }
  let d=det(&mut m.clone()).abs(); if d==0 {return;} assert!(d%(1<<r)==0); *s.spec.entry(d>>r).or_insert(0)+=1;
  // dependency: cofactors along first row
  let mut w=vec![0i64;r+1]; for i in 0..=r { let mut q:Vec<Vec<i64>>=(1..=r).map(|a|(0..=r).filter(|&b|b!=i).map(|b|m[a][b]).collect()).collect(); w[i]=det(&mut q)*(if i%2==0 {1} else {-1}); }
  let g=w.iter().fold(0,|a,&b|gcd(a,b)); let sgn=if w[0]>0 {1} else {-1}; for x in w.iter_mut(){*x=*x*sgn/g;}
  if w.iter().any(|&x|x<=0) {return;} let t:i64=w.iter().sum(); *s.tot.entry(t).or_insert(0)+=1;
  for p in [3i64,5,7,11,13] { if t%p==0 { for x in 0..1usize<<r { let sup:Vec<usize>=c.iter().map(|&a|a^x).collect();
     let val:i64=sup.iter().map(|&a|s.al[(a as u32).count_ones() as usize]).sum();
     let e=s.best.entry(p).or_insert((0,vec![])); if val>e.0 {*e=(val,vec![]);} if val==e.0 { let mut pr:Vec<(usize,i64)>=sup.iter().cloned().zip(w.iter().cloned()).collect(); pr.sort(); let q=(pr.iter().map(|x|x.0).collect::<Vec<_>>(),pr.iter().map(|x|x.1).collect::<Vec<_>>()); if !e.1.contains(&q) {e.1.push(q);} } } } } }
fn rec(s:&mut S,c:&mut Vec<usize>,from:usize){ if c.len()==s.r+1 { let d=c.clone(); visit(s,&d); return; } for a in from..1<<s.r { c.push(a); rec(s,c,a+1); c.pop(); } }
fn main(){ let r:usize=std::env::args().nth(1).unwrap().parse().unwrap(); let f=|n:usize|(1..=n as i64).product::<i64>();
  let mut s=S{r,spec:BTreeMap::new(),tot:BTreeMap::new(),best:BTreeMap::new(),al:(0..=r).map(|k|f(k)*f(r-k)).collect(),adj:0};
  let mut c=vec![0]; rec(&mut s,&mut c,1); let _=s.adj;
  println!("r={} spectrum (value: number of sets containing the empty type) {:?}",r,s.spec);
  println!("denominators T/gcd of the vertices with all margins zero and r+1 types {:?}",s.tot);
  for (p,(v,l)) in &s.best { println!("p={} largest number of rankings in a support {} of {}; {} supports", p,v,f(r+1),l.len());
    let mut o:BTreeMap<Vec<(usize,i64)>,(usize,String)>=BTreeMap::new();
    for (a,w) in l { let mut k:Vec<(usize,i64)>=a.iter().zip(w).map(|(x,&y)|((*x as u32).count_ones() as usize,y)).collect(); k.sort(); let e=o.entry(k).or_insert((0,format!("{:?}",a))); e.0+=1; }
    for (k,(n,ex)) in o { println!("   {} supports with (size,weight) {:?}, for example {}",n,k,ex); } } }
