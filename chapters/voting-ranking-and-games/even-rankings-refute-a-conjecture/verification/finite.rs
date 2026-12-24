// Finite electorates, four candidates. For the 4-cycle 1-2-3-4 let Y=(X12,X23,X34,X41) be the margins; law of one voter's signs under
// impartial culture (24 rankings) and under the even rankings (12). Convolves the law of the sum on the grid {0..n}^4 (k_i=(Y_i+n)/2) and prints
// E sgn(Y1Y2Y3Y4) for both, and gain = (3/8)(E_IC - E_even) = P(cycle | even rankings) - P(cycle | impartial culture).
// Error: all terms added are positive binary64 numbers. After n steps of 14 products each entry of the law has relative error below 40 n 2^-53 < 1e-12.
// The two last sums (p and m) add fewer than 8 million positive terms with total at most 1, one after another, so each has error below 1e-9.
// Hence every printed number has absolute error below 1e-8. The smallest gain for 3 <= n <= 61 is 0.0104.
// Build and run: rustc -O finite.rs -o BIN && BIN 61 ; the output must equal finite.txt (about six minutes, 250 MB)
fn perms()->Vec<[usize;4]>{let mut v=vec![];for a in 0..4{for b in 0..4{for c in 0..4{for d in 0..4{if a!=b&&a!=c&&a!=d&&b!=c&&b!=d&&c!=d{v.push([a,b,c,d])}}}}}v}
fn main(){
  let nmax:usize=std::env::args().nth(1).unwrap().parse().unwrap();
  let mut law=[[0f64;16];2];
  for p in perms(){ // p[r] = candidate at rank r
    let mut pos=[0;4];for r in 0..4{pos[p[r]]=r}
    let inv=(0..4).flat_map(|i|(i+1..4).map(move|j|(i,j))).filter(|&(i,j)|p[i]>p[j]).count();
    let mut y=0;for i in 0..4{if pos[i]<pos[(i+1)%4]{y|=1<<i}}
    law[0][y]+=1./24.;if inv%2==0{law[1][y]+=1./12.}
  }
  let mut out=vec![[0f64;2];nmax+1];
  for l in 0..2{
    let mut g=vec![1f64];
    for n in 1..=nmax{
      let s=n+1;let o=n;let mut h=vec![0f64;s*s*s*s];
      for y in 0..16{let w=law[l][y];if w==0.{continue}
        let d=[y&1,(y>>1)&1,(y>>2)&1,(y>>3)&1];
        for a in 0..o{for b in 0..o{for c in 0..o{
          let src=&g[((a*o+b)*o+c)*o..((a*o+b)*o+c+1)*o];
          let q=(((a+d[0])*s+b+d[1])*s+c+d[2])*s+d[3];
          for(x,z)in h[q..q+o].iter_mut().zip(src){*x+=w*z}
        }}}}
      g=h;
      if n%2==1{let sg=|k:usize|if 2*k>n{1f64}else{-1.};let(mut p,mut m)=(0f64,0f64);
        for a in 0..s{for b in 0..s{for c in 0..s{let t=sg(a)*sg(b)*sg(c);for d in 0..s{let v=g[((a*s+b)*s+c)*s+d];if t*sg(d)>0.{p+=v}else{m+=v}}}}}
        out[n][l]=p-m;}
    }}
  println!("n E_IC E_even gain");
  for n in (1..=nmax).step_by(2){println!("{} {:.12} {:.12} {:.12}",n,out[n][0],out[n][1],0.375*(out[n][0]-out[n][1]))}
}
