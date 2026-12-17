// (a) Truncated Legendre main-term density W(n)=sum_{d|P(z), d<=n} mu(d)/phi(d), z=sqrt n, odd primes, vs product Pi=prod(1-1/(p-1)).
// ratio W/Pi should tend to e^gamma/2 = 0.8906 if the 2e^-gamma discrepancy is the truncation.
fn main(){
 let args:Vec<f64>=std::env::args().skip(1).map(|a|a.parse().unwrap()).collect();
 for &nf in &args{ let n=nf as u64; let z=(nf.sqrt()) as usize;
   let mut sv=vec![true;z+1]; let mut ps:Vec<u64>=vec![]; for i in 2..=z{ if sv[i]{ if i>2{ps.push(i as u64);} let mut j=i*i; while j<=z{sv[j]=false;j+=i;} } }
   let pi:f64=ps.iter().map(|&p|1.0-1.0/(p as f64-1.0)).product();
   // DFS with primes descending to prune: d<=n, product of distinct odd primes <= z
   let mut w=0f64; let mut cnt=0u64; let mut stack:Vec<(usize,u64,f64,f64)>=vec![(0,1,1.0,1.0)];
   while let Some((i,d,ph,sg))=stack.pop(){ w+=sg/ph; cnt+=1;
     for j in i..ps.len(){ let nd=d.saturating_mul(ps[j]); if nd>n{break;} stack.push((j+1,nd,ph*(ps[j]-1) as f64,-sg)); } }
   println!("n={:.3e} z={} #d={} W={:.6e} Pi={:.6e} W/Pi={:.5}  (e^g/2={:.5})",nf,z,cnt,w,pi,w/pi,(0.5772156649015329f64).exp()/2.0);
 }
}
