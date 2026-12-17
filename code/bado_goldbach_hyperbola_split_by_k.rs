// Bado's Legendre sieve, exact: A(n)=#{primes q<=n-2 odd: no odd prime p<=sqrt n, p∤n, divides n-q}  = sum_d mu(d) N_d,
// N_d = #{k>=1: n-kd prime}, d squarefree, prod of odd primes p<=sqrt n, p∤n. Error budget by size of d.
fn main(){
 let n:usize=std::env::args().nth(1).unwrap().parse().unwrap();
 let mut sv=vec![true;n+1]; sv[0]=false; sv[1]=false; for i in 2..=n{ if sv[i]{ let mut j=i*i; while j<=n{sv[j]=false;j+=i;} } }
 let s=(n as f64).sqrt() as usize;
 let ps:Vec<usize>=(3..=s).filter(|&p|sv[p]&&n%p!=0).collect();
 let pin=(3..=n-2).filter(|&q|sv[q]).count() as f64; // odd primes q<=n-2
 let mut phi=vec![0f64;ps.len()]; for (i,&p) in ps.iter().enumerate(){ phi[i]=(p-1) as f64; }
 // buckets by theta = ln d / ln n, 20 bins of width .05 up to 1
 let nb=20; let mut e_signed=vec![0f64;nb]; let mut e_abs=vec![0f64;nb]; let mut cnt=vec![0u64;nb];
 let mut total=0f64; let mut main=0f64; let mut e2=0f64; let mut e2hi=0f64;
 // DFS: stack of (index, d, phi_d, sign)
 let mut stack:Vec<(usize,usize,f64,f64,f64)>=vec![(0,1,1.0,1.0,1.0)];
 let ln=(n as f64).ln();
 let cn:f64=ps.iter().map(|&p|{let q=p as f64; q*(q-2.0)/((q-1.0)*(q-1.0))}).product();
 let rcap=(s+2) as usize; let mut spfk=vec![0u32;rcap+1]; for i in 2..=rcap { if spfk[i]==0 { let mut j=i; while j<=rcap { if spfk[j]==0 { spfk[j]=i as u32; } j+=i; } } }
 let np:Vec<usize>=(3..=s).filter(|&p|sv[p]&&n%p==0).collect(); let bn:f64=np.iter().map(|&p|p as f64/(p as f64-1.0)).product();
 let mut tail_main=0f64; let kb=40usize; let mut sk=vec![0f64;kb+1]; let mut vk=vec![0f64;kb+1]; let mut sold=0f64; let mut vold=0f64; // sum over d>n of mu(d) pi/phi(d) (N_d=0)
 // d>n terms: enumerate d up to a cap to estimate tail via product identity instead: main total = pin*prod(1-1/(p-1))
 while let Some((i,d,ph,sg,rr))=stack.pop(){
   // count N_d
   let mut nd=0u64; let mut m=n as i64 - d as i64; while m>=2 { if sv[m as usize]{nd+=1;} m-=d as i64; }
   let exp={ let mut sm=0f64; let mut last=0usize; let mut _l=last; let dphi=1.0/ph_phi(d,&ps,&phi); let mut k=1usize; loop { let t=k*d; if t+3>n {break;} let q=n-t; if k%2==1 && !np.iter().any(|&p|k%p==0) { let w=2.0*bn/(q as f64).ln(); if d>k { let mut r2=1f64; let mut x=k; while x>1 { let p=if x<=rcap {spfk[x] as usize} else {x}; while x%p==0 { x/=p; } if p>2 && n%p!=0 && d%p!=0 { r2*=(p as f64-1.0)/(p as f64-2.0); } } let e=w*cn*rr*r2; sm+=e; let a=if sv[q]{1.0}else{0.0}; let df=sg*(a-e); if k<=kb { sk[k]+=df; vk[k]+=(a-e)*(a-e);} else { sold+=df; vold+=(a-e)*(a-e);} } else { let e=w*dphi; sm+=e; let a=if sv[q]{1.0}else{0.0}; let df=sg*(a-e); sk[0]+=df; vk[0]+=(a-e)*(a-e); } } k+=2; } sm }; let err=sg*(nd as f64-exp);
   total+=sg*nd as f64; main+=sg*exp; e2+=err*err; if (d as f64)>(n as f64).sqrt(){e2hi+=err*err;}
   let b=(((d as f64).ln()/ln)*20.0) as usize; let b=b.min(nb-1);
   e_signed[b]+=err; e_abs[b]+=err.abs(); cnt[b]+=1;
   for j in i..ps.len(){ let nd2=d.saturating_mul(ps[j]); if nd2>n{ continue; } stack.push((j+1,nd2,ph*phi[j],-sg,rr*(ps[j] as f64-1.0)/(ps[j] as f64-2.0))); }
 }
 for k in (1..=kb).step_by(2){ println!("k={:>2}  sum_d mu(d)(1-expected) = {:>10.2}   sum sq = {:>12.1}",k,sk[k],vk[k]); } println!("k>{} (d>k)  {:>10.2}  sumsq {:.1};   region d<=k: {:>10.2} sumsq {:.1}",kb,sold,vold,sk[0],vk[0]);
 let fullmain=pin*ps.iter().map(|&p|1.0-1.0/(p as f64-1.0)).product::<f64>();
 println!("n={} pi(n)={} A(n)=sum_(d<=n) mu N_d = {}  [main with all d<=n: {:.1}; full-product main (d unrestricted): {:.1}]",n,pin,total,main,fullmain);
 println!("theta-bin   #d     signed-error   abs-error");
 let mut cs=0f64; for b in 0..nb{ cs+=e_signed[b]; println!("{:.2}-{:.2} {:>8} {:>13.1} {:>13.1}   cum signed {:.1}",b as f64/20.0,(b+1) as f64/20.0,cnt[b],e_signed[b],e_abs[b],cs); }
 println!("sqrt(sum E_d^2)={:.1}  signed err (d<=n) A-M={:.1}  ratio signed/sqrt={:.3}; share of sum E^2 from d>sqrt n: {:.3}",e2.sqrt(),total-main,(total-main)/e2.sqrt(),e2hi/e2); let eabs:f64=e_abs.iter().sum(); println!("sum |E_d| = {:.1}  = {:.2} x A(n);  total error (A - fullmain)= {:.1}",eabs,eabs/total,total-fullmain);
}
fn ph_phi(d:usize, ps:&Vec<usize>, _phi:&Vec<f64>)->f64{ let mut r=1f64; let mut x=d; for &p in ps.iter(){ if p*p>x {break;} if x%p==0 { r*=(p as f64-1.0)/(p as f64); while x%p==0{x/=p;} } } if x>1 { r*=(x as f64-1.0)/(x as f64); } r }
