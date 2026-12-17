// Pre-registered test: lambda(L) = a - b/L fitted on n<=2e7 (a=0.415,b=2.34) predicts lambda(1e8)=0.288.
fn main(){
 let nm=320_000_000usize; let mut comp=vec![0u8;nm/16+2];
 let isc=|c:&Vec<u8>,x:usize|->bool{ let i=x/2; c[i>>3]>>(i&7)&1==1 };
 let mut i=3; while i*i<=nm{ if !isc(&comp,i){ let mut j=i*i; while j<=nm{ let k=j/2; comp[k>>3]|=1<<(k&7); j+=2*i;} } i+=2; }
 let isp=|x:usize|->bool{ x==2||(x>2&&x%2==1&&!isc(&comp,x)) };
 let mut pr:Vec<u32>=vec![2]; let mut x=3; while x<=nm{ if !isc(&comp,x){pr.push(x as u32);} x+=2; }
 let lnv:Vec<f32>=vec![]; let _=lnv;
 let c2=0.6601618158468696f64; let pi2_6=std::f64::consts::PI.powi(2)/6.0;
 let sing=|n:usize|->f64{ let mut m=n; while m%2==0 {m/=2;} let mut s=2.0*c2; let mut f=3; while f*f<=m{ if m%f==0{ s*=(f as f64-1.0)/(f as f64-2.0); while m%f==0{m/=f;} } f+=2;} if m>2{ s*=(m as f64-1.0)/(m as f64-2.0);} s };
 let mut rng:u64=0xFACADE; let mut next=||{ rng^=rng<<13; rng^=rng>>7; rng^=rng<<17; rng };
 let args:Vec<usize>=std::env::args().skip(1).map(|a|a.parse().unwrap()).collect(); let (lo,hi)=(args[0],args[1]); let mut sum=0f64; let mut sum2=0f64; let cnt=args[2]; let mut ssum=0f64;
 for _ in 0..cnt{
   let n=(lo+(next() as usize%(hi-lo)))&!1usize; let l=(n as f64).ln();
   let mut r=0f64;
   for &p in &pr{ let p=p as usize; if p>=n{break;} let q=n-p; if q<p{break;} if isp(q){ let w=(p as f64).ln()*(q as f64).ln(); r+= if p==q {w} else {2.0*w}; } }
   // prime powers p^k (k>=2) paired with a prime n-p^k, counted twice (ordered pairs)
   for &p in &pr{ let p=p as u64; if p*p>n as u64{break;} let mut pk=p*p; while pk<n as u64{ let q=n-pk as usize; if isp(q){ r+=2.0*(p as f64).ln()*(q as f64).ln(); } pk*=p; } }
   let s=sing(n); let e=r-s*n as f64; let v0=2.0*s*n as f64*(l*l-2.0*l+2.0-pi2_6);
   if e*e/v0>30.0 { println!("OUTLIER n={} r={} S*n={} ratio={}",n,r,s*n as f64,e*e/v0); } sum+=e*e/v0; sum2+=(e*e/v0).powi(2); ssum+=s; }
 let m=sum/cnt as f64; let sd=((sum2/cnt as f64-m*m)/cnt as f64).sqrt();
 println!("n in [{},{}], {} even n: lambda = {:.3} +- {:.3} (mean S = {:.3})",lo,hi,cnt,m,sd,ssum/cnt as f64);
}
