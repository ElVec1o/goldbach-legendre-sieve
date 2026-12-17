// Mobius-prime correlation over smooth moduli: for m in (n/lo, n), m odd squarefree, P+(m)<=sqrt n, gcd(m,n)=1,
// compare mean of mu(m) over all such m with mean over those with n-m prime.
fn main(){
 let a:Vec<f64>=std::env::args().skip(1).map(|s|s.parse().unwrap()).collect();
 let n=a[0] as usize; let frac=a[1]; // consider m > frac*n
 let mut spf=vec![0u32;n+1]; let mut pr:Vec<usize>=vec![];
 for i in 2..=n{ if spf[i]==0{spf[i]=i as u32;pr.push(i);} for &p in &pr{ if p>spf[i] as usize||i*p>n{break;} spf[i*p]=p as u32; } }
 let isp=|x:usize|x>=2&&spf[x] as usize==x;
 let z=(n as f64).sqrt() as usize;
 let (mut na,mut sa,mut np,mut sp)=(0f64,0f64,0f64,0f64); let (mut wr,mut wmu)=(0f64,0f64);
 let lo=(frac*n as f64) as usize;
 for m in lo..n-2{ if m%2==0{continue;} // squarefree, smooth, mu
   let mut x=m; let mut mu=1i32; let mut ok=true; let mut big=false; let mut rr=1f64;
   while x>1{ let p=spf[x] as usize; if p>z{big=true;break;} x/=p; if x%p==0{ok=false;break;} if n%p==0{ok=false;break;} mu=-mu; rr*=(p as f64-1.0)/(p as f64-2.0); }
   if !ok||big{continue;}
   na+=1.0; sa+=mu as f64; wr+=rr; wmu+=rr*mu as f64;
   if isp(n-m){ np+=1.0; sp+=mu as f64; } }
 let ma=sa/na; let mp=sp/np; let se=((1.0-ma*ma)/np).sqrt();
 println!("   local-density prediction of mean mu given n-m prime: {:+.4}",wmu/wr);
 println!("n={} m>{}n: smooth squarefree coprime m: {} (mean mu {:+.4}); with n-m prime: {} (mean mu {:+.4}); diff {:+.4} = {:+.1} sigma; implied excess sum mu = {:+.1}",n,frac,na,ma,np,mp,mp-ma,(mp-ma)/se,(mp-ma)*np);
}
