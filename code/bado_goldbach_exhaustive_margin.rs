// A(n) for ALL even n<=N: primes q<=n-1 with n-q free of odd primes p<=sqrt n, p∤n. Reports min of A(n)/(n/ln^2 n) and min A(n)-(omega+2), per decade-window.
fn main(){let nn:usize=std::env::args().nth(1).unwrap().parse().unwrap();
let mut spf=vec![0u32;nn+1];for i in 2..=nn{if spf[i]==0{let mut j=i;while j<=nn{if spf[j]==0{spf[j]=i as u32;}j+=i;}}}
let pr:Vec<usize>=(2..=nn).filter(|&i|spf[i] as usize==i).collect();
let mut w=10000usize; let mut mn=f64::MAX; let mut mnn=0; let mut mm=i64::MAX;let mut mmn=0;
let mut n=6;while n<=nn{
 let z=(n as f64).sqrt() as usize; let mut a=0i64;
 for &q in pr.iter(){ if q>=n{break;} let mut m=n-q; let mut ok=true; while m>1{let p=spf[m] as usize; if p>2 && p<=z && n%p!=0{ok=false;break;} while m%p==0{m/=p;}} if ok{a+=1;} }
 let mut om=0;let mut x=n;while x>1{let p=spf[x] as usize;om+=1;while x%p==0{x/=p;}}
 let r=a as f64/(n as f64/((n as f64).ln().powi(2))); if n>=w/10 && r<mn{mn=r;mnn=n;} let s=a-(om as i64+2); if n>=w/10 && s<mm{mm=s;mmn=n;}
 if n+2>nn || (n>=w && true){ println!("window up to {}: min A/(n/ln^2 n)={:.3} at n={}; min A-(omega+2)={} at n={}",n,mn,mnn,mm,mmn); mn=f64::MAX;mm=i64::MAX; w*=10; }
 n+=2;}}
