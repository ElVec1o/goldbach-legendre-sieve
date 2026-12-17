// Autocorrelation of z(n) = (R(n) - S(n) n)/sqrt(V0(n)) over consecutive even n.
fn main(){
 let args:Vec<usize>=std::env::args().skip(1).map(|a|a.parse().unwrap()).collect();
 let n0=args[0]&!1usize; let cnt=args[1]; let nm=n0+2*cnt+10;
 let mut comp=vec![0u8;nm/16+2];
 let isc=|c:&Vec<u8>,x:usize|->bool{ let i=x/2; c[i>>3]>>(i&7)&1==1 };
 let mut i=3; while i*i<=nm{ if !isc(&comp,i){ let mut j=i*i; while j<=nm{ let k=j/2; comp[k>>3]|=1<<(k&7); j+=2*i;} } i+=2; }
 let isp=|x:usize|->bool{ x==2||(x>2&&x%2==1&&!isc(&comp,x)) };
 let mut pr:Vec<u32>=vec![2]; let mut x=3; while x<=nm{ if !isc(&comp,x){pr.push(x as u32);} x+=2; }
 let lnp:Vec<f64>=pr.iter().map(|&p|(p as f64).ln()).collect();
 let c2=0.6601618158468696f64; let pi2_6=std::f64::consts::PI.powi(2)/6.0;
 let sing=|n:usize|->f64{ let mut m=n; while m%2==0{m/=2;} let mut s=2.0*c2; let mut f=3; while f*f<=m{ if m%f==0{ s*=(f as f64-1.0)/(f as f64-2.0); while m%f==0{m/=f;} } f+=2;} if m>2{ s*=(m as f64-1.0)/(m as f64-2.0);} s };
 let mut z:Vec<f64>=Vec::with_capacity(cnt);
 for t in 0..cnt{ let n=n0+2*t; let l=(n as f64).ln(); let mut r=0f64;
   for (k,&p) in pr.iter().enumerate(){ let p=p as usize; if p>=n{break;} let q=n-p; if q<p{break;} if isp(q){ let w=lnp[k]*(q as f64).ln(); r+= if p==q {w} else {2.0*w}; } }
   for &p in &pr{ let p=p as u64; if p*p>n as u64{break;} let mut pk=p*p; while pk<n as u64{ let q=n-pk as usize; if isp(q){ r+=2.0*(p as f64).ln()*(q as f64).ln(); } pk*=p; } }
   let s=sing(n); let v0=2.0*s*n as f64*(l*l-2.0*l+2.0-pi2_6); z.push((r-s*n as f64)/v0.sqrt()); }
 let m=z.iter().sum::<f64>()/cnt as f64; let var=z.iter().map(|a|(a-m)*(a-m)).sum::<f64>()/cnt as f64;
 let sd=var.sqrt(); let sk=z.iter().map(|a|((a-m)/sd).powi(3)).sum::<f64>()/cnt as f64; let ku=z.iter().map(|a|((a-m)/sd).powi(4)).sum::<f64>()/cnt as f64; let mut ab=z.iter().map(|a|((a-m)/sd).abs()).collect::<Vec<f64>>(); ab.sort_by(|a,b|a.partial_cmp(b).unwrap()); println!("skew={:.3} kurtosis={:.3} (Gaussian: 0, 3); |z/sd| quantiles 50%:{:.2} 90%:{:.2} 99%:{:.2} max:{:.2}",sk,ku,ab[cnt/2],ab[cnt*9/10],ab[cnt*99/100],ab[cnt-1]);
 println!("n0={} count={} mean z={:.3} var z (=lambda)={:.3}",n0,cnt,m,var);
 print!("autocorr lag k (n -> n+2k): "); for &k in &[1usize,2,3,4,5,6,8,10,15,20,30,50,100]{ let mut c=0f64; for t in 0..cnt-k{ c+=(z[t]-m)*(z[t+k]-m); } print!("{}:{:.3} ",k,c/((cnt-k) as f64)/var); } println!();
 print!("block-mean variance ratio Var(mean_B z)*B/var: "); for &b in &[2usize,4,8,16,32,64,128,256]{ let nb=cnt/b; let bm:Vec<f64>=(0..nb).map(|j|z[j*b..(j+1)*b].iter().sum::<f64>()/b as f64).collect(); let mm=bm.iter().sum::<f64>()/nb as f64; let vb=bm.iter().map(|a|(a-mm)*(a-mm)).sum::<f64>()/nb as f64; print!("B={}:{:.3} ",b,vb*b as f64/var); } println!();
}
