// All-n Goldbach statistics via FFT autoconvolution of Lambda: R(n) for every n <= N.
fn fft(re:&mut [f64], im:&mut [f64], cs:&[f64], sn:&[f64], inv:bool){
 let n=re.len(); let mut j=0usize;
 for i in 1..n{ let mut bit=n>>1; while j&bit!=0 { j^=bit; bit>>=1; } j^=bit; if i<j{ re.swap(i,j); im.swap(i,j); } }
 let mut len=2; while len<=n{ let half=len/2; let step=n/len;
   let mut i=0; while i<n{ for k in 0..half{ let wr=cs[k*step]; let wi= if inv { sn[k*step] } else { -sn[k*step] };
       let (ur,ui)=(re[i+k],im[i+k]); let (xr,xi)=(re[i+k+half],im[i+k+half]); let vr=xr*wr-xi*wi; let vi=xr*wi+xi*wr;
       re[i+k]=ur+vr; im[i+k]=ui+vi; re[i+k+half]=ur-vr; im[i+k+half]=ui-vi; } i+=len; }
   len<<=1; }
 if inv{ let s=1.0/n as f64; for v in re.iter_mut(){*v*=s;} for v in im.iter_mut(){*v*=s;} } }
fn main(){
 let nmax:usize=std::env::args().nth(1).unwrap().parse().unwrap(); // N
 let mut size=1usize; while size<2*nmax+2 { size<<=1; }
 let mut spf=vec![0u32;nmax+1]; let mut pr:Vec<usize>=vec![];
 for i in 2..=nmax{ if spf[i]==0{spf[i]=i as u32;pr.push(i);} for &p in &pr{ if p>spf[i] as usize||i*p>nmax{break;} spf[i*p]=p as u32; } }
 let mut re=vec![0f64;size]; let mut im=vec![0f64;size];
 for i in 2..=nmax{ let p=spf[i] as usize; let mut m=i; while m%p==0{m/=p;} if m==1{ re[i]=(p as f64).ln(); } }
 let h=size/2; let mut cs=vec![0f64;h]; let mut sn=vec![0f64;h]; for k in 0..h{ let a=2.0*std::f64::consts::PI*k as f64/size as f64; cs[k]=a.cos(); sn[k]=a.sin(); }
 fft(&mut re,&mut im,&cs,&sn,false);
 for i in 0..size{ let (a,b)=(re[i],im[i]); re[i]=a*a-b*b; im[i]=2.0*a*b; }
 fft(&mut re,&mut im,&cs,&sn,true);
 let c2=0.6601618158468696f64; let pi2_6=std::f64::consts::PI.powi(2)/6.0;
 let sing=|n:usize|->f64{ let mut m=n; let mut s=2.0*c2; while m>1 { let p=spf[m] as usize; while m%p==0{m/=p;} if p>2{ s*=(p as f64-1.0)/(p as f64-2.0); } } s };
 // statistics over even n in decade-like windows
 { let l=(nmax as f64).ln(); let mut tot=0f64; let mut n=10000usize; while n<=nmax { let s=sing(n); let e=re[n]-s*n as f64; tot+=e*e; n+=2; } println!("sum_(even n<=N) e(n)^2 = {:.4e}; / (N^2 ln^2 N) = {:.4}; / (N^2 ln N) = {:.4}; / N^2 = {:.3}",tot,tot/((nmax as f64).powi(2)*l*l),tot/((nmax as f64).powi(2)*l),tot/(nmax as f64).powi(2)); }
 let wins=[(10_000usize,100_000usize),(100_000,1_000_000),(1_000_000,nmax)];
 for &(lo,hi) in &wins{ if lo>=hi||hi>nmax{continue;}
   let mut cnt=0f64; let mut s_e2=0f64; let mut zmin=1e9f64; let mut zmax=-1e9f64; let mut rmin=1e9f64; let mut nrmin=0; let mut zs:Vec<f64>=vec![];
   let mut n=lo&!1usize; while n<hi { let l=(n as f64).ln(); let s=sing(n); let r=re[n]; let e=r-s*n as f64; let v0=2.0*s*n as f64*(l*l-2.0*l+2.0-pi2_6); let z=e/v0.sqrt();
      zs.push(z); s_e2+=e*e; cnt+=1.0; if z<zmin{zmin=z;} if z>zmax{zmax=z;} let q=r/(s*n as f64); if q<rmin{rmin=q;nrmin=n;} n+=2; }
   let m=zs.iter().sum::<f64>()/cnt; let var=zs.iter().map(|a|(a-m)*(a-m)).sum::<f64>()/cnt; let sd=var.sqrt();
   let nlow=zs.iter().filter(|&&a|a < -4.0*sd).count();
   println!("n in [{},{}) even: {} values; lambda={:.4}; min z/sd={:.2} max z/sd={:.2} (Gaussian extremes +-{:.2}); #z<-4sd: {} (Gaussian {:.1}); min R/(S n) = {:.4} at n={}",lo,hi,cnt,var,zmin/sd,zmax/sd,(2.0*cnt.ln()).sqrt(),nlow,cnt*3.17e-5,rmin,nrmin);
 }
}
