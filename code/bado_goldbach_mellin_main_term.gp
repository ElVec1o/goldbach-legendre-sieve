\p 40
default(parisizemax,"300M");
K=7; PP=4000000;
lnG=O(s^K);
forprime(p=2,PP, u=exp(-s*log(p)+O(s^K)); lnG += (if(p==2,0,log(1-u/(p-1))) - log(1-u/p)) );
for(k=0,K-1, lnG += -((-1)^k/k!)*(log(PP)^(k-1))/PP*s^k );
Fs=exp(lnG)/zeta(1+s+O(s^(K+1)));
print("f1..f5 = ", vector(5,j,polcoeff(Fs,j)), "  2C2=",2*0.6601618158468696);
{ lam=-log(2)+sum(i=1,200000,my(p=prime(i+1)); log(p)/((p-1)*(p-2)));
  print("lambda (series) = ", lam, "   from f: ", polcoeff(Fs,2)/polcoeff(Fs,1)); }
{ vals=[[10^4,0.97121],[10^5,0.93404],[10^6,0.91628],[10^7,0.90828],[10^8,0.90690],[10^9,0.90498],[10^10,0.90392]];
  for(i=1,#vals, nn=vals[i][1]; A=1.; forprime(p=3,sqrtint(nn), A*=1-1/(p-1));
   L=log(nn); f1=polcoeff(Fs,1);f2=polcoeff(Fs,2);f3=polcoeff(Fs,3);f4=polcoeff(Fs,4);
   print(nn,"  computed ",vals[i][2],"  ord1 ",f1/L/A,"  ord2 ",(f1/L-f2/L^2)/A,"  ord3 ",(f1/L-f2/L^2+2*f3/L^3)/A,"  ord4 ",(f1/L-f2/L^2+2*f3/L^3-6*f4/L^4)/A)); }
