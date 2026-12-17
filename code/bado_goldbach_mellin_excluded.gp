\p 30
default(parisizemax,"300M");
K=7; PP=1000000;
lnG=O(s^K);
forprime(p=2,PP, u=exp(-s*log(p)+O(s^K)); lnG += (if(p==2,0,log(1-u/(p-1))) - log(1-u/p)) );
for(k=0,K-1, lnG += -((-1)^k/k!)*(log(PP)^(k-1))/PP*s^k );
Fs=exp(lnG)/zeta(1+s+O(s^(K+1)));
pred(nn,ex)={ my(R=Fs,A=1.,L=log(nn)); for(i=1,#ex, R/=(1-exp(-s*log(ex[i])+O(s^K))/(ex[i]-1))); forprime(p=3,sqrtint(nn), if(!vecsearch(ex,p), A*=1-1/(p-1)));
 [ (polcoeff(R,1)/L-polcoeff(R,2)/L^2)/A, (polcoeff(R,1)/L-polcoeff(R,2)/L^2+2*polcoeff(R,3)/L^3)/A, (polcoeff(R,1)/L-polcoeff(R,2)/L^2+2*polcoeff(R,3)/L^3-6*polcoeff(R,4)/L^4)/A ] };
{ T=[[10^6,[5],0.96939],[10^7,[5],0.94985],[10^8,[5],0.94036],[10^9,[5],0.93315],[10^6,[3,5],1.05123],[10^7,[3,5],1.02903],[10^8,[3,5],1.01124],[10^9,[3,5],0.99537],[10^7,[3,5,7],1.05267],[10^8,[3,5,7],1.03554]];
  for(i=1,#T, r=pred(T[i][1],T[i][2]); print(T[i][1]," excl ",T[i][2],"  exact ",T[i][3],"  ord2/3/4: ",precision(r[1],5)," ",precision(r[2],5)," ",precision(r[3],5))); }
