require(MASS)
require(nlme)
require(Matrix)
mqre_wt<-function(y,x,w1,w2,scaling=c("1","2"),group,qtl,tol=1e-06,maxit=100,k=100,k_v=100)
  
{
  
  my.psi<-function(u,q,k){
    sm<-median(abs(u))/0.6745
    w <- psi.huber(u/sm,k)
    ww <- 2 * (1 - q) * w
    ww[u> 0] <- 2 * q * w[u > 0]
    w <- ww
    w*u
  }
  
  der.psi<-function(u,q,k){
    sm<-median(abs(u))/0.6745
    u<-u/sm
    der.psi <- ifelse(abs(u) <= k, 1, 0)
    ww <- 2 * (1 - q) * der.psi
    ww[u> 0] <- 2 * q * der.psi[u > 0]
    w <- ww
    w
  }
  
  
  n=length(y)
  ni=table(group)
  m=length(ni)
  areanumber=m
  p=ncol(x)
  gg=unique(group)
  
  z=matrix(0,n,m)
  kk=0
  for (j in 1:m){for(i in 1:ni[j]){
    kk=kk+1
    z[kk,j]=1}}
  
  
  const<- 4*k^2*(1-pnorm(k))*((1-qtl)^2+qtl^2) - 4*k*dnorm(k)*((1-qtl)^2+qtl^2) + 4*(1-qtl)^2*(pnorm(0)-(1-pnorm(k))) + 4*qtl^2*(pnorm(k)-pnorm(0))
  K2_value<- const
  K2<-diag(K2_value, n)
  
  #SCALING Weight - Scaling method 1 and 2 in Pfeffermann and unscaled
  if (scaling=="1") {
    sqw<-w1^2
    f<-data.frame(table(group))
    sumsqw<-tapply(sqw, group, sum)
    sumsqw<-rep(sumsqw, f$Freq)
    sumw<-tapply(w1, group, sum)
    sumw<-rep(sumw, f$Freq)
    w1s<-{}
    for  (i in 1:length(w1))
    {
      w1s[i]<- (w1[i]*sumw[i])/sumsqw[i]
    }
    
  }
  
  else if (scaling=="2") {
    f<-data.frame(table(group))
    nj<-rep(f$Freq,f$Freq)
    sumw<-tapply(w1, group, sum)
    sumw<-rep(sumw, f$Freq)
    w1s<-{}
    for  (i in 1:length(w1))
    {
      w1s[i]<- (w1[i]*nj[i])/sumw[i]
    }
  }
  
  else  {
    stop("scaling is not specified correctly")
  }
  
  #diagonal matrix of the first-level weights
  W1<-Diagonal(x=w1s)
  
  #diagonal matrix of the second level weights
  #freq<-data.frame(table(group))
  #w2<-rep(w2,freq$Freq)
  W2<-Diagonal(x=w2)
  
  #STEP 1 (Definition of the starting values)
  w=cbind(x,z)
  fit.H=lm(y~w)
  e.1.H=residuals(fit.H)
  sigma.e.hat.H=sum(e.1.H^2)/(n-(qr(w)$rank))
  
  xx=x
  fit2.H=lm(y~xx)
  e.2.H=residuals(fit2.H)
  A.H= sum(e.2.H^2)
  xx=as.matrix(xx)
  B.H=sigma.e.hat.H*(n-qr(xx)$rank)
  o.H=diag(n)-(xx%*%(ginv(t(xx)%*%xx)%*%t(xx)))
  C.H=sum(diag(t(z)%*%o.H%*%z))
  sigma.v.hat.H=(A.H-B.H)/C.H
  sigmasq0= sigma.e.hat.H #initial values of sigma_sq_e#
  sigmasq0.v=sigma.v.hat.H #initial values sigma_sq_V#
  
  if(dim(x)[2]==1){ls <- lm(y ~ 1)}else{
    ls <- lm(y ~ x[,-1])}
  beta1<-c(ls$coefficients)
  estsigma2u<-sigmasq0.v
  estsigma2e<-sigmasq0
  sigma1<-c(sigmasq0,sigmasq0.v)
  
  # Estimation of beta and sigma
  
  iter<-0
  ZZ<-z%*%t(z)
  
  
  while(TRUE)
  {
    #STEP 1 Estimation of beta
    #STEP 1 Estimation of beta
    xbeta <- c(x %*% beta1)
    R <- Diagonal(x = rep(sigma1[1], n))
    G <- Diagonal(x = rep(sigma1[2], areanumber))
    W1.inv<-chol2inv(chol(W1))
    V.w <- W1.inv%*%R + z %*% G %*% t(z)
    V.w.inv<-chol2inv(chol(V.w))
    U.w <- Diagonal(x=diag(V.w))
    U.w.inv <- chol2inv(chol(U.w))
    r.w <- c(sqrt(U.w.inv) %*% (y - xbeta))
    psi.r.w <- my.psi(as.vector(r.w[[1]]), k = k, q=qtl)
    der.psi.r.w <- der.psi(as.vector(r.w[[1]]), k = k, q=qtl)
    qq.w <- W2%*%V.w.inv %*% sqrt(U.w) %*% psi.r.w
    qq<-V.w.inv %*% sqrt(U.w) %*% psi.r.w
    q1.w <- t(x) %*% qq.w
    KK5.w<-sqrt(U.w) %*% V.w.inv
    UW2<-W2%*% sqrt(U.w.inv)
    M1.w <- t(x) %*% UW2 %*%Diagonal(x=der.psi.r.w)%*%KK5.w%*%x
    beta.w <- beta1 + c(solve(M1.w) %*% q1.w)[[1]]
    KK0.w<-t(psi.r.w)%*% W2%*% KK5.w
    A1.w=KK0.w%*% W1.inv%*%qq
    A2.w=KK0.w%*%ZZ%*% qq
    A.w <- matrix(c(A1.w[1],A2.w[1]), nrow = 2, ncol=1)
    
    KK1.w<-W2%*%K2%*%V.w.inv
    KK2.w<-KK1.w%*%W1.inv%*%V.w.inv%*%W1.inv
    KK22.w<-KK1.w%*%W1.inv%*%V.w.inv%*%ZZ
    KK3.w<-KK1.w%*%ZZ%*%V.w.inv%*%W1.inv
    KK33.w<-KK1.w%*%ZZ%*%V.w.inv%*%ZZ
    t1=sum(diag(KK2.w))
    t2=sum(diag(KK22.w))
    t3=sum(diag(KK3.w))
    t4=sum(diag(KK33.w))
    T1.w<- matrix(c(t1,t3,t2,t4), nrow = 2, ncol=2)
    sigma.w=chol2inv(chol(T1.w))%*%A.w
    
    
    #fehler <- sum(abs(beta.w[1] - beta1[1]) + abs(beta.w[2] -beta1[2]) + abs(sigma.w[2] -sigma1[2]) +  abs(sigma.w[1] -sigma1[1]))
    fehler <- sum(abs(beta.w- beta1)+ abs(sigma.w[2] -sigma1[2]) +  abs(sigma.w[1] -sigma1[1]))
    
    ifelse (iter < maxit, ifelse(fehler > tol, {iter=iter+1}, {break}), {break})
    beta1 <- as.vector(beta.w)
    sigma1<-sigma.w
  }
  
  R <- Diagonal(x = rep(sigma1[1], n))
  G <- Diagonal(x = rep(sigma1[2], areanumber))
  V.w <- W1.inv%*%R + z %*% G %*% t(z)
  V.w.inv<-chol2inv(chol(V.w))
  U.w <- Diagonal(x=diag(V.w))
  U.w.inv <- chol2inv(chol(U.w))
  xbeta <- c(x %*% beta1)
  r.w <- c(sqrt(U.w.inv) %*% (y - xbeta))
  psi.r.w<-my.psi(as.vector(r.w[[1]]), k = k, q=qtl)
  der.psi.r.w <- der.psi(as.vector(r.w[[1]]), k = k, q=qtl)
  
  #SE variance components
  si=array(c(rep(0,(m*2))),dim=c(2,1,m))
  Hi=array(c(rep(0,(m*2))),dim=c(2,2,m))
  
  for (i in 1:m)
  {
    zi=matrix(rep(1,ni[i]),ni[i],1)
    ZZi<-zi%*%t(zi)
    s<-matrix(0,2,1)
    Hessian=matrix(0,2,2)
    
    w1s.area<-w1s[group==i]
    W1h<-Diagonal(x=w1s.area)
    W1h.inv<-chol2inv(chol(W1h))
    w2h.area<-w2[group==i]
    W2h<-Diagonal(x=w2h.area)
    
    Vh<-sigma1[1]*diag(1,ni[i],ni[i])%*%W1h.inv+sigma1[2]*zi%*%t(zi)
    Vih<-chol2inv(chol(Vh))
    Uh <- diag(diag(Vh),ni[i],ni[i])
    Uih <- chol2inv(chol(Uh))
    
    res1<-r.w[[1]][group==i]
    res2<-psi.r.w[group==i]
    res3<-der.psi.r.w[group==i]
    
    K2.i<-diag(K2_value, ni[i])
    Part1<-Vih%*%sqrt(Uh)%*%matrix(c(res2),ni[i],1)
    Part2<-Vih%*%ZZi
    
    s[1,1]<-as.numeric(0.5*t(Part1)%*%W2h%*%ZZi%*%Part1-0.5*sum(diag(K2.i%*%W2h%*%Part2)) )
    s[2,1]<-as.numeric(0.5*t(Part1)%*%W2h%*%W1h.inv%*%Part1-0.5*sum(diag(K2.i%*%W2h%*%Vih)) )
    si[,1,i]  <-s
    
    Part3<-t(diag(res3,ni[i])%*%Uih%*%res1)%*%sqrt(Uh)%*%Vih
    Part4<-t(res2)%*%sqrt(Uih)%*%Vih
    Part5<-t(res2)%*%sqrt(Uh)%*%Vih
    
    Hessian[1,1]=((-0.5*Part3%*%W2h+0.5*Part4%*%W2h-Part5%*%ZZi%*%Vih%*%W2h)%*%
                    ZZi%*%t(Part5)+0.5*sum(diag(K2.i%*%W2h%*%Part2%*%Part2)))[1,1]
    
    Hessian[1,2]=((-0.5*Part3%*%W2h%*%W1h.inv+0.5*Part4%*%W2h%*%W1h.inv-Part5%*%Vih%*%W2h%*%W1h.inv)%*%
                    ZZi%*%t(Part5)+0.5*sum(diag(K2.i%*%W2h%*%Vih%*%Part2%*%W1h.inv)))[1,1]
    
    Hessian[2,1]=((-0.5*Part3%*%W2h%*%W1h.inv+0.5*Part4%*%W2h%*%W1h.inv-Part5%*%Vih %*%W2h%*%W1h.inv%*%ZZi)%*%
                    t(Part5)+0.5*sum(diag(K2.i%*%W2h%*%Vih%*%Part2%*%W1h.inv)))[1,1]
    
    Hessian[2,2]=((-0.5*Part3%*%W2h+0.5*Part4%*%W2h-Part5%*%Vih%*%W2h%*%W1h.inv)%*%W1h.inv%*%
                    t(Part5)+0.5*sum(diag(K2.i%*%W2h%*%Vih%*%W1h.inv%*%Vih%*%W1h.inv)))[1,1]
    Hi[,,i]<-Hessian
    
  }
  
  B2=matrix(0,2,2)
  
  B2[1,1]=sum(si[1,1,]*si[1,1,])
  B2[1,2]=sum(si[1,1,]*si[2,1,])
  B2[2,1]=sum(si[2,1,]*si[1,1,])
  B2[2,2]=sum(si[2,1,]*si[2,1,])
  
  
  
  C2=matrix(0,2,2)
  C2[1,1]=sum(Hi[1,1,])
  C2[1,2]=sum(Hi[1,2,])
  C2[2,1]=sum(Hi[2,1,])
  C2[2,2]=sum(Hi[2,2,])
  
  I.matrix<- solve(C2)%*%B2%*%solve(C2)
  stde.u=sqrt(I.matrix[1,1])
  stde.e=sqrt(I.matrix[2,2])
  
  
  #STEP 3
  
  si=array(c(rep(0,(m*p))),dim=c(p,p,m))
  Hi=array(c(rep(0,(m*p))),dim=c(p,p,m))
  
  for (i in 1:m)
  {
    zi=matrix(rep(1,ni[i]),ni[i],1)
    
    w1s.area<-w1s[group==i]
    W1h<-Diagonal(x=w1s.area)
    W1h.inv<-chol2inv(chol(W1h))
    w2h.area<-w2[group==i]
    W2h<-Diagonal(x=w2h.area)
    
    Vh<-sigma1[1]*diag(1,ni[i],ni[i])%*%W1h.inv+sigma1[2]*zi%*%t(zi)
    Vih<-chol2inv(chol(Vh))
    Uh <- diag(diag(Vh),ni[i],ni[i])
    Uih <- chol2inv(chol(Uh))
    
    xi<-x[group==i,]
    xi<-matrix(x[group==i,],nrow=ni[i],ncol=p)
    res1<-r.w[[1]][group==i]
    res2<-psi.r.w[group==i]
    res3<-der.psi.r.w[group==i]
    
    si[,,i]<-as.matrix(t(xi)%*%W2h%*%Vih%*%sqrt(Uh)%*%res2%*%t(res2)%*%W2h%*%sqrt(Uh)%*%Vih%*%xi)
    Hi[,,i]<-as.matrix(t(xi)%*%W2h%*%Vih%*%diag(res3,ncol=ni[i])%*%xi)
  }
  
  B1=matrix(0,p,p)
  for(i in 1:p){
    for(j in 1:p){
      B1[i,j]=sum(si[i,j,])
    }
  }
  
  C1=matrix(0,p,p)
  for(i in 1:p){
    for(j in 1:p){
      C1[i,j]=sum(Hi[i,j,])
    }}
  
  var.beta=solve(C1)%*%B1%*%t(solve(C1))
  
  sqrt.beta=NULL
  for (oo in 1:p)
  {sqrt.beta[oo]=sqrt(var.beta[oo,oo])}
  
  zd<-beta1/(sqrt.beta)
  sig<-0
  
  for (oo in 1:p){
    {if (zd[oo]>0) sig[oo]<-(1-pnorm(zd[oo]))*2
    else sig[oo]<-(pnorm(zd[oo]))*2}}
  
  Beta=beta1
  Std.Error=sqrt.beta
  z_value=zd
  p_value=sig

  
  risultati<-cbind(Beta,Std.Error,z_value,p_value)
  
  nnn=NULL
  if (p>1){for (oo in 2:p)
  {tmp.n=paste("X",(oo-1))
  nnn=c(nnn,tmp.n)
  }
  }
  
  if (p==1)res.b=data.frame(round(risultati,5),row.names=c("Const"))
  if (p>1)res.b=data.frame(round(risultati,5),row.names=c("Const",nnn))
  #print(res.b)
  
  Value=(c(sigma1[1],sigma1[2]))
  Std.Error=(c(stde.e,stde.u))
  I.low.e=sigma1[1]*exp(qnorm(0.025,0,1)*(1/sigma1[1])*stde.e)
  I.low.u=sigma1[2]*exp(qnorm(0.025,0,1)*(1/sigma1[2])*stde.u)
  I.up.e=sigma1[1]*exp(qnorm(0.975,0,1)*(1/sigma1[1])*stde.e)
  I.up.u=sigma1[2]*exp(qnorm(0.975,0,1)*(1/sigma1[2])*stde.u)
  low<-c(I.low.e,I.low.u)
  up<-c(I.up.e,I.up.u)
  risultati<-cbind(Value,Std.Error,low,up)
  
  res.s=data.frame(round(risultati,5),row.names=c("Variance level 1","Variance level 2"))
  # Prediction Random Effects
  it<-1
  
  R <- diag(rep(sigma1[1], n))
  G <- diag(rep(sigma1[2], m))
  W.1<-diag(w1s,n)
  W1.inv<-   chol2inv(chol(W.1))
  V <- W1.inv%*%R + z %*% G %*% t(z)
  
  G.inv          <- chol2inv(chol(G))
  R.inv          <- chol2inv(chol(R))
  WR             <- sqrt(W.1) %*% sqrt(R.inv)
  V.inv          <- chol2inv(chol(V))
  
  U              <- diag(diag(V))
  U.inv          <- chol2inv(chol(U))
  
  xbeta          <- c(x %*% beta1)
  eblup.v <- c(G %*% t(z) %*% V.inv %*% (y - xbeta))   #eblup senza sommatoria (u*) come in STATA
  
  res.new        <- c(sqrt(U.inv) %*% (y - xbeta))
  res.robust     <- my.psi(as.vector(res.new), k = k, q=qtl)
  der.psi.r      <- der.psi(as.vector(res.new), k = k, q=qtl)
  
  sum.v          <- NULL
  vv             <- NULL
  v0             <- eblup.v
  
  repeat
  {
    J            <- c(rep(0,it-1), -1, 1)
    J            <- J[2:(it+1)]
    
    zv0            <- rep(v0,times=c(ni))
    r1             <- c(WR %*% (y - xbeta - zv0))
    psi.r1         <- my.psi(as.vector(r1), k = k_v, q=qtl)
    
    
    v1             <-  c(sqrt(G.inv) %*% v0)
    psi.v1         <- my.psi(as.vector(v1), k = k_v, q=qtl)
    
    
    H              <- t(z) %*% WR %*%  psi.r1 - sqrt(G.inv) %*% psi.v1
    E.psi.der      <- pnorm(k_v) - pnorm(-k_v)
    
    
    HH             <- t(z) %*% WR %*% diag(rep(E.psi.der, n)) %*% WR %*% z + sqrt(G.inv) %*% diag(rep(E.psi.der, m)) %*% sqrt(G.inv)
    
    v0             <- v0 + c(solve(HH) %*% H)
    vv             <- cbind(vv, v0)
    
    sum.v0         <- sum(abs(v0))
    sum.v          <- c(sum.v, sum.v0)
    
    erreur         <- abs(sum(J * sum.v))
    ifelse (it < maxit, ifelse(erreur > tol, {it=it+1}, {break}), {break})
  }
  
  conv           <- ifelse(it < maxit, 1, 0)
  n.iter         <- it
  
  rob.v       <- v0
  u<-rep(rob.v,ni)
  y.hat<-xbeta+u
  
  list(Fixed.Effects=res.b, Variances=res.s, quantile=qtl,rand.eff=rob.v)
  
}