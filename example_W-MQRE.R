# This file provide an example of using th Weighted M-quantile random effects regression.
# contact: francesco.schirripa@ec.unipi.it

rm(list=ls(all=TRUE))

library("sampling")
# W MQRE code
source("W-MQRE.R") 

  set.seed(88)
  # set the number of cluster in the population
  M=100
  # set the number of sampled cluster 
  m<-50
  # LEVEL-2 residuals (10% contamination)
  m.u<-rbinom(M,1,0.10)
  uj <- (1-m.u)*rnorm(M, 0, sqrt(1)) + m.u*rnorm(M, 9, sqrt(20))
  # set the population in each cluster
  Nj<-rep(50,M)
  N<-sum(Nj)
  
  # define the id group
  id.gr<-seq(1:M)
  id2<-rep(1:M, Nj)
  id1<-seq(1:N)
  
  # LEVEL-1 residuals (10% contamination)
  m.e<-rbinom(N,1,0.10)
  e <-  (1-m.e)* rnorm(N, 0, sqrt(3.3))+ m.e*rnorm(N, 10, sqrt(75))
  
  # define the cluster for sampling the level-1 units
  e.ind<-ifelse(e>0,'mag','min')
  ide<-ifelse(e>0,2000,1000)
  ide2<-id2+ide
  
  # covariates
  x1<-runif(N,0,20)
  x2<-rbinom(N,1,0.5)
  # target variable
  yij<-100+2*x1+x2+rep(uj,Nj)+e
  # pobabilities of inclusion at level 2
  pj<-inclusionprobabilities((1/(1+exp(-uj/2))),m)
  
  # population dataframe
  pop<-data.frame(id1,id2, yij, x1=x1, x2, 
                  Nj=rep(Nj,Nj), uj=rep(uj,Nj),e, 
                  pj=rep(pj,Nj),  e, e.ind, id.e=ide2)
  # sampling weights at level 2
  pop$w2<-1/pop$pj
  
  # first stage sampling 
  stage1<-sample(id.gr,size=m,replace = F, prob=pj)
  stage1.d<-data.frame(id2=stage1)
  sample1<-merge.data.frame(pop,stage1.d, 
                            by.x ="id2", by.y = "id2")
  
  #Second stage: sampling level-1 units
  sample1=sample1[order(sample1$id.e),]
  sample1$ID_1=rep(1:dim(sample1)[1])
  f<-data.frame(table(sample1$id2))
  ni<-f$Freq*0.3
  n.min<-floor(ni*0.30+0.5)
  n.mag<-floor(ni*0.70)
  stage2= strata(sample1,stratanames="id.e",
                          size=c(n.min,n.mag), method="srswor")
  sample<-getdata(sample1,stage2)
    
  sample=sample[order(sample$id1),]
  nj<-data.frame(table(sample$id2))
  sample$id<-rep(1:m,nj$Freq)
  id<-rep(1:m,nj$Freq)
  # sampling weights at level-1
  w1=1/sample$Prob
  sample$w1<-w1
    
  # matrix of sample covariates for W-MQRE
  X<-cbind(1, sample$x1,sample$x2)

  # W-MQRE (at quantile q=0.5)
  fit<-mqre_wt(y=sample$yij, x=X,  w1=sample$w1, w2=sample$w2, scaling="2",
               group=id, qtl=0.5, k=1.345, k_v=1.345)
      
