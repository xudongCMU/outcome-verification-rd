# Outcome verification | distribution source Step3.20-R0
# Based on analysis Step3.15-R0. The output prefix records the analysis version.
# Rscript --vanilla verify.R --summary   (stored simulation summaries only)
# Workbook mode requires private, separately acquired inputs. See README.md.
# Do not publish generated tables, paths, logs, figures, archives or checkpoints.
# Some progress messages are in Chinese. No network access or package installation.
# Step3.20 computes source-specific checks from the inputs and removes local project
# discovery and embedded case-level margins. The selection and fitting rules remain.
# OpenAI ChatGPT assisted in coding and checks. See DECISIONS.md for the study design.
local({
  step <- "Step3.15-R0_Clinical_"
  need <- function(x, s) if(!isTRUE(x))stop(s,call.=FALSE)
  near <- function(x,y,tol=1e-10) length(x)==length(y) && all(is.finite(x)) &&
    all(is.finite(y)) && max(abs(x-y))<tol
  args <- commandArgs(trailingOnly=TRUE)
  summaryOnly <- identical(args,"--summary")
  need(isTRUE(l10n_info()[["UTF-8"]]) && getRversion()>="4.5.0","Use R 4.5+ with UTF-8.")
  portable <- length(args)==5L && identical(args[1],"--excel")
  need(summaryOnly || portable,"Use --summary or --excel with three workbooks and an existing private output directory.")
  if(summaryOnly){
    out <- clean <- figs <- tempdir()
  }else{
    need(all(file.exists(args[2:4]) & !dir.exists(args[2:4])) && dir.exists(args[5]) &&
         file.access(args[5],2L)==0L,"Check the three input files and the private output directory.")
    canon <- function(v) tolower(paste0(normalizePath(v,winslash="/",mustWork=TRUE),"/"))
    dirs <- canon(args[2:5])
    need(!any(startsWith(dirs,canon("."))) && !any(startsWith(dirs[1:3],dirs[4])) &&
         !startsWith(canon("."),dirs[4]),"Run from the code folder. Keep inputs and outputs separate and outside it.")
    out <- clean <- figs <- normalizePath(args[5],winslash="/",mustWork=TRUE)
  }
  stamp <- format(Sys.time(),"%Y%m%d_%H%M%S")
  dest <- function(label,ext,dir=out) file.path(dir,paste0(step,label,"_",stamp,".",ext))
  logpath <- dest("Run_log","txt")
  need(!file.exists(logpath),"同一秒内已有运行，请勿并发执行。")
  logline <- function(...) {
    s <- paste0(...)
    cat(s,"\n",sep="")
    cat(enc2utf8(paste0(s,"\n")),file=logpath,append=TRUE,sep="")
  }
  if(!summaryOnly)message("Step3.15-R0 启动。仅本地计算，准备复现函数…")
  audit <- function(){
rules <- c("Random","StaticWidth","Greedy95","P10","Gate_Full0","P10_VisibleStructure",
           "ASA_Balanced","AOptimal_RD","Maximin_RD","Uncertainty","ExpectedVariance_RD")
metrics <- c("Ridge","Mean","Worst","Joint","AgeAE","SexAE","ASAAE","AgeWrong","SexWrong","ASAWrong","AnyWrong")
G <- cbind(rep(0:1,4),rep(0:1,each=2,times=2),rep(0:1,each=4))
key <- function(a) paste(a$Cohort,a$Mechanism,a$Rule,sep="/")
need <- function(ok,why) if(!isTRUE(ok))stop(why,call.=FALSE)
# X = binary age >=70, male and high ASA. Y = B/C indicator.
normalize_cohort <- function(x,ci) {
  need(ci %in% 1:2 && is.data.frame(x),"Check cohort input")
  std <- c("Age70","Male","HighASA","BC")
  if(identical(names(x),std)){
    need(all(as.matrix(x) %in% c("0","1")), "Invalid standardized indicators")
    u <- matrix(as.integer(as.matrix(x)),ncol=4)
    return(list(X=u[,1:3,drop=FALSE],Y=u[,4]))
  }
  fields <- if(ci==1) c("Fuga_unificado","grado_fuga","asa","edad","sexo") else
    c("Colon_Rectum","AL_grade","Age","Sex","ASA","AL")
  need(all(fields %in% names(x)) && !anyDuplicated(names(x)), "Unexpected input columns")
  x <- lapply(x[fields],function(v) {v <- trimws(as.character(v)); v[!nzchar(v)] <- NA_character_; v})
  if(ci==1){
    ok <- (x$Fuga_unificado %in% "0" | (x$Fuga_unificado %in% "1" & x$grado_fuga %in% c("A","B","C"))) & !is.na(x$asa)
    g <- x$grado_fuga[ok]
    X <- cbind(as.numeric(x$edad[ok])>=70,x$sexo[ok]=="V",x$asa[ok] %in% c("ASA 3","ASA 4"))
  }else{
    ok <- x$Colon_Rectum %in% "2"
    g <- x$AL_grade[ok]
    need(all((x$AL[ok]=="1")==(g %in% c("B","C"))),"CL02 grade and indicator disagree")
    X <- cbind(as.numeric(x$Age[ok])>=70,x$Sex[ok]=="1",x$ASA[ok]=="3")
  }
  list(X=unname(X*1L),Y=as.integer(g %in% c("B","C")))
}
check_cohort <- function(v,ci) {
  x <- v$X; y <- v$Y
  need(is.matrix(x)&&ncol(x)==3 && nrow(x)==length(y)&&all(x %in% 0:1)&&all(y %in% 0:1),"Invalid binary data")
  need(nrow(x)==c(2369,771)[ci] && sum(y)==c(126,40)[ci] &&
       all(colSums(x)>0 & colSums(x)<nrow(x)), "Check cohort totals or empty groups")
  invisible(TRUE)
}
# H is the masked pool size, u is its high-ASA count. Only visible outcomes enter the score.
gate <- function(n,h,H,u,e,f,best) {
  l <- n-h; v <- H-u; r <- e/(h-u); s <- f/(l-v); g <- u/h-v/l
  need(all(h>u,l>v,u>=0,v>=0,e>=0,e<=h-u,f>=0,f<=l-v),"Insufficient visible ASA information")
  X <- cbind(P=h/n,Leverage=l/h,InvHighN=1/h,HiddenShare=u/H,Gap=g,
     LogRatio=log(((u+.5)/h)/((v+.5)/l)),EmptyHigh=as.numeric(u==0),BestMean=best,Width=100*(u/h+v/l),
     HighEventsVisible=e,HighRate=r,LowRate=s,OverallRate=(e+f)/(n-H),SmoothRatio=((e+.5)/(h-u+1))/((f+.5)/(l-v+1)),
     HighRateByLeverage=r*l/h,LowRateByLeverage=s*l/h,HighRateByGap=r*g,LowRateByGap=s*g,
     HighRateByShare=r*(u/H),LowRateByShare=s*(u/H))
  need(identical(colnames(X),model$Term) && all(is.finite(X)),"Incorrect feature order")
  value <- model$Intercept[1]+drop(sweep(sweep(X,2,model$Center,"-"),2,model$Scale,"/")%*%model$Beta)
  list(score=value,use=(h/n<=.10 & value<0))
}
# Three synthetic tests, including a positive score at the inclusive prevalence boundary.
examples <- function(){
  x <- G[rep(1:8,c(10,5,8,4,1,1,1,0)),]
  out <- do.call(rbind,lapply(c(80,100,200), function(a){
    n1 <- c(300,500,a)
    w <- sweep(x,2,n1,"/")+sweep(1-x,2,1000-n1,"/")
    best <- sum(sort(rowMeans(sweep(w,2,colSums(w),"/")),decreasing=TRUE)[1:6])
    s <- gate(1000,a,30,3,3,45,best)
    data.frame(High=a,Low=1000-a,BestMean=best,ScorePP=s$score,Decision=if(s$use)"Greedy95" else "Random")
  }))
  need(max(abs(out$ScorePP-c(-.0334805523867,.002948959445,.068347629488)))<1e-10 &&
       identical(out$Decision,c("Greedy95","Random","Random")),"Gate check failed")
  # Two negative scores on opposite sides of the inclusive threshold.
  side <- do.call(rbind,lapply(c(100,101),function(a) {
    n1 <- c(300,500,a)
    w <- sweep(x,2,n1,"/")+sweep(1-x,2,1000-n1,"/")
    best <- sum(sort(rowMeans(sweep(w,2,colSums(w),"/")),decreasing=TRUE)[1:6])
    s <- gate(1000,a,30,3,3,30,best)
    data.frame(High=a,Low=1000-a,BestMean=best,ScorePP=s$score,Decision=if(s$use)"Greedy95" else "Random")
  }))
  need(all(side$ScorePP<0) && identical(side$Decision,c("Greedy95","Random")),
       "Check the inclusive high-ASA threshold at 10 percent")
  out$LowEvents <- 45L
  side$LowEvents <- 30L
  rbind(out,side)
}
# Grouped ridge logistic regression and stratified quota allocation.
ridge <- function(n,y,X){
 D <- cbind(1,X)
 nrow0 <- nrow(n)
 beta <- cbind(qlogis(rowSums(y)/rowSums(n)),matrix(0,nrow0,3))
 for(it in 1:35){
   p <- plogis(beta%*%t(D))
   grad <- (y-n*p)%*%D
   grad[,2:4] <- grad[,2:4]-beta[,2:4]
   if(max(abs(grad))<1e-7)break
   h <- n*p*(1-p)
   A <- vector("list",16)
   for(j in 1:4)for(k in j:4) A[[4*(j-1)+k]] <- drop(h%*%(D[,j]*D[,k]))+as.numeric(j==k && j!=1)
   for(j in 1:3)for(k in (j+1):4){
     mult <- A[[4*(j-1)+k]]/A[[5*j-4]]
     grad[,k] <- grad[,k]-mult*grad[,j]
     for(l in k:4) A[[4*(k-1)+l]] <- A[[4*(k-1)+l]]-mult*A[[4*(j-1)+l]]
   }
   for(j in 4:1){
     if(j<4)for(k in (j+1):4)grad[,j] <- grad[,j]-A[[4*(j-1)+k]]*grad[,k]
     grad[,j] <- grad[,j]/A[[5*j-4]]
   }
   beta <- beta+grad/pmax(1,abs(grad[,1]),abs(grad[,2]),abs(grad[,3]),abs(grad[,4]))
 }
 if(it==35)stop("Post-review fit did not converge")
 ref <- optim(rep(0,4),function(b){
    eta <- drop(D%*%b)
    sum(n[1,]*log1p(exp(eta))-y[1,]*eta)+sum(b[-1]^2)/2
 },method="BFGS",control=list(reltol=1e-13,maxit=500))
 if(ref$convergence!=0 || max(abs(plogis(D%*%ref$par)-p[1,]))>1e-4) stop("Independent fit failed")
 attr(p,"iterations") <- it
 attr(p,"maxgrad") <- max(abs(grad))
 attr(p,"maxbfgs") <- max(abs(plogis(D%*%ref$par)-p[1,]))
 p
}
 design <- function(X,n1,N,p,K,coin){
   H <- nrow(X)
   stopifnot(ncol(X)==3,all(X%in%0:1),length(n1)==3,all(n1>0&n1<N),
     length(p)==H,all(p>0&p<1),K>=1,K<=H,K==as.integer(K),length(coin)==1,coin>=0,coin<1)
   C <- sweep(X,2,100/n1,"*")-sweep(1-X,2,100/(N-n1),"*")
   z <- X[,3]
   h <- sum(z)
   l <- H-h
   lo <- max(as.integer(h>0),K-l)
   hi <- min(h,K-as.integer(l>0))
   if(lo>hi)stop("Insufficient stratified budget")
   k <- seq.int(lo,hi)
   q <- p*(1-p)
   r <- C^2*q
   term <- function(b,m){
     if(!any(b))return(matrix(0,length(k),3))
     (sum(b)/m-1) %o% colSums(r[b,,drop=FALSE])
   }
   V <- term(z==1,k)+term(z==0,K-k)
   V0 <- (H/K-1)*colSums(r)
   ratio <- if(K==H)rep(0,length(k)) else apply(sweep(V,2,V0,"/"),1,max)
   trace <- rowSums(V)
   tie <- abs(k*H-K*h)
   ia <- order(signif(trace,12),tie,k)[1]
   im <- order(signif(ratio,12),signif(trace,12),tie,k)[1]
   kh <- c(ASA_Balanced=min(hi,max(lo,K%/%2+(K%%2)*(coin<.5))),
           AOptimal_RD=k[ia],Maximin_RD=k[im])
   sel <- list(Random=seq_len(K))
   pi <- list(Random=rep(K/H,H))
   for(id in names(kh)){
     b <- kh[[id]]
     sel[[id]] <- sort(c(which(z==1)[seq_len(b)],which(z==0)[seq_len(K-b)]))
     pi[[id]] <- ifelse(z==1,b/max(h,1),(K-b)/max(l,1))
   }
   sel$Uncertainty <- order(-signif(q,12),seq_len(H))[seq_len(K)]
   sel$ExpectedVariance_RD <- order(-signif(rowSums(r),12),seq_len(H))[seq_len(K)]
   stopifnot(all(vapply(sel,function(s)length(s)==K&&!anyDuplicated(s)&&all(s%in%seq_len(H)),logical(1))),
     all(vapply(pi,function(v)all(v>0&v<=1)&&abs(sum(v)-K)<1e-9,logical(1))),
     all(V>=0),all(is.finite(ratio)),trace[ia]<=min(trace)+1e-9*max(trace),
     ratio[im]<=min(ratio)+1e-9*max(ratio))
   list(sel=sel,pi=pi,C=C,kh=kh,k=k,V=V,V0=V0)
 }
 fit <- function(n,y,G){
   stopifnot(all(n>=y&y>=0),sum(y)>0,sum(y)<sum(n))
   D <- cbind(1,G)
   b <- c(qlogis(sum(y)/sum(n)),0,0,0)
   for(i in 1:50){
     p <- plogis(drop(D%*%b))
     grad <- drop(crossprod(D,y-n*p))-c(0,b[-1])
     if(max(abs(grad))<1e-8)return(p)
     u <- solve(crossprod(D,D*as.vector(n*p*(1-p)))+diag(c(0,1,1,1)),grad)
     b <- b+u/max(1,abs(u))
   }
   stop("Pre-review fit did not converge")
 }
# Pool columns are in priority order. Selection never receives the concealed outcomes.
select <- function(code,cnt,visible,events,n,n1,coin,K) {
 B <- nrow(code); H <- ncol(code); I <- seq_len(B)
 n0 <- n-n1
 cc <- sweep(G,2,n0,"*")-sweep(1-G,2,n1,"*")
 ww <- sweep(abs(cc),2,100/(n1*n0),"*")
 den <- cnt%*%ww
 val <- Reduce("+",lapply(1:3,function(j) matrix(ww[code,j],B,H)/den[,j]))/3
 best <- t(apply(val,1,function(v)cumsum(sort(v,decreasing=TRUE))))[,1:K,drop=FALSE]
 # Use type queues to skip duplicate covariate profiles. Resolve ties by first available record.
 hd <- matrix(H+1L,B,8); nxt <- code
 for(j in H:1){
   k <- I+(code[,j]-1L)*B; nxt[,j] <- hd[k]; hd[k] <- j
 }
 path <- matrix(0L,B,K); gain <- matrix(0,B,3)
 minRet <- 1
 for(j in seq_len(K)){
   score <- lapply(1:3,function(i) outer(1/den[,i],ww[,i])+gain[,i])
   meanScore <- (score[[1]]+score[[2]]+score[[3]])/3
   weak <- round(pmin(score[[1]],score[[2]],score[[3]]),12)
   weak[hd>H | meanScore < best[,j]*(.95-1e-11)] <- -Inf
   top <- function(m)m[I+(max.col(m,ties.method="first")-1L)*B]
   mx <- top(weak); need(all(is.finite(mx)),"No feasible next choice")
   tie <- round(meanScore,12); tie[weak!=mx] <- -Inf
   pri <- hd; pri[tie!=top(tie)] <- H+1L
   pick <- max.col(-pri,ties.method="first")
   idx <- I+(pick-1L)*B
   path[,j] <- hd[idx]
   hd[idx] <- nxt[I+(path[,j]-1L)*B]
   gain <- gain+ww[pick,,drop=FALSE]/den
   minRet <- min(minRet,rowMeans(gain)/best[,j])
 }
 need(minRet>=.95-2e-11,"Prefix retention violated")
 u <- rowSums(cnt[,5:8,drop=FALSE])
 s <- gate(n,n1[3],H,u,rowSums(events[,5:8,drop=FALSE]),rowSums(events[,1:4,drop=FALSE]),best[,K])
 rand <- matrix(rep(seq_len(K),each=B),B,K)
 mix <- function(take){out <- rand;out[take,] <- path[take,,drop=FALSE];out}
 static <- matrix(round(round(rowMeans(ww),12)*1e9)[code],B,H)
 ord <- list(Random=rand,StaticWidth=t(apply(static,1,function(x)order(-x,method="radix")[1:K])),
     Greedy95=path,P10=mix(rep(n1[3]/n<=.1,B)),Gate_Full0=mix(s$use),P10_VisibleStructure=mix(n1[3]/n<=.1 & u>0))
 # Use separate pre-review probabilities for the five additional designs.
 pp <- t(vapply(I,function(i)fit(visible[i,],events[i,],G),numeric(8)))
 pre <- ridge(visible,events,G)
 discrepancy <- max(abs(pp-pre));need(discrepancy<1e-6,"Two pre-review fits disagree")
 take <- matrix(0L,B,K*5)
 flags <- matrix(0L,B,3L)
 for(i in I){
    ix <- code[i,]
    v <- design(G[ix,,drop=FALSE],n1,n,pp[i,ix],K,coin[i])
    take[i,] <- unlist(v$sel[-1],use.names=FALSE)
    single <- (v$kh==1&u[i]>1)|(K-v$kh==1 & H-u[i]>1)
    flags[i,] <- c(length(v$k)==1,single[2:3])
 }
 for(j in 1:5)ord[[rules[j+6]]] <- take[,(j-1)*K+seq_len(K),drop=FALSE]
 need(identical(names(ord),rules),"Strategy order changed")
 list(orders=ord,checks=data.frame(Greedy=sum(s$use),Absent=sum(u==0),GateEmpty=sum(u==0&s$use),
     Forced=sum(flags[,1]),SingleA=sum(flags[,2]),SingleM=sum(flags[,3]),MinRetention=minRet,
     PreFitDiff=discrepancy,PreGradient=attr(pre,"maxgrad"),PreBFGS=attr(pre,"maxbfgs"),PreSteps=attr(pre,"iterations")))
}
# Recover selected labels and fit the outcome model again. Fixed-cohort truth is used only for scoring.
one_cell <- function(v,ci,mi,B=1000L) {
  X <- v$X;Y <- v$Y; n <- length(Y);n1 <- colSums(X);n0 <- n-n1
  H <- round(.03*n); K <- ceiling(.2*H); I <- seq_len(B)
  mech <- masks[mi,]; weights <- mech$Age^X[,1]*mech$ASA^X[,3]*mech$Event^Y
  base <- 17200000L+100000L*ci+2000L*mi
  raw <- t(vapply(base+I,function(seed){
    set.seed(seed,kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
    h <- order(-log(runif(n))/weights)[1:H]
    c(h[order(runif(n)[h])],runif(1))
  },numeric(H+1L)))
  id <- raw[,seq_len(H),drop=FALSE]; coin <- raw[,H+1L]
  typ <- drop(1+X%*%c(1,2,4))
  code <- matrix(typ[id],B,H); yh <- matrix(Y[id],B,H)
  N <- matrix(tabulate(typ,8),B,8,byrow=TRUE)
  E <- matrix(tabulate(typ[Y==1],8),B,8,byrow=TRUE)
  counts <- function(codes,w=1) sapply(1:8,function(j)rowSums((codes==j)*w))
  cnt <- counts(code); lost <- counts(code,yh)
  chosen <- select(code,cnt,N-cnt,E-lost,n,n1,coin,K)
  idx <- do.call(rbind,chosen$orders)
  need(all(idx>=1&idx<=H) && !any(apply(idx,1,anyDuplicated)),"Duplicate or invalid verification")
  rows <- rep(I,length(rules)); pos <- rows+(idx-1L)*B; M <- length(rows)
  picked <- matrix(code[pos],M,K); truthY <- matrix(yh[pos],M,K)
  left <- cnt[rows,]-counts(picked)
  known <- E[rows,]-lost[rows,]+counts(picked,truthY)
  vis <- N[rows,]-left
  need(all(left>=0 & known>=0 & known<=vis)&&all(rowSums(left)==H-K),"Invalid group counts")
  prob <- ridge(vis,known,G)
  C <- sweep(G,2,n0,"*")-sweep(1-G,2,n1,"*")
  truth <- E[rows,]%*%C
  lo <- known%*%C+left%*%pmin(C,0); hi <- known%*%C+left%*%pmax(C,0)
  pred <- (known+left*prob)%*%C
  need(all(lo<=truth & hi>=truth & pred>=lo-1e-7 & pred<=hi+1e-7),"Identification bounds failed")
  ae <- abs(sweep(pred-truth,2,100/(n1*n0),"*"))
  miss <- sign(round(pred,8))!=sign(truth)
  gain <- 1-(hi-lo)/(cnt[rows,]%*%abs(C))
  Ymat <- cbind(Ridge=rowMeans(ae),Mean=rowMeans(gain),Worst=pmin(gain[,1],gain[,2],gain[,3]),
     Joint=rowSums(lo>0|hi<0)==3,AgeAE=ae[,1],SexAE=ae[,2],ASAAE=ae[,3],
     AgeWrong=miss[,1],SexWrong=miss[,2],ASAWrong=miss[,3],AnyWrong=rowSums(miss)>0)
  need(all(is.finite(Ymat))&&identical(colnames(Ymat),metrics),"Missing metrics")
  one <- function(j)Ymat[I+(j-1L)*B,,drop=FALSE]
  r <- do.call(rbind,lapply(seq_along(rules),function(j){
    x <- one(j); v <- colMeans(x)
    for(ref in c("Random","Gate_Full0")){
      se <- apply(x-one(match(ref,rules)),2,sd)/sqrt(B)
      names(se) <- paste("SE",ref,metrics,sep="_")
      v <- c(v,se)
    }
    v
  }))
  id <- data.frame(Cohort=c("CL01","CL02")[ci],Mechanism=mech$Mechanism,H=H,K=K,Replicates=B)
  # Post hoc evaluation only, after every order, fit and primary metric has been computed.
  bound <- oracle <- NULL
  if (ci==2L && B==1000L && n==771L && H==23L && K==5L) {
    minima <- sign_minima(code,yh,n1,n0,truth[1L,])
    bound <- minima[1L,]
    oracle <- data.frame(Mechanism=mech$Mechanism,Two=bound,Three=minima[2L,])
  }
  # 仅在所有受评选择均已锁定后计算，不把真实标签传回规则。
  # 固定同一遮蔽池，不核查时仅拟合可见资料，分母仍是完整队列。
  before <- ridge(N-cnt,E-lost,G)
  p0 <- (E-lost+cnt*before)%*%C
  err0 <- rowMeans(abs(sweep(p0-truth[I,],2,100/(n1*n0),"*")))
  il <- (E-lost)%*%C + cnt%*%pmin(C,0)
  iu <- (E-lost)%*%C + cnt%*%pmax(C,0)
  pass0 <- rowSums(il>0|iu<0)==3
  preErr <- rowSums(sign(round(p0,8))!=sign(truth[I,]))>0
  need(all(il<=truth[I,] & iu>=truth[I,]),"核查前界限有误")
  Y0 <- cbind(Ridge=err0,AnyWrong=preErr,Joint=pass0)
  # 同批记录上，标准化静态排序对应平均相对收窄的最大值。
  widths <- abs(C); den0 <- cnt%*%widths
  val <- Reduce("+",lapply(1:3,function(j)matrix(widths[code,j],B,H)/den0[,j]))/3
  need(all(abs(rowSums(val)-1)<1e-10),"三对比相对贡献和有误")
  best <- apply(val,1,function(r)sum(sort(r,decreasing=TRUE)[1:K]))
  GG <- one(match("Greedy95",rules))
  gateOut <- one(match("Gate_Full0",rules))
  visOut <- one(match("P10_VisibleStructure",rules))
  floor0 <- .95*best
  need(min(GG[,"Mean"]-floor0)> -1e-9,"95% 下界未复现")
  baseline <- do.call(rbind,lapply(seq_along(rules),function(j){
    res <- one(j); d <- res[,"Ridge"]-err0
    need(all(res[,"Joint"]>=pass0),"核查后不能撤销已确定的方向")
    data.frame(id,Rule=rules[j],Before=mean(err0),After=mean(res[,"Ridge"]),
       PairedChange=mean(d),MCSE=sd(d)/sqrt(B),LowerN=sum(d< -1e-10),HigherN=sum(d>1e-10),
       BeforeAllCorrect=mean(!preErr),AfterAllCorrect=mean(res[,"AnyWrong"]==0),
       BeforeJoint=mean(pass0),AfterJoint=mean(res[,"Joint"]))
  }))
  floorOut <- data.frame(id,UniformExpectation=K/H,MeanOpt=mean(best),MeanFloor=mean(floor0),
       FloorAboveExpected=sum(floor0>K/H+1e-11),Achieved=mean(GG[,"Mean"]),
       AchievedAboveObserved=sum(GG[,"Mean"]>one(1)[,"Mean"]+1e-11))
  dx <- visOut-gateOut
  sameSet <- function(x,y)rowSums(t(apply(x,1,sort))!=t(apply(y,1,sort)))==0
  VG <- data.frame(id,SumDifferent=sum(!sameSet(chosen$orders$Gate_Full0,chosen$orders$P10_VisibleStructure)),
      GateVsRandomDifferent=sum(!sameSet(chosen$orders$Gate_Full0,chosen$orders$Random)),
      Lower=sum(dx[,"Ridge"]< -1e-10),Higher=sum(dx[,"Ridge"]>1e-10),Delta=mean(dx[,"Ridge"]),
      Age=mean(dx[,"AgeAE"]),Sex=mean(dx[,"SexAE"]),ASA=mean(dx[,"ASAAE"]),
      AgeSignPP=100*mean(dx[,"AgeWrong"]),AnySignPP=100*mean(dx[,"AnyWrong"]),
      ASAErrorPP=100*mean(dx[,"ASAWrong"]),MinimumPP=100*mean(dx[,"Worst"]))
  list(audit=bound,baseline=baseline,floor=floorOut,VG=VG,oracle=oracle,stat=data.frame(id,Rule=rules,r,row.names=NULL,check.names=FALSE),
       diag=data.frame(id,SeedBase=base,chosen$checks,PostGradient=attr(prob,"maxgrad"),
       PostBFGS=attr(prob,"maxbfgs"),PostSteps=attr(prob,"iterations")))
}
# Post hoc minimum review counts. A complete-data label is used only here
# to evaluate feasibility in hindsight, after all selection and estimation.
# Column order is age, sex, ASA. D contains the signed integer numerators.
sign_minima <- function(code,yh,n1,n0,D) {
  H <- ncol(code)
  B <- nrow(code)
  need(is.matrix(code) && H>0L && B>0L && identical(dim(yh),dim(code)) &&
       all(code %in% 1:8) && all(yh %in% 0:1) && length(n1)==3L &&
       length(n0)==3L && length(D)==3L && all(n1>0 & n0>0) &&
       all(is.finite(c(n1,n0,D))) && all(c(n1,n0,D)==round(c(n1,n0,D))),
       "Invalid input to sign feasibility check")
  # If a reference is exactly zero, even full review cannot exclude zero.
  limit <- abs(as.numeric(D))
  if(any(limit[c(1,3)]==0))return(matrix(Inf,2L,B))
  # Changing a binary label can reduce the signed margin by at most d.
  # The worst label for a record can differ between contrasts. Each
  # margin must remain strictly positive for all assignments.
  b <- sweep(G,2,n0,"*")-sweep(1-G,2,n1,"*")
  oriented <- sweep(b,2,sign(D),"*")
  d <- pmax(rbind(-oriented,oriented),0)
  profile <- code+8L*yh
  admissible <- d[,1]<limit[1] & d[,3]<limit[3]
  free <- rowSums(d)==0
  # Integer-valued states use exact mixed-radix keys (k, age, ASA).
  radix <- pmin(limit,as.double(H)*pmax(n1,n0)+1)
  need((H+1)*radix[1]*radix[3]<2^53 && H*as.double(max(n1,n0))<2^53,
       "Sign feasibility state exceeds the exact integer range")
  vapply(seq_len(B),function(i) {
    ids <- profile[i,]
    # Always keep zero-cost records unresolved. An individual cost at
    # or above a required limit makes a record ineligible to remain.
    required <- H-sum(free[ids])
    ids <- ids[admissible[ids] & !free[ids]]
    k <- age <- asa <- sex <- 0
    for(j in ids) {
      take <- age < limit[1]-d[j,1] & asa < limit[3]-d[j,3]
      # Existing states correspond to reviewing this record. Appended
      # states correspond to leaving its outcome unresolved.
      k <- c(k,k[take]+1)
      age <- c(age,age[take]+d[j,1])
      asa <- c(asa,asa[take]+d[j,3])
      sex <- c(sex,sex[take]+d[j,2])
      key <- k+(H+1)*(age+radix[1]*asa)
      if(anyDuplicated(key)) {
        # For equal k, age and ASA, only the smallest sex cost matters.
        # Every continuation adds the same costs to competing states.
        ord <- order(sex)
        ix <- ord[!duplicated(key[ord])]
        k <- k[ix]
        age <- age[ix]
        asa <- asa[ix]
        sex <- sex[ix]
      }
    }
    # Delay the final constraint to obtain both minima from one search.
    two <- required-max(k)
    three <- if(limit[2]==0)Inf else required-max(k[sex<limit[2]])
    c(two,three)
  },numeric(2L),USE.NAMES=FALSE)
}
# An internal check on the distribution of the aggregate errors, without accessing any records.
compare_rows <- function(result,reference) {
  need(nrow(result)==nrow(reference) && !anyDuplicated(key(result)) && setequal(key(result),key(reference)),"Mismatched result keys")
  result <- result[match(key(reference),key(result)),names(reference),drop=FALSE]
  fields <- setdiff(names(reference),c("Cohort","Mechanism","Rule"))
  delta <- abs(as.matrix(result[fields])-as.matrix(reference[fields]))
  need(all(is.finite(delta)),"Non-finite comparison")
  list(maximum=max(delta),byField=apply(delta,2,max),field=names(which.max(apply(delta,2,max))))
}
aggregate_cells <- function(d) {
  need(nrow(d)==176L && !anyDuplicated(key(d)),"Expected 176 rows")
  res <- list()
  for(co in c("CL01","CL02")){
    cell <- function(tag) {
      f <- d[d$Cohort==co & d$Rule==tag,,drop=FALSE]
      need(nrow(f)==8L && setequal(f$Mechanism,masks$Mechanism),"Incomplete mechanism grid")
      f[match(masks$Mechanism,f$Mechanism),,drop=FALSE]
    }
    for(tag in rules){
      x <- cell(tag); est <- colMeans(x[metrics])
      for(ref in c("Random","Gate_Full0")){
        diff <- colMeans(x[metrics]-cell(ref)[metrics])
        names(diff) <- paste("D",ref,metrics,sep="_")
        se <- sqrt(colSums(x[paste("SE",ref,metrics,sep="_")]^2))/8
        est <- c(est,diff,se)
      }
      res[[length(res)+1L]] <- data.frame(Cohort=co,Rule=tag,as.list(est),check.names=FALSE)
    }
  }
  do.call(rbind,res)
}
# Five hypothetical reviews in CL03. Verify every subset and all 32 assignments.
# There is no claim of clinical adjudication or complete follow-up.
window_replay <- function(x){
  req <- c("AL_GradeABC","AL_subtype","AL_duration","Early_delay_AL","age","sex_coding","ASA","DM")
  need(all(req %in% names(x)) && !anyDuplicated(names(x)) && nrow(x)==2035,"Check CL03 columns")
  x <- lapply(x[req],function(s) trimws(as.character(s)))
  # Check the source codes as recorded. Do not reinterpret atypical source codes.
  need(all(x$AL_GradeABC %in% c("A","B","C","",NA_character_)) &&
       all(x$AL_subtype %in% c("0","1","2")) && all(x$sex_coding %in% c("1","2")) &&
       all(x$ASA %in% c("11","2","3")) && all(x$DM %in% c("1","99")) &&
       all(is.finite(as.numeric(x$age))),"Unexpected source coding in CL03")
  X <- cbind(as.numeric(x$age)>=70,x$sex_coding=="1",x$ASA=="3",x$DM=="1")*1L
  n1 <- colSums(X); n0 <- nrow(X)-n1
  pos <- x$AL_GradeABC %in% c("B","C")
  day <- as.numeric(x$AL_duration)
  need(all(x$Early_delay_AL[pos] %in% c("1","2")),"Missing or invalid CL03 timing code")
  need(all((day[pos]<=30)==(x$Early_delay_AL[pos]=="1")),"CL03 timing codes disagree")
  base <- pos & x$AL_subtype %in% c("1","2")
  unk <- pos & x$AL_subtype=="0"
  need(all(n1>0 & n0>0) && sum(base)==133 && sum(unk)==22 && all(is.finite(day[pos])),"Check CL03 counts")
  patterns <- as.matrix(expand.grid(rep(list(0:1),5L)))
  out <- list()
  for(w in c("CL03","Bridge","Day30")){
    event <- if(w=="Day30") base & day<=30 else base
    pool <- if(w=="CL03") unk else unk & day<=30
    Z <- X[pool,,drop=FALSE]; H <- nrow(Z)
    # Integer risk difference numerators scaled by 100/(N1*N0).
    cmat <- sweep(Z,2,n0,"*")-sweep(1-Z,2,n1,"*")
    start <- colSums(X[event,,drop=FALSE])*n0 - (sum(event)-colSums(X[event,,drop=FALSE]))*n1
    delta <- 100/(n1*n0)
    allpos <- (start+colSums(cmat))*delta
    c3 <- cmat[,1:3]; gains <- sweep(abs(c3),2,colSums(abs(c3)),"/")
    opt <- cumsum(sort(rowMeans(gains),decreasing=TRUE))
    picked <- integer(); s <- numeric(3)
    for(k in 1:5){
      valid <- setdiff(seq_len(H),picked)
      t <- sweep(gains[valid,,drop=FALSE],2,s,"+")
      ok <- which(rowMeans(t)>=(.95-1e-11)*opt[k])
      best <- ok[order(-round(apply(t[ok,,drop=FALSE],1,min),12),-round(rowMeans(t)[ok],12),valid[ok])[1]]
      picked <- c(picked,valid[best]);s <- t[best,]
    }
    # Evaluate the chosen subset and all uniformly weighted subsets.
    idx <- rbind(sort(picked),t(utils::combn(H,5L)))
    joint <- matrix(TRUE,nrow(idx),32)
    resolved <- neg <- numeric(3)
    for(j in 1:3){
      sel <- matrix(c3[idx,j],nrow(idx),5)
      fixed <- sel%*%t(patterns)+start[j]
      lower <- fixed + sum(pmin(c3[,j],0))-rowSums(pmin(sel,0))
      upper <- fixed + sum(pmax(c3[,j],0))-rowSums(pmax(sel,0))
      pass <- (lower>0|upper<0)
      resolved[j] <- sum(pass[1,]); neg[j] <- sum(upper[1,]<0)
      joint <- joint & pass
    }
    jointN <- rowSums(joint)
    out[[w]] <- data.frame(Window=w,Base=sum(event),Conflicts=H,Subsets=nrow(idx)-1L,Patterns=32L,
        Age=resolved[1],Sex=resolved[2],ASA=resolved[3],NegativeASA=neg[3],
        GreedyJoint=jointN[1]/32,RandomJoint=mean(jointN[-1])/32,BestJoint=max(jointN[-1])/32,
        ASA_Base=start[3]*delta[3],ASA_All=allpos[3],DM_Base=start[4]*delta[4],DM_All=allpos[4])
  }
  a <- do.call(rbind,out);rownames(a) <- NULL
  need(identical(as.character(a$Window),c("CL03","Bridge","Day30")) &&
       all(a$Base==c(sum(base),sum(base),sum(base & day<=30))) &&
       all(a$Conflicts==c(sum(unk),rep(sum(unk & day<=30),2))) &&
       all(a$Subsets==choose(a$Conflicts,5)) && all(a$Patterns==32) &&
       all(a$GreedyJoint==c(0,0,19/32)) && all(a$BestJoint==a$GreedyJoint) &&
       all(is.finite(as.matrix(a[,-1]))),"Window reconstruction failed")
  a
}
# Mirror the original source sheets. This import option requires a preinstalled readxl.
read_input <- function(path,ci,excel=FALSE){
  need(file.exists(path) && !dir.exists(path),"Missing explicitly selected source")
  need(isTRUE(excel),"Only original workbooks are supported.")
  need(requireNamespace("readxl",quietly=TRUE),"Workbook mode requires an existing readxl installation.")
  hash <- c("ea40468ce285c841cd10a09835cc8450","2fc57f51239bface256ebe60d6bd4b6e","8bbffae98da41e92e11624dca6aacd9c")[ci]
  need(unname(tools::md5sum(path))==hash,"Workbook version mismatch.")
  sh <- c("Sheet1","DB_Journal_submission","Sheet1")[ci]
  d <- readxl::read_excel(path,sheet=sh,col_names=FALSE,col_types="text",trim_ws=TRUE,.name_repair="minimal")
  nm <- unname(vapply(d,function(q)q[1L],character(1)))
  cols <- which(!is.na(nm) & nzchar(nm))
  need(!anyDuplicated(nm[cols]),"Duplicate column")
  y <- as.data.frame(d[-1L,cols,drop=FALSE],stringsAsFactors=FALSE)
  names(y) <- nm[cols]
  y <- y[rowSums(!is.na(y))>0,,drop=FALSE]
  need(nrow(y)==c(2389,2122,2035)[ci],"Workbook row count mismatch")
  y
}
moment_check <- function(mom,model){
  need(identical(model$Term,mom$Term) && all(mom$TrainingRows==144000) && all(mom$Lambda==.01),"Invalid training metadata")
  gram <- as.matrix(mom[paste0("Z_",model$Term)])
  coef <- drop(solve(gram+diag(mom$Lambda),mom$Zy))
  err <- max(abs(c(coef-model$Beta,mom$Intercept-model$Intercept,mom$Center-model$Center,mom$Scale-model$Scale)))
  need(err<1e-9,"Training moments do not reproduce coefficients")
  err
}
# 三个相邻时限均在冻结分析完成后设定为局部敏感性分析，不能用来选择窗口。
window_stress <- function(dat){
 f <- function(x)trimws(as.character(x))
 day <- as.numeric(f(dat$AL_duration))
 grade <- f(dat$AL_GradeABC)%in%c("B","C")
 subtype <- f(dat$AL_subtype)
 X <- cbind(as.numeric(f(dat$age))>=70,f(dat$sex_coding)=="1",f(dat$ASA)=="3")*1L
 n1 <- colSums(X); n0 <- nrow(X)-n1
 M <- which(grade & subtype=="0" & day<=30)
 need(length(M)>=5 && !anyNA(X) && all(n1>0 & n0>0),"Invalid unresolved pool")
 # Freeze one path before evaluating any cutoff. The selector only sees the
 # source-ordered unresolved covariates and the two full group denominators.
 choose_five <- function(Z,n1,n0){
   width <- abs(sweep(Z,2,n0,"*")-sweep(1-Z,2,n1,"*"))
   g <- sweep(width,2,colSums(width),"/")
   top <- cumsum(sort(rowMeans(g),decreasing=TRUE))
   picked <- integer()
   current <- numeric(3)
   for(j in seq_len(5L)){
     left <- setdiff(seq_len(nrow(Z)),picked)
     trial <- sweep(g[left,,drop=FALSE],2,current,"+")
     avg <- rowMeans(trial)
     weak <- pmin(trial[,1],trial[,2],trial[,3])
     ok <- which(avg >= (.95-1e-11)*top[j])
     stopifnot(length(ok)>0L)
     u <- ok[order(-round(weak[ok],12),-round(avg[ok],12),left[ok])[1L]]
     picked <- c(picked,left[u])
     current <- trial[u,]
   }
   picked
 }
 environment(choose_five) <- baseenv()
 Z <- X[M,,drop=FALSE]; H <- length(M)
 chosen <- sort(choose_five(Z,n1,n0))
 need(length(chosen)==5L && !anyDuplicated(chosen) && all(chosen %in% seq_len(H)),
      "Invalid Greedy95 set")
 C <- sweep(Z,2,n0,"*")-sweep(1-Z,2,n1,"*")
 yy <- as.matrix(expand.grid(rep(list(0:1),5L)))
 selected <- yy %*% C[chosen,,drop=FALSE]
 remaining <- C[-chosen,,drop=FALSE]
 lo <- colSums(pmin(remaining,0))
 hi <- colSums(pmax(remaining,0))
 do.call(rbind,lapply(29:31,function(d){
    need(identical(which(grade&subtype=="0"&day<=d),M),"冲突记录集合变化")
    b <- grade&subtype!="0"&day<=d
    e <- colSums(X[b,]); k <- sum(b)
    start <- e*n0-(k-e)*n1
    need(start[2]+sum(pmin(0,C[,2]))>0,"性别符号可变")
    # Score the frozen set directly, allowing all assignments of the remainder.
    low_fixed <- sweep(selected,2,start+lo,"+")
    high_fixed <- sweep(selected,2,start+hi,"+")
    joint_fixed <- rowSums(low_fixed>0 | high_fixed<0)==3L
    fixed_hits <- as.numeric(sum(joint_fixed))
    neg_hits <- sum(joint_fixed & high_fixed[,1]<0)
    # Separately enumerate all sets for the random comparator and the oracle.
    ii <- t(combn(H,5))
    yes <- ageNegative <- matrix(TRUE,nrow(ii),nrow(yy))
    for(j in 1:3){
      z <- matrix(C[ii,j],nrow(ii),5L)
      part <- start[j]+z%*%t(yy)
      lower <- part+sum(pmin(0,C[,j]))-rowSums(pmin(z,0))
      upper <- part+sum(pmax(0,C[,j]))-rowSums(pmax(z,0))
      yes <- yes&(lower>0 | upper<0)
      if(j==1)ageNegative <- upper<0
    }
    eq <- rowSums(yes)
    best <- eq==max(eq)
    pos <- which(rowSums(sweep(ii,2,chosen,"=="))==5L)
    need(length(pos)==1L && all(yes[pos,]==joint_fixed) &&
         all(ageNegative[pos,]==(high_fixed[,1]<0)),
         sprintf("Greedy95 assignment check failed at day %d",d))
    need(fixed_hits==max(eq),sprintf("Greedy95 did not attain the best count at day %d",d))
    need(any(best) && !any(yes&!ageNegative),"Check adjacent-window sign bounds")
    # 每次核查可使某个指定方向的最坏边界至多移动一个绝对系数，最乐观情形可取等。
    L <- start[1]+sum(pmin(C[,1],0)); U <- start[1]+sum(pmax(C[,1],0))
    gain <- c(0,cumsum(sort(abs(C[,1]),decreasing=TRUE)))
    data.frame(Days=d,Events=k,Conflicts=H,AgeHighEvents=e[1],AgeLowEvents=k-e[1],
      InitialAgeLower=L,InitialAgeUpper=U,MinPositive=which(L+gain>0)[1]-1L,
      MinNegative=which(U-gain<0)[1]-1L,Choices=nrow(ii),BestChoices=sum(best),
      FixedHits=fixed_hits,AllNegative=neg_hits,
      RandomHits=sum(eq),RandomTotal=length(yes),RandomPct=100*mean(yes))
 }))
}
model <- utils::read.csv(text=paste(c(
  "Term,Center,Scale,Beta,Intercept",
  "P,0.25833333333333336,0.15920866259667266,-0.014199521561865181,0.024441320590350223",
  "Leverage,6.1388888888888875,6.3321978069854516,-0.014999634468869778,0.024441320590350223",
  "InvHighN,0.0042833333333333343,0.0042517355475292489,-0.042748753687709848,0.024441320590350223",
  "HiddenShare,0.3396174768518519,0.22898920702883743,0.010748452021021314,0.024441320590350223",
  "Gap,0.017635206849589254,0.030495412866037745,-0.023004293042194954,0.024441320590350223",
  "LogRatio,0.39488414023125901,0.8886190856146593,-0.011547727052037639,0.024441320590350223",
  "EmptyHigh,0.019215277777777779,0.13728139624130725,0.0026092275111744257,0.024441320590350223",
  "BestMean,0.28625822113929428,0.054531644611078012,-0.0067716748455624092,0.024441320590350223",
  "Width,7.0574890372632968,2.2298687452674191,0.0016866412804368714,0.024441320590350223",
  "HighEventsVisible,2.766375,2.2687116002295542,-0.016070025357747982,0.024441320590350223",
  "HighRate,0.012126000049216785,0.017347648371218733,0.00025224137546781466,0.024441320590350223",
  "LowRate,0.067417209050265187,0.028022929991010536,0.014023365757504305,0.024441320590350223",
  "OverallRate,0.049363015463917484,0.015801199627950138,0.00031880687530810918,0.024441320590350223",
  "SmoothRatio,0.28704193274870721,0.43588889951392201,0.002925987042587474,0.024441320590350223",
  "HighRateByLeverage,0.1417157151910349,0.32414689167814914,-0.0044618744786501033,0.024441320590350223",
  "LowRateByLeverage,0.33787216068486153,0.33414438048794781,0.023541786677752512,0.024441320590350223",
  "HighRateByGap,0.00025576586538677475,0.00090912493713474825,-0.027054343549238351,0.024441320590350223",
  "LowRateByGap,0.0010990509968254267,0.0019814431581531089,0.0059987563458716153,0.024441320590350223",
  "HighRateByShare,0.0024612265295263554,0.002753447502731455,0.018264496887260846,0.024441320590350223",
  "LowRateByShare,0.025618256372615372,0.023894743149305633,-0.025813811241042168,0.024441320590350223"
),collapse="\n"),stringsAsFactors=FALSE,check.names=FALSE)
masks <- utils::read.csv(text=paste(c(
  "Mechanism,Age,ASA,Event",
  "Random,1,1,1",
  "Clinical,2,3,1",
  "Event,1,1,6",
  "Weak,1.4142135623730951,1.7320508075688772,2.4494897427831779",
  "Reference,2,3,6",
  "Strong,3,5,10",
  "ReverseClinical,0.5,0.33333333333333331,6",
  "ReverseEvent,2,3,0.16666666666666666"
),collapse="\n"),stringsAsFactors=FALSE,check.names=FALSE)
mom <- utils::read.csv(text=paste(c(
  "Term,TrainingRows,Lambda,Intercept,Center,Scale,Zy,Z_P,Z_Leverage,Z_InvHighN,Z_HiddenShare,Z_Gap,Z_LogRatio,Z_EmptyHigh,Z_BestMean,Z_Width,Z_HighEventsVisible,Z_HighRate,Z_LowRate,Z_OverallRate,Z_SmoothRatio,Z_HighRateByLeverage,Z_LowRateByLeverage,Z_HighRateByGap,Z_LowRateByGap,Z_HighRateByShare,Z_LowRateByShare",
  "P,144000,0.01,0.024441320590350223,0.25833333333333336,0.15920866259667266,0.023915846086833257,0.99999305555542883,-0.83739593689053149,-0.74829066707569047,0.74062684187752781,-0.21124103940319286,-0.062428509695224524,-0.16649351408562335,-0.81193435405930003,-0.39011269013613503,0.023712528192683349,-0.51315822858326576,0.56179100300812601,0.018389115957221258,-0.56452514629769213,-0.50766673023335573,-0.74793155755251572,-0.26173789634521238,-0.076466457366028528,-0.12910398089495792,0.73147903152912253",
  "Leverage,144000,0.01,0.024441320590350223,6.1388888888888875,6.3321978069854516,-0.034908922835179046,-0.83739593689053149,0.9999930555545179,0.89358622086611583,-0.65815164418894401,0.19914445963719879,0.062642418421066201,0.21657150267148481,0.83249864376466298,0.37951774066653254,-0.021552244943444526,0.61243804550317305,-0.42826707697030014,-0.017673340044105857,0.67269985638119523,0.69007293269135173,0.89270844200378452,0.32011569170965681,0.076032977093326792,0.12282391491981631,-0.57825517260765569",
  "InvHighN,144000,0.01,0.024441320590350223,0.0042833333333333343,0.0042517355475292489,-0.040466687752211801,-0.74829066707569047,0.89358622086611583,0.99999305555614648,-0.58608410495081875,0.18421403459552477,0.066861801242182828,0.23383376013707813,0.73287009862077002,0.34612597972542852,-0.032621247946695346,0.66706895473395766,-0.40514888126296461,-0.038852589513036176,0.71319744930680673,0.71786060781143757,0.77769772618640054,0.34323789541342653,0.067986815615968837,0.20812241483619653,-0.5211067371145881",
  "HiddenShare,144000,0.01,0.024441320590350223,0.3396174768518519,0.22898920702883743,0.00017634522815292172,0.74062684187752781,-0.65815164418894401,-0.58608410495081875,0.99999305555525941,0.40194543796543092,0.56415921457808382,-0.20759170572688462,-0.61482249258526456,0.037077591089783125,-0.021039957240894563,-0.4171193481801071,0.42421938266233084,0.040140800643042998,-0.4561507133325528,-0.41600515178012798,-0.58776722069267673,-0.019617352279305372,0.53044020496322286,0.14133228359930802,0.85944462453755555",
  "Gap,144000,0.01,0.024441320590350223,0.017635206849589254,0.030495412866037745,-0.04246351594722797,-0.21124103940319286,0.19914445963719879,0.18421403459552477,0.40194543796543092,0.99999305555564466,0.92953974255608851,-0.22910316517837281,0.32177730590311759,0.88432906487045482,-0.080771758424048143,0.079242851148990351,-0.10515855200845671,0.01282070722058914,0.098721785559404973,0.092439227722172876,0.17100157001627717,0.57723291505471119,0.89666501128154708,0.4689239746748412,0.2225254142983103",
  "LogRatio,144000,0.01,0.024441320590350223,0.39488414023125901,0.8886190856146593,-0.037616127942040258,-0.062428509695224524,0.062642418421066201,0.066861801242182828,0.56415921457808382,0.92953974255608851,0.99999305555548701,-0.35477740419486253,0.2177751185133448,0.70715231325980388,-0.06732467488697734,0.013274763019395843,-0.014659136370936915,0.032134654111076168,0.018294594904052143,0.02329189115173139,0.055884289002163516,0.44535627992337756,0.89838249496400746,0.42759911034212228,0.3804059019510076",
  "EmptyHigh,144000,0.01,0.024441320590350223,0.019215277777777779,0.13728139624130725,0.0078950888294093136,-0.16649351408562335,0.21657150267148481,0.23383376013707813,-0.20759170572688462,-0.22910316517837281,-0.35477740419486253,0.99999305555644846,-0.11677431260187526,-0.24038061378299841,0.008750244951629434,0.16830292035144889,-0.089416801967947657,-0.012507914016866713,0.18330926533770589,0.18631976397121963,0.18584455980984257,-0.20145767996555516,-0.19070360696115185,-0.12511511128083452,-0.15006595640134865",
  "BestMean,144000,0.01,0.024441320590350223,0.28625822113929428,0.054531644611078012,-0.036018571533848749,-0.81193435405930003,0.83249864376466298,0.73287009862077002,-0.61482249258526456,0.32177730590311759,0.2177751185133448,-0.11677431260187526,0.99999305555558671,0.53806972013150711,-0.027231761060703668,0.49500599166436837,-0.4156752552652509,-0.0022492898260542977,0.54271618115700226,0.52221902128983189,0.75045744720989171,0.43801854350366998,0.16827103428313331,0.19731081634067762,-0.5659864460169215",
  "Width,144000,0.01,0.024441320590350223,7.0574890372632968,2.2298687452674191,-0.043516625936657352,-0.39011269013613503,0.37951774066653254,0.34612597972542852,0.037077591089783125,0.88432906487045482,0.70715231325980388,-0.24038061378299841,0.53806972013150711,0.99999305555571238,-0.08043533769717881,0.18394971456687828,-0.21360599250834064,-0.013588592648095371,0.21661068799454569,0.20187528909321989,0.32874390888256805,0.67910948278642791,0.67588138502363881,0.44763046210017721,-0.094617107152237909",
  "HighEventsVisible,144000,0.01,0.024441320590350223,2.766375,2.2687116002295542,-0.0063951623046196561,0.023712528192683349,-0.021552244943444526,-0.032621247946695346,-0.021039957240894563,-0.080771758424048143,-0.06732467488697734,0.008750244951629434,-0.027231761060703668,-0.08043533769717881,0.99999305555496276,0.51194636800176507,-0.032198047104543888,0.025189415276943822,0.40188242796026497,0.31697632857941904,-0.034145083327756384,0.16163409901838588,-0.068100254071668448,0.62809956967782932,-0.024773491146521671",
  "HighRate,144000,0.01,0.024441320590350223,0.012126000049216785,0.017347648371218733,-0.033358955742389229,-0.51315822858326576,0.61243804550317305,0.66706895473395766,-0.4171193481801071,0.079242851148990351,0.013274763019395843,0.16830292035144889,0.49500599166436837,0.18394971456687828,0.51194636800176507,0.99999305555580997,-0.2945905995762379,-0.0048370548104078662,0.94673951256899025,0.95188758101475834,0.52075286280005273,0.46131189588763605,0.012123506978960667,0.56501924935750725,-0.36917764694283789",
  "LowRate,144000,0.01,0.024441320590350223,0.067417209050265187,0.028022929991010536,0.019081822265887626,0.56179100300812601,-0.42826707697030014,-0.40514888126296461,0.42421938266233084,-0.10515855200845671,-0.014659136370936915,-0.089416801967947657,-0.4156752552652509,-0.21360599250834064,-0.032198047104543888,-0.2945905995762379,0.99999305555556706,0.80615893727845234,-0.42513706626833253,-0.26844518657041583,-0.15492167325585426,-0.13735104246993524,0.11843275182094547,-0.10773346674844528,0.76249089478068588",
  "OverallRate,144000,0.01,0.024441320590350223,0.049363015463917484,0.015801199627950138,0.010962061682018527,0.018389115957221258,-0.017673340044105857,-0.038852589513036176,0.040140800643042998,0.01282070722058914,0.032134654111076168,-0.012507914016866713,-0.0022492898260542977,-0.013588592648095371,0.025189415276943822,-0.0048370548104078662,0.80615893727845234,0.9999930555553187,-0.17724175964228259,-0.0052209012899239087,0.3194456220514692,0.0085297744237931052,0.21332836029008079,0.019939013466976199,0.39076334400901247",
  "SmoothRatio,144000,0.01,0.024441320590350223,0.28704193274870721,0.43588889951392201,-0.037291870695210942,-0.56452514629769213,0.67269985638119523,0.71319744930680673,-0.4561507133325528,0.098721785559404973,0.018294594904052143,0.18330926533770589,0.54271618115700226,0.21661068799454569,0.40188242796026497,0.94673951256899025,-0.42513706626833253,-0.17724175964228259,0.99999305555560491,0.92584214861756764,0.46852297124219222,0.43533333450436007,-0.011271578740147658,0.47449757486690963,-0.42806064466184235",
  "HighRateByLeverage,144000,0.01,0.024441320590350223,0.1417157151910349,0.32414689167814914,-0.035529844686136389,-0.50766673023335573,0.69007293269135173,0.71786060781143757,-0.41600515178012798,0.092439227722172876,0.02329189115173139,0.18631976397121963,0.52221902128983189,0.20187528909321989,0.31697632857941904,0.95188758101475834,-0.26844518657041583,-0.0052209012899239087,0.92584214861756764,0.99999305555566709,0.59458034299200446,0.45616751081968887,0.023570630023536744,0.4078646053910101,-0.35046694743825202",
  "LowRateByLeverage,144000,0.01,0.024441320590350223,0.33787216068486153,0.33414438048794781,-0.023194713159110938,-0.74793155755251572,0.89270844200378452,0.77769772618640054,-0.58776722069267673,0.17100157001627717,0.055884289002163516,0.18584455980984257,0.75045744720989171,0.32874390888256805,-0.034145083327756384,0.52075286280005273,-0.15492167325585426,0.3194456220514692,0.46852297124219222,0.59458034299200446,0.99999305555557816,0.27808224985063928,0.13523794579775292,0.09175657799664734,-0.45293192354293643",
  "HighRateByGap,144000,0.01,0.024441320590350223,0.00025576586538677475,0.00090912493713474825,-0.044555374240033092,-0.26173789634521238,0.32011569170965681,0.34323789541342653,-0.019617352279305372,0.57723291505471119,0.44535627992337756,-0.20145767996555516,0.43801854350366998,0.67910948278642791,0.16163409901838588,0.46131189588763605,-0.13735104246993524,0.0085297744237931052,0.43533333450436007,0.45616751081968887,0.27808224985063928,0.99999305555545748,0.4327324351740261,0.74056908520735576,-0.077626607086149685",
  "LowRateByGap,144000,0.01,0.024441320590350223,0.0010990509968254267,0.0019814431581531089,-0.033312263381680703,-0.076466457366028528,0.076032977093326792,0.067986815615968837,0.53044020496322286,0.89666501128154708,0.89838249496400746,-0.19070360696115185,0.16827103428313331,0.67588138502363881,-0.068100254071668448,0.012123506978960667,0.11843275182094547,0.21332836029008079,-0.011271578740147658,0.023570630023536744,0.13523794579775292,0.4327324351740261,0.99999305555560614,0.39608408414699536,0.46531964097398387",
  "HighRateByShare,144000,0.01,0.024441320590350223,0.0024612265295263554,0.002753447502731455,-0.034029800632585865,-0.12910398089495792,0.12282391491981631,0.20812241483619653,0.14133228359930802,0.4689239746748412,0.42759911034212228,-0.12511511128083452,0.19731081634067762,0.44763046210017721,0.62809956967782932,0.56501924935750725,-0.10773346674844528,0.019939013466976199,0.47449757486690963,0.4078646053910101,0.09175657799664734,0.74056908520735576,0.39608408414699536,0.99999305555552953,0.04148018366777894",
  "LowRateByShare,144000,0.01,0.024441320590350223,0.025618256372615372,0.023894743149305633,0.0039189873181782768,0.73147903152912253,-0.57825517260765569,-0.5211067371145881,0.85944462453755555,0.2225254142983103,0.3804059019510076,-0.15006595640134865,-0.5659864460169215,-0.094617107152237909,-0.024773491146521671,-0.36917764694283789,0.76249089478068588,0.39076334400901247,-0.42806064466184235,-0.35046694743825202,-0.45293192354293643,-0.077626607086149685,0.46531964097398387,0.04148018366777894,0.99999305555554907"
),collapse="\n"),stringsAsFactors=FALSE,check.names=FALSE)
target <- utils::read.csv(text=paste(c(
  "Cohort,Mechanism,Rule,H,K,Replicates,Ridge,Mean,Worst,Joint,AgeAE,SexAE,ASAAE,AgeWrong,SexWrong,ASAWrong,AnyWrong,SE_Random_Ridge,SE_Random_Mean,SE_Random_Worst,SE_Random_Joint,SE_Random_AgeAE,SE_Random_SexAE,SE_Random_ASAAE,SE_Random_AgeWrong,SE_Random_SexWrong,SE_Random_ASAWrong,SE_Random_AnyWrong,SE_Gate_Full0_Ridge,SE_Gate_Full0_Mean,SE_Gate_Full0_Worst,SE_Gate_Full0_Joint,SE_Gate_Full0_AgeAE,SE_Gate_Full0_SexAE,SE_Gate_Full0_ASAAE,SE_Gate_Full0_AgeWrong,SE_Gate_Full0_SexWrong,SE_Gate_Full0_ASAWrong,SE_Gate_Full0_AnyWrong",
  "CL01,Random,Random,71,15,1000,0.11170002797386111,0.21126742292403086,0.20506917610262457,0.034000000000000002,0.11558674729258736,0.10789711745074627,0.11161621917824967,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0",
  "CL01,Random,StaticWidth,71,15,1000,0.11681393830730873,0.23638543143655813,0.20964210645379114,0.41899999999999998,0.11942520459045426,0.11130835335021882,0.11970825698125309,0,0,0,0,0.0013112367062733973,0.00014476398014621713,0.00020103451078547338,0.015589035185604594,0.0022819062739080805,0.0021301774885056123,0.0021578799102583679,0,0,0,0,0.0013112367062733973,0.00014476398014621713,0.00020103451078547338,0.015589035185604594,0.0022819062739080805,0.0021301774885056123,0.0021578799102583679,0,0,0,0",
  "CL01,Random,Greedy95,71,15,1000,0.11143534481621459,0.22681641392542054,0.21899591860814846,0.032000000000000001,0.11168395766027635,0.10867770254713699,0.11394437424123041,0,0,0,0,0.0013713248969668336,0.00013981520449385021,0.00019174866513292871,0.0072144333144085583,0.0023682131002559599,0.0022758405457399969,0.0023501413310109613,0,0,0,0,0.0013713248969668336,0.00013981520449385021,0.00019174866513292871,0.0072144333144085583,0.0023682131002559599,0.0022758405457399969,0.0023501413310109613,0,0,0,0",
  "CL01,Random,P10,71,15,1000,0.11170002797386111,0.21126742292403086,0.20506917610262457,0.034000000000000002,0.11558674729258736,0.10789711745074627,0.11161621917824967,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0",
  "CL01,Random,Gate_Full0,71,15,1000,0.11170002797386111,0.21126742292403086,0.20506917610262457,0.034000000000000002,0.11558674729258736,0.10789711745074627,0.11161621917824967,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0",
  "CL01,Random,P10_VisibleStructure,71,15,1000,0.11170002797386111,0.21126742292403086,0.20506917610262457,0.034000000000000002,0.11558674729258736,0.10789711745074627,0.11161621917824967,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0",
  "CL01,Random,ASA_Balanced,71,15,1000,0.11193840340031641,0.21113991153730047,0.20492695742895231,0.034000000000000002,0.115939327514201,0.10854947884737076,0.11132640383937747,0,0,0,0,0.00056791734018125722,6.8777877571555323e-05,0.00012390892973293885,0.0044743737014268283,0.00094691927423965535,0.00090563527244220292,0.00099204356293641229,0,0,0,0,0.00056791734018125722,6.8777877571555323e-05,0.00012390892973293885,0.0044743737014268283,0.00094691927423965535,0.00090563527244220292,0.00099204356293641229,0,0,0,0",
  "CL01,Random,AOptimal_RD,71,15,1000,0.11212031114535498,0.21100560690821357,0.20486676244410962,0.021000000000000001,0.11648403890195161,0.10854350895398698,0.11133338558012633,0,0,0,0,0.0005509659593848585,6.4910220896600694e-05,0.00011389671689670386,0.0043416413773882624,0.00090669568383110503,0.00083397947484607771,0.00091723892641196333,0,0,0,0,0.0005509659593848585,6.4910220896600694e-05,0.00011389671689670386,0.0043416413773882624,0.00090669568383110503,0.00083397947484607771,0.00091723892641196333,0,0,0,0",
  "CL01,Random,Maximin_RD,71,15,1000,0.11215655996108131,0.21107221924166078,0.20502612463627154,0.021999999999999999,0.11699268781069318,0.10833541272223397,0.11114157935031678,0,0,0,0,0.00056120164901214068,6.3797562544067195e-05,0.00011295266583756831,0.0042277504507567468,0.00091967999418658588,0.00083764642021890562,0.00093236141932626668,0,0,0,0,0.00056120164901214068,6.3797562544067195e-05,0.00011295266583756831,0.0042277504507567468,0.00091967999418658588,0.00083764642021890562,0.00093236141932626668,0,0,0,0",
  "CL01,Random,Uncertainty,71,15,1000,0.10928577987702549,0.19505781658520066,0.17794724260394063,0.001,0.11570233086831483,0.10777921700448674,0.10437579175827488,0,0,0,0,0.0015108651048833155,0.0001603982221828137,0.00022213135230729852,0.0056518088204523462,0.0023178308218523664,0.0023498956636213817,0.0026174586286880374,0,0,0,0,0.0015108651048833155,0.0001603982221828137,0.00022213135230729852,0.0056518088204523462,0.0023178308218523664,0.0023498956636213817,0.0026174586286880374,0,0,0,0",
  "CL01,Random,ExpectedVariance_RD,71,15,1000,0.10633160671507,0.20452922536194196,0.18321826397916999,0.0089999999999999993,0.10857346293884546,0.1067160542604134,0.10370530294595114,0,0,0,0,0.0014589188089764637,0.00019591769241171216,0.00021531341967473758,0.0061978555495762738,0.0023930257753135204,0.0022300980364854551,0.0025439920231686624,0,0,0,0,0.0014589188089764637,0.00019591769241171216,0.00021531341967473758,0.0061978555495762738,0.0023930257753135204,0.0022300980364854551,0.0025439920231686624,0,0,0,0",
  "CL01,Clinical,Random,71,15,1000,0.12080098072388726,0.21150067395911426,0.20586157243461886,0.93700000000000006,0.11440898413531234,0.11960401192820923,0.1283899461081402,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0",
  "CL01,Clinical,StaticWidth,71,15,1000,0.12183612764367972,0.23444218188672034,0.20825412188341175,1,0.10894877370703851,0.12541110536631772,0.13114850385768295,0,0,0,0,0.0015845386888512132,0.00014136212571974217,0.00018456647054218206,0.007687007876286461,0.0025820920781903555,0.0024690688638683129,0.0025612983070724157,0,0,0,0,0.0015845386888512132,0.00014136212571974217,0.00018456647054218206,0.007687007876286461,0.0025820920781903555,0.0024690688638683129,0.0025612983070724157,0,0,0,0",
  "CL01,Clinical,Greedy95,71,15,1000,0.11986180698366397,0.22940776066790422,0.21538194296501514,0.99399999999999999,0.10882437475635252,0.12276980068337406,0.12799124551126531,0,0,0,0,0.0015624916959170547,0.00013690856654752795,0.00015811342492514741,0.0081127564253351547,0.0025137072323842217,0.0024018740951449289,0.0025467058945796207,0,0,0,0,0.0015624916959170547,0.00013690856654752795,0.00015811342492514741,0.0081127564253351547,0.0025137072323842217,0.0024018740951449289,0.0025467058945796207,0,0,0,0",
  "CL01,Clinical,P10,71,15,1000,0.12080098072388726,0.21150067395911426,0.20586157243461886,0.93700000000000006,0.11440898413531234,0.11960401192820923,0.1283899461081402,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0",
  "CL01,Clinical,Gate_Full0,71,15,1000,0.12080098072388726,0.21150067395911426,0.20586157243461886,0.93700000000000006,0.11440898413531234,0.11960401192820923,0.1283899461081402,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0",
  "CL01,Clinical,P10_VisibleStructure,71,15,1000,0.12080098072388726,0.21150067395911426,0.20586157243461886,0.93700000000000006,0.11440898413531234,0.11960401192820923,0.1283899461081402,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0",
  "CL01,Clinical,ASA_Balanced,71,15,1000,0.12300071747313059,0.21199492326004651,0.20514083077692377,0.96399999999999997,0.1155041585087609,0.12170423091864356,0.13179376299198728,0,0,0,0,0.00093326238412167958,9.5503606617834114e-05,0.00013940577743033593,0.0063491189397672579,0.0013733018109152271,0.0015165220367593158,0.0016152362267474749,0,0,0,0,0.00093326238412167958,9.5503606617834114e-05,0.00013940577743033593,0.0063491189397672579,0.0013733018109152271,0.0015165220367593158,0.0016152362267474749,0,0,0,0",
  "CL01,Clinical,AOptimal_RD,71,15,1000,0.12000192424782585,0.21146398204193165,0.20607078611542742,0.93500000000000005,0.11391211707415237,0.11868838948433116,0.12740526618499404,0,0,0,0,0.00057416568120918104,5.4856547491578899e-05,9.9441845580008721e-05,0.0046923360938894839,0.0008359578193036589,0.00087727694280407772,0.00097295652668804829,0,0,0,0,0.00057416568120918104,5.4856547491578899e-05,9.9441845580008721e-05,0.0046923360938894839,0.0008359578193036589,0.00087727694280407772,0.00097295652668804829,0,0,0,0",
  "CL01,Clinical,Maximin_RD,71,15,1000,0.12005729203288155,0.21152148182706215,0.20615642690543812,0.93899999999999995,0.11385692485144047,0.1188681286535357,0.12744682259366849,0,0,0,0,0.00056511317700253764,5.4575072084814204e-05,9.8337284180160283e-05,0.0046923360938894839,0.00083083898251148469,0.0008589034799969203,0.00096476654267793789,0,0,0,0,0.00056511317700253764,5.4575072084814204e-05,9.8337284180160283e-05,0.0046923360938894839,0.00083083898251148469,0.0008589034799969203,0.00096476654267793789,0,0,0,0",
  "CL01,Clinical,Uncertainty,71,15,1000,0.1191480232083505,0.19753878934176763,0.18461225902086628,0.70299999999999996,0.11645826263963477,0.11716120582114427,0.12382460116427245,0,0,0,0,0.0015109444437073829,0.00013014326995912856,0.00018367517467774986,0.013469425578896282,0.0021993568286376233,0.0023791276465981487,0.0024961568619393526,0,0,0,0,0.0015109444437073829,0.00013014326995912856,0.00018367517467774986,0.013469425578896282,0.0021993568286376233,0.0023791276465981487,0.0024961568619393526,0,0,0,0",
  "CL01,Clinical,ExpectedVariance_RD,71,15,1000,0.11818456206144647,0.20847220760735061,0.18481485586099311,0.97599999999999998,0.11142363016787592,0.11884638765666811,0.12428366835979537,0,0,0,0,0.0014155303384730104,0.0001898626742706222,0.00018698483340724684,0.0083395772403970555,0.0022454833123008171,0.0023379061716872801,0.0024613401224763847,0,0,0,0,0.0014155303384730104,0.0001898626742706222,0.00018698483340724684,0.0083395772403970555,0.0022454833123008171,0.0023379061716872801,0.0024613401224763847,0,0,0,0",
  "CL01,Event,Random,71,15,1000,0.29798032091381904,0.21119901503632213,0.20503729412081728,0.02,0.25180885979899847,0.36896078576842017,0.27317131717403853,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0",
  "CL01,Event,StaticWidth,71,15,1000,0.37240159397458222,0.23587146270443074,0.2100730809344267,0.246,0.43022510569640338,0.41166342551059426,0.27531625071674909,0,0,0,0,0.0034293678129444795,0.00014429154661113583,0.00019021981993420808,0.013232501619085452,0.0067450422117629142,0.0051722642224388098,0.0051992077408723652,0,0,0,0,0.0034293678129444795,0.00014429154661113583,0.00019021981993420808,0.013232501619085452,0.0067450422117629142,0.0051722642224388098,0.0051992077408723652,0,0,0,0",
  "CL01,Event,Greedy95,71,15,1000,0.3330000479843529,0.22717063278955066,0.21870304516043965,0.028000000000000001,0.35413666686973971,0.4213260777841687,0.22353739929915029,0,0,0,0,0.0032526667618167707,0.00013179083115144203,0.0001823538870560527,0.0058283762721679155,0.0057613845125297188,0.0052362021677841309,0.0064868590541248281,0,0,0,0,0.0032526667618167707,0.00013179083115144203,0.0001823538870560527,0.0058283762721679155,0.0057613845125297188,0.0052362021677841309,0.0064868590541248281,0,0,0,0",
  "CL01,Event,P10,71,15,1000,0.29798032091381904,0.21119901503632213,0.20503729412081728,0.02,0.25180885979899847,0.36896078576842017,0.27317131717403853,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0",
  "CL01,Event,Gate_Full0,71,15,1000,0.29798032091381904,0.21119901503632213,0.20503729412081728,0.02,0.25180885979899847,0.36896078576842017,0.27317131717403853,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0",
  "CL01,Event,P10_VisibleStructure,71,15,1000,0.29798032091381904,0.21119901503632213,0.20503729412081728,0.02,0.25180885979899847,0.36896078576842017,0.27317131717403853,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0",
  "CL01,Event,ASA_Balanced,71,15,1000,0.30003207508988011,0.21118736137680308,0.20523751925194658,0.024,0.25333687251237258,0.36845981103087955,0.27829954172638821,0,0,0,0,0.0015315322868938812,7.0000204731119001e-05,0.00012767450727599916,0.0024474456051136232,0.0021918729436327901,0.0020409953641474881,0.0027986995514421918,0,0,0,0,0.0015315322868938812,7.0000204731119001e-05,0.00012767450727599916,0.0024474456051136232,0.0021918729436327901,0.0020409953641474881,0.0027986995514421918,0,0,0,0",
  "CL01,Event,AOptimal_RD,71,15,1000,0.29361832209216576,0.21106215547772414,0.20500591828126485,0.021999999999999999,0.24975479904492454,0.3677445936444958,0.26335557358707701,0,0,0,0,0.00139404470753761,6.4502980871286198e-05,0.00011400017848649912,0.0028291348507987393,0.0020775180010676676,0.0019063733486020759,0.002578916587139421,0,0,0,0,0.00139404470753761,6.4502980871286198e-05,0.00011400017848649912,0.0028291348507987393,0.0020775180010676676,0.0019063733486020759,0.002578916587139421,0,0,0,0",
  "CL01,Event,Maximin_RD,71,15,1000,0.29500773269230041,0.21114386874169527,0.20520655528972473,0.024,0.25054555346334068,0.36850717370802533,0.26597047090553516,0,0,0,0,0.0013797754670107265,6.4093419813450182e-05,0.00011428596921633094,0.0031613278846070359,0.0020126654656185158,0.0018721518211855883,0.0025185122230793446,0,0,0,0,0.0013797754670107265,6.4093419813450182e-05,0.00011428596921633094,0.0031613278846070359,0.0020126654656185158,0.0018721518211855883,0.0025185122230793446,0,0,0,0",
  "CL01,Event,Uncertainty,71,15,1000,0.24200993840182078,0.19544652507650206,0.17864589664012406,0.002,0.22582826818366186,0.2590030895905141,0.2411984574312864,0,0,0,0,0.0043495494966107303,0.00014161065983476229,0.0002121304719186463,0.0044379832915070446,0.0067950765078331815,0.0056016565121507654,0.0080422403033173512,0,0,0,0,0.0043495494966107303,0.00014161065983476229,0.0002121304719186463,0.0044379832915070446,0.0067950765078331815,0.0056016565121507654,0.0080422403033173512,0,0,0,0",
  "CL01,Event,ExpectedVariance_RD,71,15,1000,0.2779890361298285,0.20525283007661327,0.18452334189021222,0.0060000000000000001,0.3378681532952989,0.2580477426202209,0.23805121247396566,0,0,0,0,0.0036748193641950679,0.00022254955079235939,0.0002228100578555801,0.0039774137099150017,0.005777605489142348,0.0055506191014543169,0.0082937680889162632,0,0,0,0,0.0036748193641950679,0.00022254955079235939,0.0002228100578555801,0.0039774137099150017,0.005777605489142348,0.0055506191014543169,0.0082937680889162632,0,0,0,0",
  "CL01,Weak,Random,71,15,1000,0.19561790756311398,0.2110379650443428,0.20492048472737467,0.38400000000000001,0.18876812031172915,0.18386714474621116,0.2142184576314016,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0",
  "CL01,Weak,StaticWidth,71,15,1000,0.21868185609437643,0.23567279150795528,0.20888819319827204,0.94199999999999995,0.25064952570153098,0.18038544609877141,0.22501059648282684,0,0,0,0,0.0025668837956953571,0.00015131647631599275,0.00019921906101874129,0.015712507211864148,0.0043225533150233666,0.0034015899118216173,0.0039551656728785351,0,0,0,0,0.0025668837956953571,0.00015131647631599275,0.00019921906101874129,0.015712507211864148,0.0043225533150233666,0.0034015899118216173,0.0039551656728785351,0,0,0,0",
  "CL01,Weak,Greedy95,71,15,1000,0.20081666587001451,0.22838754023357644,0.2171801342185388,0.58399999999999996,0.21673407204999667,0.18850264371584691,0.19721328184419995,0,0,0,0,0.0023191515726641247,0.00014305689897677913,0.00018490082947300867,0.018064504596758981,0.003823085898591688,0.0034234215611652517,0.003804335245863016,0,0,0,0,0.0023191515726641247,0.00014305689897677913,0.00018490082947300867,0.018064504596758981,0.003823085898591688,0.0034234215611652517,0.003804335245863016,0,0,0,0",
  "CL01,Weak,P10,71,15,1000,0.19561790756311398,0.2110379650443428,0.20492048472737467,0.38400000000000001,0.18876812031172915,0.18386714474621116,0.2142184576314016,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0",
  "CL01,Weak,Gate_Full0,71,15,1000,0.19561790756311398,0.2110379650443428,0.20492048472737467,0.38400000000000001,0.18876812031172915,0.18386714474621116,0.2142184576314016,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0",
  "CL01,Weak,P10_VisibleStructure,71,15,1000,0.19561790756311398,0.2110379650443428,0.20492048472737467,0.38400000000000001,0.18876812031172915,0.18386714474621116,0.2142184576314016,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0",
  "CL01,Weak,ASA_Balanced,71,15,1000,0.20180158741279045,0.21156016564785579,0.20553995050340743,0.436,0.19226681735819012,0.18480357848650231,0.22833436639367893,0,0,0,0,0.0011422677755315671,8.0533641105626807e-05,0.00013385774886541684,0.0098688091172842822,0.0017112869528311131,0.0017162940002022479,0.0020464467543563044,0,0,0,0,0.0011422677755315671,8.0533641105626807e-05,0.00013385774886541684,0.0098688091172842822,0.0017112869528311131,0.0017162940002022479,0.0020464467543563044,0,0,0,0",
  "CL01,Weak,AOptimal_RD,71,15,1000,0.19477565785149109,0.21100821797286917,0.20505827024680426,0.37,0.18833424584920347,0.18379405925946068,0.21219866844580906,0,0,0,0,0.00091012459957969102,6.0243609560819517e-05,0.00011110824458331417,0.0082384386792566378,0.00133202607658155,0.0013781049549601745,0.0015085506102622661,0,0,0,0,0.00091012459957969102,6.0243609560819517e-05,0.00011110824458331417,0.0082384386792566378,0.00133202607658155,0.0013781049549601745,0.0015085506102622661,0,0,0,0",
  "CL01,Weak,Maximin_RD,71,15,1000,0.19558216116000807,0.2110444691722323,0.20517431404194819,0.377,0.18901008585431231,0.18353917568997699,0.21419722193573487,0,0,0,0,0.00092671843752506391,6.0568978700388812e-05,0.00010850523194359769,0.0078110186283231976,0.0013070551602913101,0.0013637358424803485,0.0014919811571831626,0,0,0,0,0.00092671843752506391,6.0568978700388812e-05,0.00010850523194359769,0.0078110186283231976,0.0013070551602913101,0.0013637358424803485,0.0014919811571831626,0,0,0,0",
  "CL01,Weak,Uncertainty,71,15,1000,0.1725975827719963,0.19603835917023846,0.18277853268685304,0.094,0.16902672114657274,0.16885781684615367,0.17990821032326251,0,0,0,0,0.0024955159335812108,0.000136163970314071,0.00019707670639567448,0.014356395999905621,0.0034831553190860154,0.0036720728635328266,0.0040101448935447107,0,0,0,0,0.0024955159335812108,0.000136163970314071,0.00019707670639567448,0.014356395999905621,0.0034831553190860154,0.0036720728635328266,0.0040101448935447107,0,0,0,0",
  "CL01,Weak,ExpectedVariance_RD,71,15,1000,0.18945253037654242,0.20728499271141221,0.18446731660437479,0.38900000000000001,0.21886424818916972,0.17263999630342305,0.17685334663703453,0,0,0,0,0.0022161053491448557,0.00021004235633984673,0.00020514146426506573,0.016830278020824797,0.0036060455392837362,0.0036807761291000221,0.0038629843125461945,0,0,0,0,0.0022161053491448557,0.00021004235633984673,0.00020514146426506573,0.016830278020824797,0.0036060455392837362,0.0036807761291000221,0.0038629843125461945,0,0,0,0",
  "CL01,Reference,Random,71,15,1000,0.50798524299811387,0.21126204258071382,0.20575599867819835,0.55900000000000005,0.4845682549639605,0.35848553523278021,0.68090193879760086,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0",
  "CL01,Reference,StaticWidth,71,15,1000,0.6364785539928739,0.23387737258839411,0.20828191040618335,0.95799999999999996,0.83666034654148103,0.3503817092138608,0.72239360622327964,0,0,0,0,0.0036033923459061648,0.00014082919453676973,0.00018094037841949172,0.015621877065290299,0.005821603111997138,0.0053673662906155344,0.0061045804317345232,0,0,0,0,0.0036033923459061648,0.00014082919453676973,0.00018094037841949172,0.015621877065290299,0.005821603111997138,0.0053673662906155344,0.0061045804317345232,0,0,0,0",
  "CL01,Reference,Greedy95,71,15,1000,0.58114765859320716,0.22960236965524886,0.2150457085421737,0.78500000000000003,0.70881097493793355,0.43306711181591728,0.60156488902577054,0,0,0,0,0.0034210634424357554,0.00013561592471736581,0.00015753898254382325,0.015464901007221584,0.0056661473769742728,0.005267909280882414,0.0057794420960025098,0,0,0,0,0.0034210634424357554,0.00013561592471736581,0.00015753898254382325,0.015464901007221584,0.0056661473769742728,0.005267909280882414,0.0057794420960025098,0,0,0,0",
  "CL01,Reference,P10,71,15,1000,0.50798524299811387,0.21126204258071382,0.20575599867819835,0.55900000000000005,0.4845682549639605,0.35848553523278021,0.68090193879760086,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0",
  "CL01,Reference,Gate_Full0,71,15,1000,0.50798524299811387,0.21126204258071382,0.20575599867819835,0.55900000000000005,0.4845682549639605,0.35848553523278021,0.68090193879760086,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0",
  "CL01,Reference,P10_VisibleStructure,71,15,1000,0.50798524299811387,0.21126204258071382,0.20575599867819835,0.55900000000000005,0.4845682549639605,0.35848553523278021,0.68090193879760086,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0",
  "CL01,Reference,ASA_Balanced,71,15,1000,0.56653506971892487,0.21187349399360525,0.20489785433001179,0.64800000000000002,0.50996010674528081,0.36811841565960407,0.82152668675188956,0,0,0,0,0.0021568727248194356,0.00010400244348233817,0.00014297635761764365,0.012459303119927465,0.0032216618527927819,0.0032745098487545598,0.0038895231245754855,0,0,0,0,0.0021568727248194356,0.00010400244348233817,0.00014297635761764365,0.012459303119927465,0.0032216618527927819,0.0032745098487545598,0.0038895231245754855,0,0,0,0",
  "CL01,Reference,AOptimal_RD,71,15,1000,0.50371849803045665,0.21126432091044109,0.20588932282171815,0.55600000000000005,0.48244866660726921,0.35927555616792756,0.6694312713161733,0,0,0,0,0.0012948749077154598,5.36377722961422e-05,8.9123901396819986e-05,0.0064056250305518222,0.0017260280387865231,0.0017257677080670774,0.0023047350234167607,0,0,0,0,0.0012948749077154598,5.36377722961422e-05,8.9123901396819986e-05,0.0064056250305518222,0.0017260280387865231,0.0017257677080670774,0.0023047350234167607,0,0,0,0",
  "CL01,Reference,Maximin_RD,71,15,1000,0.50525493748956896,0.21129233796440117,0.20596291513308443,0.55900000000000005,0.48360185520098931,0.35916004918843519,0.67300290807928242,0,0,0,0,0.0012861719572434219,5.341902514601612e-05,8.952202653992148e-05,0.0063277199716833266,0.001719679073726684,0.0017454162537551509,0.0023102065170269382,0,0,0,0,0.0012861719572434219,5.341902514601612e-05,8.952202653992148e-05,0.0063277199716833266,0.001719679073726684,0.0017454162537551509,0.0023102065170269382,0,0,0,0",
  "CL01,Reference,Uncertainty,71,15,1000,0.39184589936827391,0.19832580191027252,0.18646996128282614,0.379,0.37552125141880877,0.25716462556379927,0.54285182112221375,0,0,0,0,0.0037530058474176398,0.00012770955435425591,0.00018091975756871694,0.013630325960364478,0.0045307485743260496,0.0057891486582461469,0.0055183563436858917,0,0,0,0,0.0037530058474176398,0.00012770955435425591,0.00018091975756871694,0.013630325960364478,0.0045307485743260496,0.0057891486582461469,0.0055183563436858917,0,0,0,0",
  "CL01,Reference,ExpectedVariance_RD,71,15,1000,0.46809434889009505,0.21076624027739091,0.18684995938999827,0.71199999999999997,0.64577884821651033,0.2413477757640308,0.51715642268974416,0,0,0,0,0.003118521209896663,0.00019958209232236383,0.00018587579908648611,0.014690364420490284,0.0053672505412480391,0.0058313165777160282,0.0054019697181881552,0,0,0,0,0.003118521209896663,0.00019958209232236383,0.00018587579908648611,0.014690364420490284,0.0053672505412480391,0.0058313165777160282,0.0054019697181881552,0,0,0,0",
  "CL01,Strong,Random,71,15,1000,0.83006126257515433,0.21129364081168209,0.20607155139395023,0.55700000000000005,0.8421545683539382,0.48312374300314004,1.164905476368385,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0",
  "CL01,Strong,StaticWidth,71,15,1000,1.0185488131724805,0.23176428472334312,0.21054427111957794,0.82899999999999996,1.265734788382384,0.58398254859379517,1.2059291025412624,0.0089999999999999993,0,0,0.0089999999999999993,0.0041503508638037045,0.00013174833318377302,0.00015926656526126312,0.016008506247375872,0.0065794607645695922,0.0067786441658571313,0.0065230695980163702,0.0029879638431426726,0,0,0.0029879638431426726,0.0041503508638037045,0.00013174833318377302,0.00015926656526126312,0.016008506247375872,0.0065794607645695922,0.0067786441658571313,0.0065230695980163702,0.0029879638431426726,0,0,0.0029879638431426726",
  "CL01,Strong,Greedy95,71,15,1000,0.97614175607841236,0.22978899139309572,0.21367454706500488,0.71099999999999997,1.1610829366341113,0.66356475997780839,1.1037775716233176,0.001,0,0,0.001,0.004001541965200946,0.00012464236418296542,0.00015248101477529201,0.015764914605938485,0.0063064296545119443,0.0069327677399081307,0.0064246860743106329,0.001,0,0,0.001,0.004001541965200946,0.00012464236418296542,0.00015248101477529201,0.015764914605938485,0.0063064296545119443,0.0069327677399081307,0.0064246860743106329,0.001,0,0,0.001",
  "CL01,Strong,P10,71,15,1000,0.83006126257515433,0.21129364081168209,0.20607155139395023,0.55700000000000005,0.8421545683539382,0.48312374300314004,1.164905476368385,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0",
  "CL01,Strong,Gate_Full0,71,15,1000,0.83006126257515433,0.21129364081168209,0.20607155139395023,0.55700000000000005,0.8421545683539382,0.48312374300314004,1.164905476368385,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0",
  "CL01,Strong,P10_VisibleStructure,71,15,1000,0.83006126257515433,0.21129364081168209,0.20607155139395023,0.55700000000000005,0.8421545683539382,0.48312374300314004,1.164905476368385,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0",
  "CL01,Strong,ASA_Balanced,71,15,1000,0.93570663765106454,0.21134339792888099,0.20425924300377843,0.628,0.87491739538109081,0.50034483852156142,1.4318576790505415,0,0,0.0030000000000000001,0.0030000000000000001,0.0028611311100236285,0.00010831411867975264,0.00014392562449679145,0.011920616640975462,0.0043784515376006812,0.0044197518615820136,0.0045973475308396013,0,0,0.001730316154346943,0.001730316154346943,0.0028611311100236285,0.00010831411867975264,0.00014392562449679145,0.011920616640975462,0.0043784515376006812,0.0044197518615820136,0.0045973475308396013,0,0,0.001730316154346943,0.001730316154346943",
  "CL01,Strong,AOptimal_RD,71,15,1000,0.8300545410602026,0.21131574519383581,0.20618070121340648,0.55100000000000005,0.84248413420135104,0.48658498187851401,1.1610945071007426,0,0,0,0,0.0013273680307925907,4.5798223759673426e-05,7.9116774721243815e-05,0.0072122129763350735,0.0018151214549825983,0.0018611895450085475,0.0026166906541384921,0,0,0,0,0.0013273680307925907,4.5798223759673426e-05,7.9116774721243815e-05,0.0072122129763350735,0.0018151214549825983,0.0018611895450085475,0.0026166906541384921,0,0,0,0",
  "CL01,Strong,Maximin_RD,71,15,1000,0.83114072923845339,0.21130654826026199,0.20619955961197181,0.54900000000000004,0.84342051232130821,0.48604175926996174,1.1639599161240901,0,0,0,0,0.0013281715584701826,4.513554171065302e-05,7.8056028492125488e-05,0.0072102696196458555,0.001810142838289575,0.0018342299881677524,0.0026038912866898603,0,0,0,0,0.0013281715584701826,4.513554171065302e-05,7.8056028492125488e-05,0.0072102696196458555,0.001810142838289575,0.0018342299881677524,0.0026038912866898603,0,0,0,0",
  "CL01,Strong,Uncertainty,71,15,1000,0.69883187686041037,0.19997928743000157,0.18779760695928738,0.48899999999999999,0.72116545725772363,0.31451376318409874,1.0608164101394086,0.001,0,0.001,0.002,0.0040789608756073206,0.00012361368742034657,0.00017893553381234249,0.012788257877425664,0.005063387021084307,0.006508426936724915,0.0063467147925700736,0.001,0,0.001,0.0014135055705578234,0.0040789608756073206,0.00012361368742034657,0.00017893553381234249,0.012788257877425664,0.005063387021084307,0.006508426936724915,0.0063467147925700736,0.001,0,0.001,0.0014135055705578234",
  "CL01,Strong,ExpectedVariance_RD,71,15,1000,0.81113542443450104,0.21292373733134284,0.18783253801770744,0.748,1.1104381425080592,0.29158774303186891,1.0313803877635748,0.0050000000000000001,0,0,0.0050000000000000001,0.0037411841407271797,0.00017684787914169444,0.00017976198960881253,0.014238037846617832,0.0064599703397919452,0.0067622769790678539,0.0058233125139958925,0.0022315868748448891,0,0,0.0022315868748448891,0.0037411841407271797,0.00017684787914169444,0.00017976198960881253,0.014238037846617832,0.0064599703397919452,0.0067622769790678539,0.0058233125139958925,0.0022315868748448891,0,0,0.0022315868748448891",
  "CL01,ReverseClinical,Random,71,15,1000,0.2964748596524418,0.21139447303835768,0.20566417996653183,0,0.26054698298619988,0.31518228194007247,0.31369531403105294,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0",
  "CL01,ReverseClinical,StaticWidth,71,15,1000,0.34652073162328328,0.23366902171126397,0.20976527645808155,0,0.25290347715194422,0.47008202078642602,0.31657669693147961,0,0,0,0,0.0028027542383197348,0.00013318928008217073,0.00017243406305873202,0,0.0050645176351048898,0.0048480979680142434,0.0044449527149601226,0,0,0,0,0.0028027542383197348,0.00013318928008217073,0.00017243406305873202,0,0.0050645176351048898,0.0048480979680142434,0.0044449527149601226,0,0,0,0",
  "CL01,ReverseClinical,Greedy95,71,15,1000,0.36161085748753136,0.22416246456317412,0.21933572084217248,0,0.22339148289324715,0.36322814679090543,0.49821294277844153,0,0,0,0,0.0030072907312911693,0.00013172799954832738,0.00017048446448353856,0,0.0050407155108647093,0.0044963012618894549,0.0052378772445627504,0,0,0,0,0.0030072907312911693,0.00013172799954832738,0.00017048446448353856,0,0.0050407155108647093,0.0044963012618894549,0.0052378772445627504,0,0,0,0",
  "CL01,ReverseClinical,P10,71,15,1000,0.2964748596524418,0.21139447303835768,0.20566417996653183,0,0.26054698298619988,0.31518228194007247,0.31369531403105294,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0",
  "CL01,ReverseClinical,Gate_Full0,71,15,1000,0.2964748596524418,0.21139447303835768,0.20566417996653183,0,0.26054698298619988,0.31518228194007247,0.31369531403105294,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0",
  "CL01,ReverseClinical,P10_VisibleStructure,71,15,1000,0.2964748596524418,0.21139447303835768,0.20566417996653183,0,0.26054698298619988,0.31518228194007247,0.31369531403105294,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0",
  "CL01,ReverseClinical,ASA_Balanced,71,15,1000,0.33035440033115748,0.21056331243995821,0.20263480549014445,0,0.26993039769570654,0.29248402213126673,0.42864878116649907,0,0,0,0,0.0022228695713837287,0.00010196796044930579,0.00018854443544552135,0,0.0036744124575119976,0.0031960802266580348,0.0040393466743239865,0,0,0,0,0.0022228695713837287,0.00010196796044930579,0.00018854443544552135,0,0.0036744124575119976,0.0031960802266580348,0.0040393466743239865,0,0,0,0",
  "CL01,ReverseClinical,AOptimal_RD,71,15,1000,0.30156322160947213,0.21123288403529544,0.20558737959656723,0,0.2618289549878578,0.31129188255643508,0.33156882728412357,0,0,0,0,0.0012115822229498952,5.5448615158378408e-05,0.00010333560267988545,0,0.0020597577429755523,0.0018150555319182296,0.0022408373695510203,0,0,0,0,0.0012115822229498952,5.5448615158378408e-05,0.00010333560267988545,0,0.0020597577429755523,0.0018150555319182296,0.0022408373695510203,0,0,0,0",
  "CL01,ReverseClinical,Maximin_RD,71,15,1000,0.30014315924691676,0.21128605536169118,0.2056854001572484,0,0.26081890530300389,0.31205282460538591,0.32755774783236047,0,0,0,0,0.0011597113408202608,5.4124014223912459e-05,0.00010030543850561475,0,0.0019732661967688781,0.0017723690694941407,0.0021696172180121613,0,0,0,0,0.0011597113408202608,5.4124014223912459e-05,0.00010030543850561475,0,0.0019732661967688781,0.0017723690694941407,0.0021696172180121613,0,0,0,0",
  "CL01,ReverseClinical,Uncertainty,71,15,1000,0.35270566596684783,0.19504881545622382,0.17770819932076692,0,0.36749188063073257,0.20689698064231551,0.48372813662749542,0,0,0,0,0.0032007216582880093,0.00020316931035523517,0.00031509724737000666,0,0.006387256233412764,0.005691660932295642,0.0058505124385671769,0,0,0,0,0.0032007216582880093,0.00020316931035523517,0.00031509724737000666,0,0.006387256233412764,0.005691660932295642,0.0058505124385671769,0,0,0,0",
  "CL01,ReverseClinical,ExpectedVariance_RD,71,15,1000,0.35973681142756903,0.20212493217293259,0.18394226454311646,0,0.29481284237873739,0.21550732709517456,0.56889026480879512,0,0,0,0,0.0032368806269586774,0.00020615165046522369,0.00023970181887667783,0,0.0056043447023001866,0.0054939235429457573,0.0057641971842423345,0,0,0,0,0.0032368806269586774,0.00020615165046522369,0.00023970181887667783,0,0.0056043447023001866,0.0054939235429457573,0.0057641971842423345,0,0,0,0",
  "CL01,ReverseEvent,Random,71,15,1000,0.13715065323787456,0.21129844247850751,0.20563759945086157,0.96699999999999997,0.13438018694527512,0.1005008631884239,0.17657090957992463,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0",
  "CL01,ReverseEvent,StaticWidth,71,15,1000,0.1798728003836772,0.23475451216537793,0.20835197800759145,1,0.21761705216963112,0.1205811220561763,0.20142022692522421,0,0,0,0,0.00088206525625131847,0.0001488939421877963,0.00018616287946364402,0.0056518088204523462,0.0014661943427547604,0.0012970514259349189,0.0013925382583435105,0,0,0,0,0.00088206525625131847,0.0001488939421877963,0.00018616287946364402,0.0056518088204523462,0.0014661943427547604,0.0012970514259349189,0.0013925382583435105,0,0,0,0",
  "CL01,ReverseEvent,Greedy95,71,15,1000,0.16679265705796315,0.22955006573567685,0.21542759653066573,1,0.18818469787610051,0.13835655523164694,0.17383671806614201,0,0,0,0,0.00086142911661181334,0.00014436462457826561,0.00016396981034307663,0.0056518088204523462,0.0013840680599160775,0.0013003020893129639,0.00128411431701553,0,0,0,0,0.00086142911661181334,0.00014436462457826561,0.00016396981034307663,0.0056518088204523462,0.0013840680599160775,0.0013003020893129639,0.00128411431701553,0,0,0,0",
  "CL01,ReverseEvent,P10,71,15,1000,0.13715065323787456,0.21129844247850751,0.20563759945086157,0.96699999999999997,0.13438018694527512,0.1005008631884239,0.17657090957992463,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0",
  "CL01,ReverseEvent,Gate_Full0,71,15,1000,0.13715065323787456,0.21129844247850751,0.20563759945086157,0.96699999999999997,0.13438018694527512,0.1005008631884239,0.17657090957992463,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0",
  "CL01,ReverseEvent,P10_VisibleStructure,71,15,1000,0.13715065323787456,0.21129844247850751,0.20563759945086157,0.96699999999999997,0.13438018694527512,0.1005008631884239,0.17657090957992463,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0",
  "CL01,ReverseEvent,ASA_Balanced,71,15,1000,0.15158435240134249,0.21181053601863289,0.20509816342529899,0.98299999999999998,0.14198214573763415,0.10473354465829604,0.20803736680809726,0,0,0,0,0.0005429620220194515,0.00010157358314968037,0.00014486454412645998,0.0050763933820941977,0.00074106267788113676,0.00076635404214437394,0.00092151701002952978,0,0,0,0,0.0005429620220194515,0.00010157358314968037,0.00014486454412645998,0.0050763933820941977,0.00074106267788113676,0.00076635404214437394,0.00092151701002952978,0,0,0,0",
  "CL01,ReverseEvent,AOptimal_RD,71,15,1000,0.13508334315598011,0.21109508550378786,0.20556105069257077,0.96599999999999997,0.13312532235128507,0.099840408579115275,0.17228429853753996,0,0,0,0,0.00032124819352620477,5.3886030634624691e-05,9.9408868199897589e-05,0.0038747921252647883,0.00036409178892934414,0.00041211383502081815,0.00055277493758644622,0,0,0,0,0.00032124819352620477,5.3886030634624691e-05,9.9408868199897589e-05,0.0038747921252647883,0.00036409178892934414,0.00041211383502081815,0.00055277493758644622,0,0,0,0",
  "CL01,ReverseEvent,Maximin_RD,71,15,1000,0.13574781425542659,0.21116445096996631,0.20570098209490714,0.96799999999999997,0.13355003967593254,0.099943151350447026,0.17375025173990016,0,0,0,0,0.0003195362981297141,5.3419066833684526e-05,9.8104087026721734e-05,0.0033181335129873857,0.0003645214107453979,0.00040651392809778889,0.00055430059006733514,0,0,0,0,0.0003195362981297141,5.3419066833684526e-05,9.8104087026721734e-05,0.0033181335129873857,0.0003645214107453979,0.00040651392809778889,0.00055430059006733514,0,0,0,0",
  "CL01,ReverseEvent,Uncertainty,71,15,1000,0.090625712508127523,0.19732887467686022,0.1842375978242605,0.80400000000000005,0.089668885903004411,0.059335956584469572,0.12287229503690858,0,0,0,0,0.00095044141691602525,0.00012862080207610161,0.00019062584941850205,0.011686212712746913,0.0011437894347117055,0.0014876346168602409,0.0013578723927242797,0,0,0,0,0.00095044141691602525,0.00012862080207610161,0.00019062584941850205,0.011686212712746913,0.0011437894347117055,0.0014876346168602409,0.0013578723927242797,0,0,0,0",
  "CL01,ReverseEvent,ExpectedVariance_RD,71,15,1000,0.11246262927987123,0.20827547718744427,0.18444133599757767,0.99299999999999999,0.14000422089875189,0.064197308459049793,0.13318635848181201,0,0,0,0,0.00076799506031865821,0.00017773872270455892,0.00019342370579817421,0.0055995852842291235,0.0014118356585569819,0.0013656674320657734,0.0012650399480568161,0,0,0,0,0.00076799506031865821,0.00017773872270455892,0.00019342370579817421,0.0055995852842291235,0.0014118356585569819,0.0013656674320657734,0.0012650399480568161,0,0,0,0",
  "CL02,Random,Random,23,5,1000,0.22728478871762853,0.2148886659521696,0.15573249683583174,0,0.20305455514901163,0.19077542563504082,0.28802438536883312,0.042999999999999997,0,0.070000000000000007,0.11,0,0,0,0,0,0,0,0,0,0,0,0.0061022957014218813,0.0027508500988482282,0.0020705111060289713,0,0.0045777409767247283,0.0038672965338162543,0.01431266969590108,0.005100000981373436,0,0.0080724943583235266,0.0093337087011604418",
  "CL02,Random,StaticWidth,23,5,1000,0.14981692174333897,0.37205156748355073,0.24352012492545497,0,0.16573258574780816,0.18144091860851796,0.1022772608736908,0.045999999999999999,0,0,0.045999999999999999,0.0062257374166327893,0.0022172986564856908,0.0018575520991027271,0,0.005127660480719721,0.0043080971157509612,0.014354865294503232,0.0062474018623768736,0,0.0080724943583235266,0.0097979589711327131,0.0014775937163748257,0.00078869769269376583,0.00071670231251268906,0,0.0028418012300512811,0.0023982979226238018,0.0013516588892486579,0.005002401825525817,0,0,0.005002401825525817",
  "CL02,Random,Greedy95,23,5,1000,0.15202874458929333,0.3684553488612558,0.25473317437086784,0,0.17212105242876169,0.18151479070045937,0.10245039063865889,0.048000000000000001,0,0,0.048000000000000001,0.006229836979015942,0.0022117924963420202,0.0019018841139877103,0,0.0050436367330713768,0.004307010484419894,0.014370406786751307,0.0060837498314782815,0,0.0080724943583235266,0.0099123283972159769,0.0012340339849039122,0.0008163855031031069,0.00041565306831701723,0,0.0021609164232064952,0.0018749888275517445,0.0010959430879048657,0.0033181335129873857,0,0,0.0033181335129873857",
  "CL02,Random,P10,23,5,1000,0.15202874458929333,0.3684553488612558,0.25473317437086784,0,0.17212105242876169,0.18151479070045937,0.10245039063865889,0.048000000000000001,0,0,0.048000000000000001,0.006229836979015942,0.0022117924963420202,0.0019018841139877103,0,0.0050436367330713768,0.004307010484419894,0.014370406786751307,0.0060837498314782815,0,0.0080724943583235266,0.0099123283972159769,0.0012340339849039122,0.0008163855031031069,0.00041565306831701723,0,0.0021609164232064952,0.0018749888275517445,0.0010959430879048657,0.0033181335129873857,0,0,0.0033181335129873857",
  "CL02,Random,Gate_Full0,23,5,1000,0.15169822246071016,0.35668381085894624,0.25028163784256924,0,0.17551247660629202,0.17834848598379713,0.10123370479204137,0.047,0,0,0.047,0.0061022957014218813,0.0027508500988482282,0.0020705111060289713,0,0.0045777409767247283,0.0038672965338162543,0.01431266969590108,0.005100000981373436,0,0.0080724943583235266,0.0093337087011604418,0,0,0,0,0,0,0,0,0,0,0",
  "CL02,Random,P10_VisibleStructure,23,5,1000,0.15169822246071016,0.35668381085894624,0.25028163784256924,0,0.17551247660629202,0.17834848598379713,0.10123370479204137,0.047,0,0,0.047,0.0061022957014218813,0.0027508500988482282,0.0020705111060289713,0,0.0045777409767247283,0.0038672965338162543,0.01431266969590108,0.005100000981373436,0,0.0080724943583235266,0.0093337087011604418,0,0,0,0,0,0,0,0,0,0,0",
  "CL02,Random,ASA_Balanced,23,5,1000,0.16688892013458523,0.3153943577589064,0.20580695032280694,0,0.19283671711475706,0.18707043311604943,0.1207596101729492,0.040000000000000001,0,0.0060000000000000001,0.045999999999999999,0.0054922298631653911,0.0022638878783490814,0.0016529913942264739,0,0.0028267725283565564,0.0021049653273794403,0.013646794847602993,0.0038737586406494156,0,0.0077436402269193769,0.0084838656269401146,0.0029312725468706017,0.0010740004648276957,0.0010542456878935705,0,0.0040430423469231943,0.0036253625839579892,0.0050269208254271917,0.0043554529006717508,0,0.002443352199329841,0.005002401825525817",
  "CL02,Random,AOptimal_RD,23,5,1000,0.17325683327365257,0.31035567781904277,0.20570137138770589,0,0.19500405621625488,0.18820544151905547,0.13656100208564734,0.040000000000000001,0,0.014,0.053999999999999999,0.0050647737773164255,0.0021647671690806403,0.0016504332690681406,0,0.0026834242207366501,0.002008762328297632,0.012547787883041995,0.0038737586406494156,0,0.0072744014816970969,0.0080578489020909881,0.0035548804039941648,0.0011353500161179267,0.0010605046492689037,0,0.0041189335628783246,0.003659973402848282,0.0071870691629964808,0.0043554529006717508,0,0.0037172325482565409,0.0057431684620933756",
  "CL02,Random,Maximin_RD,23,5,1000,0.20287435910333204,0.27022426183889747,0.20266828945872997,0,0.19785812531210439,0.18890154968086159,0.22186340231703019,0.042999999999999997,0,0.045999999999999999,0.087999999999999995,0.0037356104642455494,0.0019460945410031162,0.0016050837473747998,0,0.0019751829397827939,0.001756540049541773,0.0091770394893541159,0.0034658349660669093,0,0.0050447447358067041,0.0059625121846040323,0.0050803613932472206,0.0021629900591867354,0.0011031619577585258,0,0.0044515260123899475,0.003732902356674863,0.011720125852802113,0.004899796731294882,0,0.0066278147173806793,0.0080860611167851305",
  "CL02,Random,Uncertainty,23,5,1000,0.23141995065152665,0.2278729135537578,0.15162064581259563,0,0.20704906707335927,0.21131589560275849,0.27589488927846223,0.035999999999999997,0,0.085000000000000006,0.11899999999999999,0.0032239814425579685,0.0026090996702754251,0.0017365247753023888,0,0.0036032851501607756,0.0033547139860720912,0.0069282760919712506,0.0049975970201663897,0,0.003845749574502972,0.005912186901135142,0.0063101819188254608,0.0028435096140956464,0.0015547072258955648,0,0.0048213477447917631,0.0044309998530251381,0.015047769217216239,0.0053766074719945765,0,0.0088234263669423156,0.01014489620049998",
  "CL02,Random,ExpectedVariance_RD,23,5,1000,0.15678502200183447,0.35950622868228338,0.2111340844677366,0,0.17166877682559065,0.19405776437438438,0.10462852480552834,0.042999999999999997,0,0,0.042999999999999997,0.0061526812600121803,0.0022407787748325533,0.0017279924602916473,0,0.0051549075067288605,0.0037691611346536724,0.014306924501933008,0.0063277199716833266,0,0.0080724943583235266,0.0098289169091821914,0.0025740203189845005,0.00088680547984364383,0.0011280214520305522,0,0.0050860512772719921,0.0037826153722932848,0.0019505711126759598,0.0052926375288708388,0,0,0.0052926375288708388",
  "CL02,Clinical,Random,23,5,1000,0.38126564033744559,0.21995863701667373,0.16103769467668078,0,0.26458564560611902,0.18846477860288077,0.69074649680333688,0.047,0,0.217,0.25600000000000001,0,0,0,0,0,0,0,0,0,0,0,0.0080392210687845484,0.0017892899701657538,0.0020726825532529827,0,0.0055488570416483661,0.0040313628974065277,0.020084916063772561,0.0076172187852274554,0,0.012323793079887209,0.01323836297486416",
  "CL02,Clinical,StaticWidth,23,5,1000,0.19553912094133991,0.40573603450032714,0.2353511116733514,0,0.22400073386325409,0.18453274875003045,0.17808388021073518,0.050999999999999997,0,0.023,0.072999999999999995,0.0080471598766360154,0.0017437006980044339,0.0020769159466495217,0,0.0057017350055853702,0.0041087004065445236,0.020010662299065663,0.0076185328011397343,0,0.012590572763878637,0.013404875631302614,0.0027380912885513393,0.00017333850269905904,0.00029553824049500437,0,0.0016920388557895665,0.00088105846270495193,0.0069554369385856993,0.002449898365647441,0,0.0044294039801783293,0.0046408552592746887",
  "CL02,Clinical,Greedy95,23,5,1000,0.20944665680935992,0.40489411551138516,0.23869517936152107,0,0.22898961501416371,0.18570025981616031,0.21365009559775577,0.052999999999999999,0,0.042999999999999997,0.095000000000000001,0.0080412902289463701,0.0017588204856959007,0.0020680567975620437,0,0.0055555435371408028,0.0040411767508072701,0.020088656635501995,0.0076172187852274554,0,0.012323793079887209,0.01323836297486416,9.3779706295015581e-05,0.0001535825426367758,0.00011453300154854078,0,0.00024238208243490531,0.00028277276187676641,0.00013704088372101103,0,0,0,0",
  "CL02,Clinical,P10,23,5,1000,0.20944665680935992,0.40489411551138516,0.23869517936152107,0,0.22898961501416371,0.18570025981616031,0.21365009559775577,0.052999999999999999,0,0.042999999999999997,0.095000000000000001,0.0080412902289463701,0.0017588204856959007,0.0020680567975620437,0,0.0055555435371408028,0.0040411767508072701,0.020088656635501995,0.0076172187852274554,0,0.012323793079887209,0.01323836297486416,9.3779706295015581e-05,0.0001535825426367758,0.00011453300154854078,0,0.00024238208243490531,0.00028277276187676641,0.00013704088372101103,0,0,0,0",
  "CL02,Clinical,Gate_Full0,23,5,1000,0.2093755240355499,0.40453772357230844,0.23848704601601289,0,0.22877341860060516,0.18584068476099466,0.21351246874504992,0.052999999999999999,0,0.042999999999999997,0.095000000000000001,0.0080392210687845484,0.0017892899701657538,0.0020726825532529827,0,0.0055488570416483661,0.0040313628974065277,0.020084916063772561,0.0076172187852274554,0,0.012323793079887209,0.01323836297486416,0,0,0,0,0,0,0,0,0,0,0",
  "CL02,Clinical,P10_VisibleStructure,23,5,1000,0.2093755240355499,0.40453772357230844,0.23848704601601289,0,0.22877341860060516,0.18584068476099466,0.21351246874504992,0.052999999999999999,0,0.042999999999999997,0.095000000000000001,0.0080392210687845484,0.0017892899701657538,0.0020726825532529827,0,0.0055488570416483661,0.0040313628974065277,0.020084916063772561,0.0076172187852274554,0,0.012323793079887209,0.01323836297486416,0,0,0,0,0,0,0,0,0,0,0",
  "CL02,Clinical,ASA_Balanced,23,5,1000,0.30105853796550031,0.30581006981297026,0.20758323955439414,0,0.25142763649753452,0.18749828312978373,0.46424969426918272,0.044999999999999998,0,0.13900000000000001,0.17999999999999999,0.006210966443892631,0.0021496214560743558,0.0019566733577722024,0,0.0036863422486906583,0.0025903338772179227,0.015482271353180964,0.0044739262416825798,0,0.0089440480765700259,0.0095033843610744448,0.0064410497229432893,0.001460781787993527,0.00091728183409219661,0,0.0046411918327058021,0.0034073026064132734,0.016268764831372965,0.0064790414397484734,0,0.0099439872728640834,0.010577659802001902",
  "CL02,Clinical,AOptimal_RD,23,5,1000,0.29626824289350617,0.31285632618327747,0.2095616991817372,0,0.2543198538027534,0.18667625694498513,0.44780861793278004,0.050999999999999997,0,0.13800000000000001,0.185,0.0055179562645224457,0.0017454891651042719,0.0019448290556805861,0,0.0036638633435651814,0.0026717928101207236,0.013891269355736237,0.0054785047242850863,0,0.0086506551100962188,0.0093833388006107441,0.0069758372713800048,0.00096400276518917357,0.00091852020364584339,0,0.0046190838609734657,0.0032712030147449386,0.017492204314971029,0.0063274035777746967,0,0.010492143969898865,0.011226131391803057",
  "CL02,Clinical,Maximin_RD,23,5,1000,0.3717288967477671,0.23722172084861048,0.19993393032163301,0,0.26557647885435071,0.18841316608357481,0.66119704530537582,0.051999999999999998,0,0.20999999999999999,0.252,0.0040140875112525355,0.0016257723720830867,0.0019127199851253303,0,0.0022253955609753662,0.00167336327807924,0.0099929282163254435,0.0029973294753803735,0,0.006556980554645102,0.0069305145575225529,0.0079015625051321453,0.001347816456867153,0.0010215495430883925,0,0.0054216527235845975,0.0039864492691336611,0.019617982193538799,0.0075535459259910547,0,0.011968886926287434,0.012748078816571284",
  "CL02,Clinical,Uncertainty,23,5,1000,0.38605955172303041,0.22546308898428061,0.13336509661264007,0,0.27982995576317859,0.21892334136957761,0.65942535803633495,0.034000000000000002,0,0.28000000000000003,0.30599999999999999,0.0058912739494916024,0.0029363906408127315,0.0024240831471362538,0,0.004729281299548577,0.0038540483016983392,0.014079668300189007,0.0059047324974012046,0,0.007687007876286461,0.0094651777368198204,0.0092798066443563684,0.0027446225876747977,0.0016387433332737164,0,0.0058333619045429896,0.0043871278906582002,0.023407686409000091,0.0065331218939861891,0,0.013454070462577935,0.013808318857473913",
  "CL02,Clinical,ExpectedVariance_RD,23,5,1000,0.1831104806322128,0.39325592965356665,0.20859521473963577,0,0.22344460683574202,0.18683854100904132,0.13904829405185506,0.052999999999999999,0,0.0050000000000000001,0.057000000000000002,0.0082811099539010693,0.0018743822431698171,0.002003739746474666,0,0.0059981742263369112,0.0041245569421520124,0.020369196565242824,0.0077475172812988304,0,0.012931481864938111,0.013696225267809616,0.0042556847054480195,0.00037091458550025008,0.00080860025528659094,0,0.0037987381005177745,0.0026673292604213411,0.010112477059998185,0.0044743737014268283,0,0.0062124547961811835,0.0072531792069828668",
  "CL02,Event,Random,23,5,1000,0.56887362781835171,0.21643629209370777,0.15709037527837971,0,0.43294522446678108,0.41441289244101476,0.8592627665472593,0.25900000000000001,0,0.28699999999999998,0.499,0,0,0,0,0,0,0,0,0,0,0,0.0097300980424272713,0.0025991672876740169,0.0019896023829535626,0,0.011706863720058445,0.008626967808886804,0.021397650228640284,0.014641494915935782,0,0.014282120955200562,0.017746942101498894",
  "CL02,Event,StaticWidth,23,5,1000,0.4774439388821764,0.37228648382441804,0.2420585124907943,0,0.51195721915317549,0.44617095471360241,0.47420364277975124,0.56200000000000006,0,0.002,0.56200000000000006,0.010081827148008513,0.0022082656588394531,0.0018172621916745784,0,0.012537654875175205,0.0092506811113838867,0.021583754164450346,0.015666411089858341,0,0.014282120955200562,0.019115344527274321,0.0025139338896479836,0.00066288478037073177,0.00063765322429688929,0,0.0059377472894397839,0.004825039116131925,0.0023521942453244124,0.01036259539803535,0,0,0.01036259539803535",
  "CL02,Event,Greedy95,23,5,1000,0.47463001674170224,0.36859720521981487,0.25382454280703914,0,0.48462802569862662,0.46352311336654461,0.47573891115993544,0.51500000000000001,0,0.002,0.51500000000000001,0.0099734360350193525,0.002203667615512302,0.0018799221316487082,0,0.012361858937579592,0.0092236245992913437,0.021499165230913431,0.015514660960030829,0,0.014282120955200562,0.018923585867961234,0.0020392505969651382,0.00068108121369199828,0.00031270427033708482,0,0.0040455651398273503,0.0032793301328268997,0.0016712526041145414,0.0064665923651345781,0,0,0.0064665923651345781",
  "CL02,Event,P10,23,5,1000,0.47463001674170224,0.36859720521981487,0.25382454280703914,0,0.48462802569862662,0.46352311336654461,0.47573891115993544,0.51500000000000001,0,0.002,0.51500000000000001,0.0099734360350193525,0.002203667615512302,0.0018799221316487082,0,0.012361858937579592,0.0092236245992913437,0.021499165230913431,0.015514660960030829,0,0.014282120955200562,0.018923585867961234,0.0020392505969651382,0.00068108121369199828,0.00031270427033708482,0,0.0040455651398273503,0.0032793301328268997,0.0016712526041145414,0.0064665923651345781,0,0,0.0064665923651345781",
  "CL02,Event,Gate_Full0,23,5,1000,0.47137142693072437,0.36039695152782475,0.25104845265018816,0,0.47794985292488551,0.46244864686472004,0.4737157810025675,0.47999999999999998,0,0.002,0.47999999999999998,0.0097300980424272713,0.0025991672876740169,0.0019896023829535626,0,0.011706863720058445,0.008626967808886804,0.021397650228640284,0.014641494915935782,0,0.014282120955200562,0.017746942101498894,0,0,0,0,0,0,0,0,0,0,0",
  "CL02,Event,P10_VisibleStructure,23,5,1000,0.46468979693612295,0.3571759856769976,0.24983365102982283,0,0.46208809068483109,0.46003632091772106,0.47194497920581668,0.45700000000000002,0,0.002,0.45700000000000002,0.0094878966596696392,0.0027263010759646408,0.0020326435869284874,0,0.011181450288019304,0.0082820232712054343,0.021330223649006011,0.014177340970612119,0,0.014282120955200562,0.017044838706380492,0.0018058227052173167,0.00048010006177970761,0.00022898167833454916,0,0.0035987869465046517,0.0024602848633623179,0.00122796385287685,0.0047427305946567836,0,0,0.0047427305946567836",
  "CL02,Event,ASA_Balanced,23,5,1000,0.45000749060308148,0.31510704992190447,0.20368696243155726,0,0.42163406138279091,0.40432979268487695,0.52405861774157658,0.28799999999999998,0,0.036999999999999998,0.318,0.0073754062792747285,0.0022776428801748725,0.0015936009477171219,0,0.0061978065571927973,0.0046411602067769533,0.018677167942880775,0.0078880429271918403,0,0.013699915608779773,0.012743680841946782,0.0060318512947110901,0.0010657974690476571,0.0010499586000765021,0,0.010338335971007917,0.0085417103336538347,0.009504258489822134,0.013904291759357229,0,0.0058145342727349029,0.014281455106534488",
  "CL02,Event,AOptimal_RD,23,5,1000,0.45696849128545841,0.31074663792985663,0.20356411202192659,0,0.42258357391884549,0.40333021699112714,0.54499168294640254,0.28699999999999998,0,0.059999999999999998,0.33800000000000002,0.0069328202680471566,0.0021638985913643659,0.0015762666943937816,0,0.0059721610091334051,0.0046144897358849192,0.017576800421631573,0.0076990437896712399,0,0.013253174964763978,0.012297570094544297,0.0062810386357911568,0.0011185155817184046,0.0010583189066912782,0,0.01050233768397877,0.0085612065770028032,0.010180893747774823,0.013998105119870581,0,0.0073953154557929906,0.015035360390162322",
  "CL02,Event,Maximin_RD,23,5,1000,0.50859938260302984,0.26988700813127997,0.20167765367063789,0,0.42400363884638226,0.4042456931379575,0.6975488158247497,0.26600000000000001,0,0.17599999999999999,0.41499999999999998,0.0056252249740790768,0.0019197959428729234,0.0015737404723652625,0,0.004654269892355652,0.0034533861923279167,0.013848861373771617,0.006556980554645102,0,0.010807210361411303,0.01015120914211933,0.0081929196115531674,0.0020601343459227374,0.0011086308563558575,0,0.011378878849558415,0.0085504900537698471,0.016956296637368615,0.014436495849492439,0,0.011994493230973449,0.016704911075909806",
  "CL02,Event,Uncertainty,23,5,1000,0.62524625186473382,0.21498793095872024,0.14321551575513233,0,0.53596654298383317,0.42354076410692615,0.91623144850344196,0.27100000000000002,0,0.32500000000000001,0.54500000000000004,0.0058116556215636189,0.0026459400874427209,0.0017328832380072139,0,0.0085559880888054635,0.0079955752000540302,0.011685895103087606,0.010953354553559195,0,0.0086389021658212252,0.011576615136473099,0.010764336163938407,0.0030405252200765022,0.0015448097219802122,0,0.014038794444795727,0.010411868515009502,0.023807535440139693,0.01604919239639729,0,0.01479492784334854,0.018523447792409439",
  "CL02,Event,ExpectedVariance_RD,23,5,1000,0.47235085232375518,0.36244030727201415,0.21620421002099247,0,0.4818644861804483,0.44042633176079277,0.49476173903002441,0.49099999999999999,0,0,0.49099999999999999,0.0097905333116723552,0.0022471856989435685,0.0017952973433732751,0,0.011921931706702003,0.0084243579538167794,0.021623322674769706,0.014913027807873168,0,0.014312087053810001,0.018928663299195066,0.0039971313590561122,0.00076287282317408103,0.0010330775469626543,0,0.0087403808518946146,0.00784345495083082,0.0037891258188538462,0.014734181215666383,0,0.0014135055705578234,0.014734181215666383",
  "CL02,Weak,Random,23,5,1000,0.47420983831579899,0.21707048128938936,0.15461655716520625,0,0.37383535677377677,0.291331895535339,0.7574622626382812,0.14999999999999999,0,0.27200000000000002,0.39600000000000002,0,0,0,0,0,0,0,0,0,0,0,0.0098949599586709309,0.0022456055564201061,0.0020783718832880333,0,0.008026360429570438,0.0057908273348416328,0.024021946676662138,0.010921092906402282,0,0.013963164754810064,0.016181651517871896",
  "CL02,Weak,StaticWidth,23,5,1000,0.27046463192830356,0.39923146007504023,0.24358190707165001,0,0.31922680417717614,0.28689175440669962,0.205275337201035,0.188,0,0.0070000000000000001,0.19500000000000001,0.0098709530148658169,0.0020048430867657644,0.0020218276842749743,0,0.0081715249827790746,0.0060202043623920941,0.024002228264920877,0.011166050361729553,0,0.013963164754810064,0.016213015199581536,0.0013389250933188077,0.00044768635637309692,0.00042619650014572052,0,0.0023963973136886399,0.0021026368458532787,0.0011433133968562392,0.0041221343976139344,0,0,0.0041221343976139344",
  "CL02,Weak,Greedy95,23,5,1000,0.27295796376486253,0.3978304740675237,0.24858279303680589,0,0.32383342180168173,0.28870938821895376,0.20633108127395205,0.191,0,0.0070000000000000001,0.19800000000000001,0.0099092332852710914,0.0020170930302864402,0.0020412862728445601,0,0.0082014684411500262,0.0059995314062953114,0.024014394437253551,0.011200198410940963,0,0.013963164754810064,0.016342064222828859,0.00098135229319716772,0.00044491188893321912,0.00019754377996404986,0,0.0017431244750182766,0.0015692938783984152,0.00078932391332413939,0.002449898365647441,0,0,0.002449898365647441",
  "CL02,Weak,P10,23,5,1000,0.27295796376486253,0.3978304740675237,0.24858279303680589,0,0.32383342180168173,0.28870938821895376,0.20633108127395205,0.191,0,0.0070000000000000001,0.19800000000000001,0.0099092332852710914,0.0020170930302864402,0.0020412862728445601,0,0.0082014684411500262,0.0059995314062953114,0.024014394437253551,0.011200198410940963,0,0.013963164754810064,0.016342064222828859,0.00098135229319716772,0.00044491188893321912,0.00019754377996404986,0,0.0017431244750182766,0.0015692938783984152,0.00078932391332413939,0.002449898365647441,0,0,0.002449898365647441",
  "CL02,Weak,Gate_Full0,23,5,1000,0.27466105665997986,0.39453156893849373,0.24755190553098624,0,0.32588407860394575,0.29087309601428452,0.20722599536170935,0.193,0,0.0070000000000000001,0.20000000000000001,0.0098949599586709309,0.0022456055564201061,0.0020783718832880333,0,0.008026360429570438,0.0057908273348416328,0.024021946676662138,0.010921092906402282,0,0.013963164754810064,0.016181651517871896,0,0,0,0,0,0,0,0,0,0,0",
  "CL02,Weak,P10_VisibleStructure,23,5,1000,0.27466105665997986,0.39453156893849373,0.24755190553098624,0,0.32588407860394575,0.29087309601428452,0.20722599536170935,0.193,0,0.0070000000000000001,0.20000000000000001,0.0098949599586709309,0.0022456055564201061,0.0020783718832880333,0,0.008026360429570438,0.0057908273348416328,0.024021946676662138,0.010921092906402282,0,0.013963164754810064,0.016181651517871896,0,0,0,0,0,0,0,0,0,0,0",
  "CL02,Weak,ASA_Balanced,23,5,1000,0.34482151986024334,0.32581025661713037,0.2076188524977973,0,0.35314252274143831,0.29095817133293272,0.39036386550635904,0.154,0,0.096000000000000002,0.24099999999999999,0.0080728188375969196,0.0020995349080580265,0.0018654799751650767,0,0.0054894765213707106,0.0037242810455961465,0.020223782381695719,0.0072136007677189931,0,0.012048616898597498,0.012293336655527096,0.0060648558251822681,0.0015141857632938471,0.0009883928662603248,0,0.0062901720869587233,0.0051044157683460085,0.014312098177474964,0.0096732917134020411,0,0.0091193290412267813,0.012707497018708306",
  "CL02,Weak,AOptimal_RD,23,5,1000,0.35904642364175582,0.32277613770582947,0.20793982679578679,0,0.35781123511623786,0.2917485273538607,0.4275795084551689,0.153,0,0.11899999999999999,0.25900000000000001,0.007277096769679128,0.0019376748299021116,0.0018722765298223858,0,0.0051932198415352345,0.0036770399837606489,0.018291423850077742,0.0075530158246920184,0,0.011477052004880119,0.011763051022985888,0.0069361928477377202,0.0012428305069167121,0.0010001035790581274,0,0.0064873536018184869,0.0051956705466108359,0.016458060876916942,0.0098232630269425494,0,0.010176421746348743,0.013254987540344756",
  "CL02,Weak,Maximin_RD,23,5,1000,0.43784246456638765,0.25471012707974044,0.2017670101764486,0,0.36619101490252004,0.29035194999619596,0.65698442880044694,0.14599999999999999,0,0.23100000000000001,0.35499999999999998,0.0053873116411547574,0.0018742735563144772,0.0018275197204023141,0,0.003313726143871056,0.002395258011239122,0.013605047920955982,0.0042428766187578449,0,0.0077057367187296491,0.0080860611167851305,0.0090897479213014973,0.0020567303269934958,0.0010664243777461864,0,0.0076202884159502901,0.0057322800906961053,0.022045040067311013,0.010719417237233837,0,0.013266499161421599,0.015401695108403238",
  "CL02,Weak,Uncertainty,23,5,1000,0.5091828042188391,0.21456006086637625,0.13324885319489396,0,0.41616725803229271,0.31499765938002761,0.79638349524419683,0.123,0,0.33000000000000002,0.42399999999999999,0.0061373069760526124,0.0028607984896893792,0.0022445850635567739,0,0.0065601923212541382,0.0048571455696203728,0.013803311264327484,0.0083869745046316526,0,0.0076612462886070107,0.010262617664188865,0.011166808050879164,0.002907864409183203,0.0014819434446927645,0,0.0091223186578847284,0.0059377651061868235,0.027341244434442635,0.0098588638897794522,0,0.01479492784334854,0.01649533558604056",
  "CL02,Weak,ExpectedVariance_RD,23,5,1000,0.27597882414449032,0.386666858542489,0.20936168961639709,0,0.31925576920934001,0.29875519832313213,0.2099255049009989,0.156,0,0.002,0.158,0.0096951066402034946,0.0021028131458508174,0.0019877476368888231,0,0.0076279828889437599,0.0055808618265315718,0.023911925130514568,0.010395771836283832,0,0.014046255632633819,0.015543410101956315,0.003291779282741302,0.00052795207762560727,0.00095698823373998937,0,0.0056534590532932635,0.0045741784487336326,0.0038968682723294849,0.0074623512840583089,0,0.0022315868748448891,0.0077650689820693997",
  "CL02,Reference,Random,23,5,1000,0.85328661068694578,0.21722406960136803,0.15764694837274149,0,0.58697307603736804,0.40885861489931857,1.5640281411241508,0.095000000000000001,0,0.67100000000000004,0.73299999999999998,0,0,0,0,0,0,0,0,0,0,0,0.013699848722164992,0.0017507087383387613,0.0021222300170101274,0,0.012912552452131413,0.0083845236053362651,0.032966112850692869,0.011550299104759557,0,0.016230293356018631,0.017812250735835613",
  "CL02,Reference,StaticWidth,23,5,1000,0.49431759806063813,0.40649572456220029,0.22977432029906547,0,0.45734764351890794,0.41011726492969214,0.61548788573331425,0.186,0,0.113,0.28199999999999997,0.013930973807215046,0.0017350343591266775,0.0021183140564953176,0,0.013155820477112558,0.0084705849274715975,0.033408464766683896,0.011783796411083224,0,0.01596530271842319,0.017717587671940919,0.0030862515750682044,0.00010149722777916552,0.00028282319828207487,0,0.0026586223752192756,0.0015536403012773208,0.0077813805460392599,0.0033060444537135205,0,0.005309160685756948,0.0050538640208796217",
  "CL02,Reference,Greedy95,23,5,1000,0.50999838099241424,0.40563180115493902,0.23292255505145026,0,0.46125516276760709,0.41207162320097218,0.65666835700866333,0.17699999999999999,0,0.14199999999999999,0.30399999999999999,0.013703026615355631,0.0017460068108090042,0.002121661941198825,0,0.012913192683120741,0.0083855975282452026,0.032970156848998268,0.011550299104759557,0,0.016230293356018631,0.017812250735835613,0.00010929457032307211,5.0313270829118705e-05,1.8199830624930026e-05,0,5.4059669272694955e-05,0.00013731474407387246,0.00013650929762264901,0,0,0,0",
  "CL02,Reference,P10,23,5,1000,0.50999838099241424,0.40563180115493902,0.23292255505145026,0,0.46125516276760709,0.41207162320097218,0.65666835700866333,0.17699999999999999,0,0.14199999999999999,0.30399999999999999,0.013703026615355631,0.0017460068108090042,0.002121661941198825,0,0.012913192683120741,0.0083855975282452026,0.032970156848998268,0.011550299104759557,0,0.016230293356018631,0.017812250735835613,0.00010929457032307211,5.0313270829118705e-05,1.8199830624930026e-05,0,5.4059669272694955e-05,0.00013731474407387246,0.00013650929762264901,0,0,0,0",
  "CL02,Reference,Gate_Full0,23,5,1000,0.50988908642209108,0.40558148788410991,0.23290435522082534,0,0.4612011030983344,0.41193430845689827,0.65653184771104067,0.17699999999999999,0,0.14199999999999999,0.30399999999999999,0.013699848722164992,0.0017507087383387613,0.0021222300170101274,0,0.012912552452131413,0.0083845236053362651,0.032966112850692869,0.011550299104759557,0,0.016230293356018631,0.017812250735835613,0,0,0,0,0,0,0,0,0,0,0",
  "CL02,Reference,P10_VisibleStructure,23,5,1000,0.50952195820157775,0.40546562807969272,0.23286994055428178,0,0.4602710949354335,0.41162497435463136,0.65666980531466834,0.17599999999999999,0,0.14199999999999999,0.30299999999999999,0.013684743294245716,0.0017612269569234349,0.0021231718269940584,0,0.01286436482587453,0.0083778228227410663,0.03296962679371019,0.011513972883916809,0,0.016230293356018631,0.01775993849694912,0.00040123796735052144,8.1997658028197504e-05,3.4414666543545746e-05,0,0.001003107570916015,0.00033768922252432434,0.00013751412993872039,0.001,0,0,0.001",
  "CL02,Reference,ASA_Balanced,23,5,1000,0.68423585828901767,0.30615030322148384,0.20650629586534022,0,0.53807301552339115,0.40423696098075579,1.110397598362906,0.113,0,0.41999999999999998,0.51100000000000001,0.0104618306778243,0.0021090491150914398,0.0019432330891628502,0,0.0087562983177078123,0.0055647377918228158,0.025598303505456541,0.0069082359342833482,0,0.014078252632951193,0.013889165162417392,0.01046453793492845,0.0014229844851624831,0.00093919293166164685,0,0.010331744237382224,0.0076672742312486487,0.025010973620414493,0.010488756552328501,0,0.014728643282153757,0.016199179405556732",
  "CL02,Reference,AOptimal_RD,23,5,1000,0.68271692028264053,0.30918440848417544,0.20719718298202774,0,0.536495446535592,0.40896073461405819,1.1026945796982714,0.114,0,0.437,0.52900000000000003,0.010201009306842349,0.0017458816948485924,0.0019430787449238212,0,0.0086265109351128973,0.005569772052943755,0.024734618760576345,0.0075296544207351041,0,0.013690559938564655,0.013585601516626659,0.010534122772520145,0.00100209046134336,0.00093475323434575848,0,0.010624900320546195,0.0073925664174945777,0.025081855521998653,0.010542397362182009,0,0.015303895229947479,0.016512045531903299",
  "CL02,Reference,Maximin_RD,23,5,1000,0.81765743471715302,0.23636824920766358,0.20033494548321451,0,0.57477303115507217,0.4061498618243386,1.4720494111720483,0.095000000000000001,0,0.63300000000000001,0.69599999999999995,0.0080780587874935816,0.0016185767640519012,0.0019148387760835482,0,0.0061463893212233972,0.0039327256038791687,0.019882321778052728,0.0046927627280762899,0,0.0099325049536687707,0.0098857841736874237,0.01335831462381965,0.0012770058559122318,0.00099243011681148527,0,0.012547623577417446,0.0084601084113335411,0.03224758288567308,0.011108528228320771,0,0.016253712904539169,0.017794736655894983",
  "CL02,Reference,Uncertainty,23,5,1000,1.0172344191723701,0.16812774733878266,0.094351750892398431,0,0.80401097666241339,0.41036965349111687,1.8373226273635803,0.079000000000000001,0,0.73599999999999999,0.78400000000000003,0.010417940557648084,0.0027187063792957137,0.002511870240449101,0,0.011381242945673399,0.0077443996851303291,0.024457679273176314,0.0083554661039234555,0,0.011085932432497407,0.01133699817092371,0.015694781808791958,0.0023517159242062349,0.0014919066060424676,0,0.014896756367826402,0.0077477653536547333,0.038212133591657566,0.011068808360366464,0,0.01610662669286848,0.017490165977082833",
  "CL02,Reference,ExpectedVariance_RD,23,5,1000,0.46749234409455681,0.39525342370292826,0.20662474592664373,0,0.46106919556522125,0.41865383914371157,0.52275399757473762,0.17100000000000001,0,0.021000000000000001,0.191,0.014244122426640835,0.0018673549178820558,0.0021025600396577444,0,0.012568020320760322,0.0088143479593435752,0.03468508100974068,0.011329269718404287,0,0.015090650341444127,0.017220119991815754,0.0063404347067449116,0.0003559052021612251,0.00079064307850879349,0,0.0069425572749931613,0.0055355371447654688,0.014668193279451144,0.0080017515600040983,0,0.010792380436005557,0.011932031401792966",
  "CL02,Strong,Random,23,5,1000,1.2457048205621806,0.22095850558228253,0.17210192377322989,0,0.89075345740653933,0.49871730807491765,2.3476436962050848,0.029999999999999999,0,0.85999999999999999,0.875,0,0,0,0,0,0,0,0,0,0,0,0.017264995394990722,0.0016314310027326394,0.0018251797431379343,0,0.014069230941365727,0.0095181254018356296,0.042696806555758901,0.0082318748632230661,0,0.016620807779745582,0.016287918722055813",
  "CL02,Strong,StaticWidth,23,5,1000,0.82066688097130136,0.3770241038307558,0.22346938965380145,0,0.71684886723879393,0.48369264843211873,1.2614591272429914,0.085000000000000006,0,0.442,0.49399999999999999,0.017631604814999844,0.0016151809241425009,0.0018413874078569232,0,0.014282390388221929,0.0097415158454244588,0.043574759105575005,0.0084880531953473917,0,0.016599745526710692,0.016434996474265186,0.006497553238624677,6.9496154377086608e-05,0.0003228998250839722,0,0.0045025857802618125,0.0022063875677877142,0.016005251356829567,0.0029933192211924141,0,0.0083510921884949116,0.0080895884593371898",
  "CL02,Strong,Greedy95,23,5,1000,0.88157392167289794,0.37592723053267563,0.22907461803046814,0,0.75490849553159367,0.48745221630088253,1.4023610531862176,0.078,0,0.51500000000000001,0.56200000000000006,0.017264995394990722,0.0016314310027326394,0.0018251797431379343,0,0.014069230941365727,0.0095181254018356296,0.042696806555758901,0.0082318748632230661,0,0.016620807779745582,0.016287918722055813,0,0,0,0,0,0,0,0,0,0,0",
  "CL02,Strong,P10,23,5,1000,0.88157392167289794,0.37592723053267563,0.22907461803046814,0,0.75490849553159367,0.48745221630088253,1.4023610531862176,0.078,0,0.51500000000000001,0.56200000000000006,0.017264995394990722,0.0016314310027326394,0.0018251797431379343,0,0.014069230941365727,0.0095181254018356296,0.042696806555758901,0.0082318748632230661,0,0.016620807779745582,0.016287918722055813,0,0,0,0,0,0,0,0,0,0,0",
  "CL02,Strong,Gate_Full0,23,5,1000,0.88157392167289794,0.37592723053267563,0.22907461803046814,0,0.75490849553159367,0.48745221630088253,1.4023610531862176,0.078,0,0.51500000000000001,0.56200000000000006,0.017264995394990722,0.0016314310027326394,0.0018251797431379343,0,0.014069230941365727,0.0095181254018356296,0.042696806555758901,0.0082318748632230661,0,0.016620807779745582,0.016287918722055813,0,0,0,0,0,0,0,0,0,0,0",
  "CL02,Strong,P10_VisibleStructure,23,5,1000,0.88157392167289794,0.37592723053267563,0.22907461803046814,0,0.75490849553159367,0.48745221630088253,1.4023610531862176,0.078,0,0.51500000000000001,0.56200000000000006,0.017264995394990722,0.0016314310027326394,0.0018251797431379343,0,0.014069230941365727,0.0095181254018356296,0.042696806555758901,0.0082318748632230661,0,0.016620807779745582,0.016287918722055813,0,0,0,0,0,0,0,0,0,0,0",
  "CL02,Strong,ASA_Balanced,23,5,1000,1.0675117444743036,0.26542104479123751,0.20554465637558461,0,0.83107732281488167,0.48618650123580659,1.8852714093722227,0.035999999999999997,0,0.75700000000000001,0.77700000000000002,0.012797552959060227,0.0016528556722206133,0.0017018028349934115,0,0.0091648295468944891,0.0058245396031787041,0.031928745359115558,0.003997496714192519,0,0.011336644985158505,0.011158876310835269,0.01472762400018696,0.00098765369068308539,0.00097481497278118238,0,0.013010179403382947,0.0080618932664649149,0.035762706446304256,0.0081426225690684143,0,0.015801445683407758,0.015330036203806239",
  "CL02,Strong,AOptimal_RD,23,5,1000,1.0163686345328666,0.28305163369557246,0.20741474935728757,0,0.81466523990747652,0.48777670860279876,1.7466639550883247,0.041000000000000002,0,0.74099999999999999,0.76500000000000001,0.013157081493424596,0.0014037761857800745,0.0017209886225582802,0,0.0098226954705757461,0.006408637361642734,0.032786647345590815,0.0043471712524235685,0,0.011703673610280491,0.011663448719655608,0.014050371456643822,0.00083615821268687304,0.00089125203227110499,0,0.012246373164752938,0.0076183465427272857,0.034527379860052151,0.0077259750640738343,0,0.015974328755199049,0.015428189428090032",
  "CL02,Strong,Maximin_RD,23,5,1000,1.1853504569125104,0.23119621168065238,0.20204555168001218,0,0.87412039826220866,0.49138207537088496,2.1905488971044376,0.034000000000000002,0,0.85299999999999998,0.871,0.010905906108791167,0.0013152813275443965,0.0016829156214401601,0,0.0070474732463456325,0.0042649836220568452,0.027640051781292096,0.0040000000000000001,0,0.008063250958268384,0.00812711818851246,0.016687047060556733,0.001164430512178515,0.00096320067646754473,0,0.013958249743422826,0.0090009354393177487,0.041072179919875947,0.0081320434166407482,0,0.01661421174874186,0.016241391035954487",
  "CL02,Strong,Uncertainty,23,5,1000,1.6823792970406826,0.13154478095255717,0.063039964631796674,0,1.3870365121277586,0.44160084348943973,3.2185005355048495,0.017000000000000001,0,0.94599999999999995,0.95699999999999996,0.014600837559251914,0.0017737380483063914,0.0020607915966058183,0,0.013875538350473464,0.010404476159621137,0.03679557607101238,0.0049855647479353686,0,0.010616812926519744,0.010458746836279448,0.017648302586936868,0.0015160734040777783,0.0013877255663891804,0,0.014770661627054617,0.0080249581280815285,0.044837051462918588,0.0079587902562099442,0,0.016046697370378008,0.015913146396241952",
  "CL02,Strong,ExpectedVariance_RD,23,5,1000,0.6802145742030391,0.35526942426451152,0.19137936834198643,0,0.68882637924029866,0.47533665377629464,0.87648068959252379,0.088999999999999996,0,0.14599999999999999,0.23000000000000001,0.017813390249017035,0.0018792927144950745,0.0018135167901301001,0,0.014153896871639322,0.010635324519295964,0.045768824850072574,0.0088088930403653204,0,0.014711234496819783,0.015786837055731723,0.012715148512006936,0.00049148066096439084,0.00086844726621141657,0,0.0094603708604379128,0.0055655480413552613,0.032026659061080938,0.006238422710743311,0,0.016404514869635983,0.0163107952608707",
  "CL02,ReverseClinical,Random,23,5,1000,0.47522106401056224,0.21758546131154013,0.18235581843257226,0,0.4412588514727992,0.41702990033428411,0.56737444022460337,0.441,0,0.078,0.495,0,0,0,0,0,0,0,0,0,0,0,0.005719576860251558,0.0024023544855213113,0.0018430089750733878,0,0.008229709952492989,0.0075741033129285949,0.0095349240058092977,0.012546769361928251,0,0.0084845735301185294,0.012651484500249766",
  "CL02,ReverseClinical,StaticWidth,23,5,1000,0.54105795980557436,0.30874120477057959,0.22746474610845061,0,0.62940098558966906,0.50070213277350517,0.49307076105354891,0.70799999999999996,0,0,0.70799999999999996,0.0067166653701411288,0.0018969563146491045,0.0014885180429225723,0,0.0097862551396916166,0.0094959390385650523,0.010332035267400444,0.016673001798985961,0,0.0084845735301185294,0.017433729805607718,0.0039353142883544216,0.00090071888426980138,0.0007219188624706447,0,0.0070809786623460963,0.0067356170598058028,0.0036666937838129069,0.014002395047529086,0,0,0.014002395047529086",
  "CL02,ReverseClinical,Greedy95,23,5,1000,0.53887094286846537,0.30600776940668661,0.23451931394041478,0,0.60672707205565624,0.51591989863412169,0.49396585791561826,0.69599999999999995,0,0,0.69599999999999995,0.0067131416848637765,0.0018212628415599824,0.0016817728534416533,0,0.0097487759674939958,0.0094006944895964912,0.010217194562348299,0.016499916583039058,0,0.0084845735301185294,0.016937706039658555,0.0037871312563497791,0.00095430237113539951,0.000470703953227409,0,0.0063664875077761992,0.0059228486314282592,0.0033762713824512839,0.012117170702182331,0,0,0.012117170702182331",
  "CL02,ReverseClinical,P10,23,5,1000,0.53887094286846537,0.30600776940668661,0.23451931394041478,0,0.60672707205565624,0.51591989863412169,0.49396585791561826,0.69599999999999995,0,0,0.69599999999999995,0.0067131416848637765,0.0018212628415599824,0.0016817728534416533,0,0.0097487759674939958,0.0094006944895964912,0.010217194562348299,0.016499916583039058,0,0.0084845735301185294,0.016937706039658555,0.0037871312563497791,0.00095430237113539951,0.000470703953227409,0,0.0063664875077761992,0.0059228486314282592,0.0033762713824512839,0.012117170702182331,0,0,0.012117170702182331",
  "CL02,ReverseClinical,Gate_Full0,23,5,1000,0.50268757146493304,0.27834375309613985,0.22534053416477881,0,0.5395079777682299,0.48671804626147352,0.48183669036509552,0.58499999999999996,0,0,0.58499999999999996,0.005719576860251558,0.0024023544855213113,0.0018430089750733878,0,0.008229709952492989,0.0075741033129285949,0.0095349240058092977,0.012546769361928251,0,0.0084845735301185294,0.012651484500249766,0,0,0,0,0,0,0,0,0,0,0",
  "CL02,ReverseClinical,P10_VisibleStructure,23,5,1000,0.47124510413499476,0.26959353372274825,0.22253589199395099,0,0.48245226975030975,0.4541514164380086,0.47713162621666605,0.52500000000000002,0,0,0.52500000000000002,0.0046320801201465275,0.002481545272636148,0.0018774663495358405,0,0.0062966870556880397,0.005892764723206427,0.0092437980994062013,0.010538266226237361,0,0.0084845735301185294,0.010354091326968641,0.0033176972383910813,0.0007240961916022559,0.00031210455475781982,0,0.0057258364158026603,0.0050062591347565955,0.0021487033275406527,0.0075137511574749705,0,0,0.0075137511574749705",
  "CL02,ReverseClinical,ASA_Balanced,23,5,1000,0.44459753442444822,0.25423756936140524,0.20045054795102993,0,0.4455235705220616,0.41387775447228997,0.47439127827899308,0.45600000000000002,0,0.002,0.45800000000000002,0.0035862770648176201,0.0018738815965427078,0.0010473747825708723,0,0.0032024786682936079,0.0024922123979170359,0.0090919824081107589,0.0053669175327932701,0,0.0083841692667964603,0.0070484523606732762,0.0046523856989394846,0.00090497332412501936,0.0010687264931921717,0,0.0078644721865184612,0.00763818745469235,0.003636322456075152,0.012268231718936087,0,0.0014135055705578234,0.012289101758144166",
  "CL02,ReverseClinical,AOptimal_RD,23,5,1000,0.44465826476386899,0.25413668529389594,0.20040499082832189,0,0.44556785842587621,0.41387818080359229,0.4745287550621386,0.45600000000000002,0,0.002,0.45800000000000002,0.0035869162919285836,0.0018780957789145103,0.0010471698365795664,0,0.0032023013782387331,0.0024921886677307212,0.0090961552807284247,0.0053669175327932701,0,0.0083841692667964603,0.0070484523606732762,0.004651685726718988,0.00090564358705683015,0.0010705502714751687,0,0.0078628126194280057,0.0076381188181375813,0.0036284246111532095,0.012268231718936087,0,0.0014135055705578234,0.012289101758144166",
  "CL02,ReverseClinical,Maximin_RD,23,5,1000,0.45129802844666977,0.24903248554893395,0.20015459427125123,0,0.44606985293400803,0.41333156753739986,0.49449266486860138,0.45500000000000002,0,0.017999999999999999,0.47099999999999997,0.0033537504441921357,0.0017086369695107158,0.0010300718098828557,0,0.0030057961697030401,0.0023117848864209509,0.008346727860719029,0.0050823055624224156,0,0.0079033197115175886,0.0064393684057883717,0.0048846403716219953,0.0012139342702414495,0.0010827847439562632,0,0.0079584540281118273,0.0076488866830947792,0.0058180504785100978,0.012216760996649204,0,0.0042063872496114398,0.012130587419871768",
  "CL02,ReverseClinical,Uncertainty,23,5,1000,0.50154354235213217,0.21892324903720037,0.16672671479690687,0,0.49207199822278735,0.4173162800179786,0.59524234881563043,0.437,0,0.091999999999999998,0.503,0.0044236819329783496,0.0019471272248792776,0.0010719619779465191,0,0.0075992443843321119,0.0072802482377224177,0.0068039591221698489,0.012575457929719385,0,0.0048813756081485709,0.012573547394991363,0.0066581256831998127,0.0023333480148204503,0.0014894264571500991,0,0.010063486971926022,0.010086600393060342,0.011475841182511038,0.01511040450564856,0,0.0091443763931511289,0.015149439115211676",
  "CL02,ReverseClinical,ExpectedVariance_RD,23,5,1000,0.53851768490920371,0.30672536834993464,0.22348803203065529,0,0.62165208515434123,0.49638361120687702,0.49751735836639271,0.68999999999999995,0,0,0.68999999999999995,0.006644019204803433,0.0018835566462715794,0.0014370547974715223,0,0.0097464077609303139,0.0091883752435403393,0.010273953882426563,0.016530948922317566,0,0.0084845735301185294,0.017299545493286068,0.0041220049678328706,0.00092392876997847082,0.00085958899984504725,0,0.0075499208133107442,0.0071766716944966467,0.0037314964583194284,0.014635203763159198,0,0,0.014635203763159198",
  "CL02,ReverseEvent,Random,23,5,1000,0.20232260887323339,0.2171929077242887,0.15645119114502676,0,0.14301054232591276,0.080544042780870656,0.38341324151291678,0.0080000000000000002,0,0.043999999999999997,0.050999999999999997,0,0,0,0,0,0,0,0,0,0,0,0.0044580218064563248,0.0017172048487498609,0.0021069884983210734,0,0.0027632907321303748,0.0021875268659115829,0.010943883667236642,0.0022315868748448891,0,0.0061998740663370281,0.0064889217984273866",
  "CL02,ReverseEvent,StaticWidth,23,5,1000,0.10605986514968918,0.40684238340074191,0.23804323936757618,0,0.10268628034988649,0.089564302901182058,0.12592901219799901,0.0030000000000000001,0,0.0040000000000000001,0.0070000000000000001,0.0044873981632989187,0.0016866594382628369,0.0021121716829795062,0,0.0027985995931532883,0.0021762659688306703,0.011000672912444442,0.0022315868748448891,0,0.0061998740663370281,0.0064889217984273866,0.0003114583176319363,0.00012504997383171561,0.00023235208585367431,0,0.00042958030311463879,0.00034714582475663385,0.00056808007119304343,0,0,0,0",
  "CL02,ReverseEvent,Greedy95,23,5,1000,0.10815798929122906,0.40620778847934513,0.24032293683767336,0,0.10471150660402286,0.0906115944081161,0.12915086686154825,0.0030000000000000001,0,0.0040000000000000001,0.0070000000000000001,0.0044577923320238471,0.0016975521531215165,0.0021051645455251885,0,0.0027656307213683794,0.0021919652213268051,0.010944002810428035,0.0022315868748448891,0,0.0061998740663370281,0.0064889217984273866,8.01039279278035e-05,0.00010486022179846464,4.2454975453343259e-05,0,0.00012033354860286901,0.00013039766441563515,1.3761617598153153e-05,0,0,0,0",
  "CL02,ReverseEvent,P10,23,5,1000,0.10815798929122906,0.40620778847934513,0.24032293683767336,0,0.10471150660402286,0.0906115944081161,0.12915086686154825,0.0030000000000000001,0,0.0040000000000000001,0.0070000000000000001,0.0044577923320238471,0.0016975521531215165,0.0021051645455251885,0,0.0027656307213683794,0.0021919652213268051,0.010944002810428035,0.0022315868748448891,0,0.0061998740663370281,0.0064889217984273866,8.01039279278035e-05,0.00010486022179846464,4.2454975453343259e-05,0,0.00012033354860286901,0.00013039766441563515,1.3761617598153153e-05,0,0,0,0",
  "CL02,ReverseEvent,Gate_Full0,23,5,1000,0.108202900863136,0.40600115889406851,0.24026640946556616,0,0.10473163523087152,0.090730951390587219,0.12914611596794923,0.0030000000000000001,0,0.0040000000000000001,0.0070000000000000001,0.0044580218064563248,0.0017172048487498609,0.0021069884983210734,0,0.0027632907321303748,0.0021875268659115829,0.010943883667236642,0.0022315868748448891,0,0.0061998740663370281,0.0064889217984273866,0,0,0,0,0,0,0,0,0,0,0",
  "CL02,ReverseEvent,P10_VisibleStructure,23,5,1000,0.108202900863136,0.40600115889406851,0.24026640946556616,0,0.10473163523087152,0.090730951390587219,0.12914611596794923,0.0030000000000000001,0,0.0040000000000000001,0.0070000000000000001,0.0044580218064563248,0.0017172048487498609,0.0021069884983210734,0,0.0027632907321303748,0.0021875268659115829,0.010943883667236642,0.0022315868748448891,0,0.0061998740663370281,0.0064889217984273866,0,0,0,0,0,0,0,0,0,0,0",
  "CL02,ReverseEvent,ASA_Balanced,23,5,1000,0.15030612462570675,0.30752086720684707,0.20985788228212202,0,0.13014253013391144,0.081549075458458437,0.2392267682847504,0.0060000000000000001,0,0.029000000000000001,0.034000000000000002,0.0029582013241788896,0.0021034295206436493,0.0020083748156962309,0,0.0015230165055342519,0.0011254812880208385,0.0075962077769779063,0.0014135055705578234,0,0.003845749574502972,0.0040899544896890634,0.0039523481525030324,0.0014769838230104955,0.00092594361091309445,0,0.0023611508893794783,0.0019256056209409572,0.0097189356797740614,0.001730316154346943,0,0.0051382294033452229,0.0053197085727790857",
  "CL02,ReverseEvent,AOptimal_RD,23,5,1000,0.13547047771856729,0.31626082824809909,0.21098920872158378,0,0.12849107081746583,0.082394781431868139,0.19552558090636793,0.0060000000000000001,0,0.028000000000000001,0.033000000000000002,0.0029819928016198757,0.0016903253417300717,0.0020229754261419115,0,0.0015950617655557029,0.0012582154057771374,0.007500747250041971,0.0014135055705578234,0,0.0039698563903193982,0.0042063872496114398,0.0039161349826814153,0.00097485130327731612,0.00092323529254480718,0,0.002335030040831485,0.0018459887475970711,0.0096566316098517738,0.001730316154346943,0,0.0050447447358067041,0.0052298519435402145",
  "CL02,ReverseEvent,Maximin_RD,23,5,1000,0.18805856247493383,0.23969021309934074,0.20236836773927186,0,0.14011878184189211,0.081358982846952838,0.34269792273595651,0.0070000000000000001,0,0.041000000000000002,0.047,0.0019702020967857048,0.0016751801233332356,0.001997226288651796,0,0.0010200206886382846,0.0008553621215256187,0.005068875447310872,0.001,0,0.0022351724756707247,0.0024474456051136232,0.0042036814326828981,0.0014038506849255977,0.00098821606882137426,0,0.0026422305372248516,0.0020845959774241588,0.010216427049712127,0.001996994739098726,0,0.0059721576223896395,0.0061998740663370281",
  "CL02,ReverseEvent,Uncertainty,23,5,1000,0.154495800420129,0.25316132803149505,0.15497227250977547,0,0.13876330408402393,0.09812161729254662,0.22660247988381649,0.0030000000000000001,0,0.051999999999999998,0.055,0.0030690728010681376,0.0025910974303346903,0.0021274885009814372,0,0.0024928506539278854,0.0021836004072228739,0.0074270326856347444,0.0022315868748448891,0,0.0028185003005044978,0.0034635236387234314,0.0045439954871334606,0.0023742576002326529,0.0012826235251378478,0,0.0026242903716287309,0.0028942679221879973,0.010965996118923429,0.0014149211999266963,0,0.0067632641336666521,0.0069096847788986549",
  "CL02,ReverseEvent,ExpectedVariance_RD,23,5,1000,0.098447368737743929,0.39484066355180952,0.20984509872951071,0,0.10515419370172166,0.078973390934162196,0.11121452157734792,0.0030000000000000001,0,0.001,0.0040000000000000001,0.0044707355047499545,0.0018008174422287848,0.002026591539540028,0,0.002767968126392014,0.0019331531715737157,0.011171675703869217,0.0022315868748448891,0,0.0064181143797997402,0.0066959566781630122,0.0018042143306996506,0.00034470010729400829,0.00082847677686476271,0,0.002009715569112387,0.0017632223574066352,0.0038127943152686783,0,0,0.0022351724756707247,0.0022351724756707247"
),collapse="\n"),stringsAsFactors=FALSE,check.names=FALSE)

cohort_tables <- function(inputs,cohorts){
 x <- inputs[[1]]; y <- inputs[[2]]; z <- inputs[[3]]
 a <- (x$Fuga_unificado%in%"0" | (x$Fuga_unificado%in%"1"&x$grado_fuga%in%c("A","B","C"))) & !is.na(x$asa)
 b <- y$Colon_Rectum%in%"2"
 u1 <- x$Fuga_unificado%in%"1" & is.na(x$grado_fuga)
 u3 <- z$AL_GradeABC%in%c("B","C")&z$AL_subtype=="0"
 need(all(c(sum(u1),sum(u3))==c(18,22))&&all(!is.na(y$DM[b])),"Uncertainty sets or DM coding differ")
 ages <- list(x$edad[a],y$Age[b],z$age)
 gr <- list(x$grado_fuga[a],y$AL_grade[b],ifelse(z$AL_subtype=="0","",z$AL_GradeABC))
 X <- c(lapply(cohorts,"[[","X"),list(cbind(as.numeric(z$age)>=70,z$sex_coding=="1",z$ASA=="3")*1L))
 dm <- c(NA_integer_,sum(y$DM[b]=="1"),sum(z$DM=="1"))
 Y <- lapply(gr,function(v)v%in%c("B","C"))
 out <- do.call(rbind,lapply(1:3,function(j){
   q <- quantile(as.numeric(ages[[j]]),probs=c(.25,.5,.75),names=FALSE)
   data.frame(Cohort=paste0("CL0",j),Source=nrow(inputs[[j]]),Excluded=nrow(inputs[[j]])-nrow(X[[j]]),
      Included=nrow(X[[j]]),AgeQ1=q[1],AgeMedian=q[2],AgeQ3=q[3],Age70=sum(X[[j]][,1]),Male=sum(X[[j]][,2]),
      HighASA=sum(X[[j]][,3]),Diabetes=dm[j],GradeB=sum(gr[[j]]%in%"B"),GradeC=sum(gr[[j]]%in%"C"),
      BC=sum(Y[[j]]),BCHighASA=sum(Y[[j]]*X[[j]][,3]),Uncertain=c(sum(u1),0L,sum(u3))[j],
      SourceAssessmentN=c(sum(a)+sum(u1),sum(b),nrow(z))[j])
 }))
 need(all(out$GradeB+out$GradeC==out$BC) && all(out$BCHighASA<=out$HighASA) &&
      all(out$BCHighASA<=out$BC) && all(out$AgeQ1<=out$AgeMedian & out$AgeMedian<=out$AgeQ3) &&
      all(out$Included==c(2369,771,2035)) && all(out$BC==c(126,40,133)), "Table 1 mismatch")
 rd <- do.call(rbind,lapply(1:3,function(i){
   n <- colSums(X[[i]]);m <- nrow(X[[i]])-n;e <- colSums(X[[i]]*Y[[i]]);f <- sum(Y[[i]])-e
   data.frame(Cohort=out$Cohort[i],Factor=c("Age70","Male","HighASA"),Events1=e,N1=n,Events0=f,N0=m,RDpp=100*(e/n-f/m))
 }))
 # Only aggregate diagnostics leave the source workbook. Record identifiers need not be person identifiers.
 fullyMapped <- "id_registro"%in%names(x) && ncol(x)==248L
 naID <- uniqueID <- duplicatedContent <- NA_integer_
 if(fullyMapped){
    id <- trimws(as.character(x$id_registro))
    naID <- sum(is.na(id)|id=="")
    uniqueID <- length(unique(id[!is.na(id)&id!=""]))
    duplicatedContent <- sum(duplicated(x[,setdiff(names(x),"id_registro"),drop=FALSE]))
    need(naID==0 && uniqueID==2389 && duplicatedContent==0,"CL01 source record check differs")
 }
 need(sum(!a)==sum(is.na(x$Fuga_unificado))+sum(is.na(x$asa))+sum(u1),"CL01 exclusions differ")
 audit <- data.frame(Cohort="CL01",SourceArticlePatients=2388L,WorkbookRows=nrow(x),
    AllFieldsChecked=fullyMapped,MissingRecordID=naID,DistinctRecordIDs=uniqueID,
    IdenticalRowsExcludingID=duplicatedContent,UnknownFlag=sum(is.na(x$Fuga_unificado)),
    KnownFlag=sum(!is.na(x$Fuga_unificado)),UnresolvedGrade=sum(u1),NoASA=sum(is.na(x$asa)),
    Included=sum(a),PersonLinkage="Unverified")
 list(Table1=out,SourceRecords=audit,ReferenceRD=rd)
}

# Regenerate training, screen, and second grid from cohort templates.
# Base R >= 4.1. No patient-level record or device path is saved.
# full=FALSE runs a small test of this pipeline, not a study estimate.
regenerate_grids <- function(cohorts, output_dir, full=FALSE) {
 stopifnot(length(cohorts)==2L, is.logical(full),length(full)==1L,!is.na(full))
 names(cohorts) <- c("CL01","CL02")
 old_kind <- RNGkind()
 had_seed <- exists(".Random.seed", envir=.GlobalEnv, inherits=FALSE)
 if(had_seed) old_seed <- get(".Random.seed", envir=.GlobalEnv, inherits=FALSE)
 on.exit({
   do.call(RNGkind, as.list(old_kind))
   if (had_seed) assign(".Random.seed",old_seed,envir=.GlobalEnv) else
     if (exists(".Random.seed", envir=.GlobalEnv, inherits=FALSE)) rm(list=".Random.seed",envir=.GlobalEnv)
 }, add=TRUE)
 mode <- if(full)"Full" else "Smoke"
 stopifnot(dir.exists(output_dir))
 mm0 <- data.frame(Mechanism=c("Random","Clinical","Event","Weak","Reference","Strong","ReverseClinical","ReverseEvent"),
   Age=c(1,2,1,sqrt(2),2,3,.5,2), ASA=c(1,3,1,sqrt(3),3,5,1/3,3),
   Event=c(1,1,6,sqrt(6),6,10,6,1/6),stringsAsFactors=FALSE)
 mm <- mm0$Mechanism
 # Only eight counts per template are needed to allocate the synthetic population.
 templates <- lapply(cohorts,function(a){
    x <- a$X; y <- a$Y
    stopifnot(is.matrix(x),ncol(x)==3L,nrow(x)==length(y),all(x%in%0:1),all(y%in%0:1),length(unique(y))==2L)
    matrix(tabulate(1L+x[,1]+2L*x[,2]+4L*y,8),4,2)
 })
 R <- if(full)100L else 8L
 B <- 8L*R
 pct <- 20
bind <- function(x) do.call(rbind,x)
must <- function(ok,msg="计算校验失败") if(!isTRUE(ok)) stop(msg,call.=FALSE)
greedy <- function(Z,n1,n0,w,tie,rho=.95){
 H <- nrow(Z)
 stopifnot(H>0,ncol(Z)==3,all(Z%in%0:1),all(n1>0),all(n0>0),length(w)==H,
           all(w>0),length(tie)==H,!anyDuplicated(tie),rho>0,rho<=1)
 D <- (sweep(Z,2,n1,"/")+sweep(1-Z,2,n0,"/"))*w
 R <- sweep(D,2,colSums(D),"/")
 top <- cumsum(sort(rowMeans(R),decreasing=TRUE))
 left <- seq_len(H); ix <- integer(H); gain <- numeric(3); ratio <- numeric(H)
 for(k in seq_len(H)){
   a <- sweep(R[left,,drop=FALSE],2,gain,"+")
   av <- rowMeans(a); low <- pmin(a[,1],a[,2],a[,3])
   ok <- which(av/top[k]>=rho-1e-11)
   if(!length(ok)) stop("无满足约束的下一条")
   u <- ok[order(-round(low[ok],12),-round(av[ok],12),tie[left[ok]])[1]]
   ix[k] <- left[u]; gain <- a[u,]; ratio[k] <- av[u]/top[k]; left <- left[-u]
 }
 stopifnot(all(sort(ix)==seq_len(H)),min(ratio)>=rho-1e-10,max(ratio)<=1+1e-10,all(abs(gain-1)<1e-10))
 ix
}
# 遮蔽生成器可用结局，核查排序器不可用。一次生成共享前缀。
masker <- function(X,Y,weights,mech){
 ids <- which(weights>0)
 odds <- weights[ids]*mech$Age^X[ids,1]*mech$ASA^X[ids,3]*mech$Event^Y[ids]
 ids[order(-log(runif(length(ids)))/odds)]
}
environment(greedy) <- baseenv()
environment(masker) <- asNamespace("stats")
# 以8个联合暴露格子的可见人数和事件数拟合。主效应岭逻辑回归，截距不惩罚，三个斜率惩罚系数1。
# 按批次并行求解4维Newton方程。独立标量优化抽查。
ridge <- function(n,y,X){
 D <- cbind(1,X)
 nrow0 <- nrow(n)
 beta <- cbind(qlogis(rowSums(y)/rowSums(n)),matrix(0,nrow0,3))
 for(it in 1:35){
   p <- plogis(beta%*%t(D))
   grad <- (y-n*p)%*%D
   grad[,2:4] <- grad[,2:4]-beta[,2:4]
   if(max(abs(grad))<1e-7)break
   h <- n*p*(1-p)
   A <- vector("list",16)
   for(j in 1:4)for(k in j:4) A[[4*(j-1)+k]] <- drop(h%*%(D[,j]*D[,k]))+as.numeric(j==k && j!=1)
   for(j in 1:3)for(k in (j+1):4){
     mult <- A[[4*(j-1)+k]]/A[[5*j-4]]
     grad[,k] <- grad[,k]-mult*grad[,j]
     for(l in k:4) A[[4*(k-1)+l]] <- A[[4*(k-1)+l]]-mult*A[[4*(j-1)+l]]
   }
   for(j in 4:1){
     if(j<4)for(k in (j+1):4)grad[,j] <- grad[,j]-A[[4*(j-1)+k]]*grad[,k]
     grad[,j] <- grad[,j]/A[[5*j-4]]
   }
   beta <- beta+grad/pmax(1,abs(grad[,1]),abs(grad[,2]),abs(grad[,3]),abs(grad[,4]))
 }
 if(it==35)stop("岭回归未收敛")
 ref <- optim(rep(0,4),function(b){
    eta <- drop(D%*%b)
    sum(n[1,]*log1p(exp(eta))-y[1,]*eta)+sum(b[-1]^2)/2
 },method="BFGS",control=list(reltol=1e-13,maxit=500))
 if(ref$convergence!=0 || max(abs(plogis(D%*%ref$par)-p[1,]))>1e-4) stop("独立岭回归复核失败")
 p
}
environment(ridge) <- asNamespace("stats")
# 估计接口不含隐藏结局、真实效应或机制。分层按Core3交叉8格，收缩强度固定20。
predictOnly <- function(n,y,X,fit){
 if(any(y<0|n<y) || any(rowSums(y)<=0 | rowSums(y)>=rowSums(n)))stop("可见数据异常")
 r <- rowSums(y)/rowSums(n)
 raw <- y/pmax(n,1)
 raw[n==0] <- (n*0+r)[n==0]
 list(Midpoint=n*0+.5,Rate=n*0+r,Stratum=raw,Shrinkage=(y+20*r)/(n+20),Ridge=fit(n,y,X))
}
environment(predictOnly) <- baseenv()
path <- function(mode,head0,after,cc,ww,lo,hi,den,ref,H,reveal=NULL,rho=0){
 heads <- head0; I <- seq_len(B); ord <- matrix(0L,B,H)
 a <- b <- c0 <- numeric(B)
 gg <- mode=="Greedy"
 if(!gg){
  state <- as.matrix(expand.grid(rep(list(0:3),3)))
  if(mode=="Active") sc <- ww%*%t(1*(state>0)) else
   sc <- (ww*(cc<0))%*%t((state==1)+.5*(state==3))+(ww*(cc>0))%*%t((state==2)+.5*(state==3))
  sc <- round(sc*1e9)
 }
 for(k in seq_len(H)){
  if(gg){

   # 各行独立选出最弱收益最大者，同分比较均值及共享优先级
   x <- sweep(ww[,1] %o% (1/den[,1]),2,a,"+")
   y <- sweep(ww[,2] %o% (1/den[,2]),2,b,"+")
   z <- sweep(ww[,3] %o% (1/den[,3]),2,c0,"+")
   v <- (x+y+z)/3
   m <- round(pmin(x,y,z),12)
   m[t(heads)>H | v<rep(ref[,k]*(rho-1e-11),each=nrow(ww))] <- -Inf
   findMax <- function(d)d[max.col(t(d),ties.method="first")+(I-1L)*nrow(ww)]
   top <- findMax(m)
   must(all(is.finite(top)),"无可行前缀")
   u <- round(v,12)
   u[m!=rep(top,each=nrow(ww))] <- -Inf
   pri <- heads
   pri[t(u)!=findMax(u)] <- H+1L
   pick <- max.col(-pri,ties.method="first")
   a <- a+ww[pick,1]/den[,1]; b <- b+ww[pick,2]/den[,2]; c0 <- c0+ww[pick,3]/den[,3]
  } else {
   on <- sign(lo)!=sign(hi); d <- lo+hi
   v <- on*(1+(d<0)+2*(d==0))
   r <- t(sc[,1+v[,1]+4*v[,2]+16*v[,3],drop=FALSE])*(H+1)-heads
   r[heads>H] <- -Inf
   pick <- max.col(r,ties.method="first")
  }
  loc <- I+(pick-1L)*B
  pos <- heads[loc]; ord[,k] <- pos
  heads[loc] <- after[I+(pos-1L)*B]
  if(!gg){
   # 只有选定当前记录后才揭示其结局
   val <- reveal(pos); w <- cc[pick,,drop=FALSE]
   lo <- lo+w*val-pmin(w,0); hi <- hi+w*val-pmax(w,0)
  }
 }
 ord
}
# 区间端点按整数分子更新，避免零方向浮点错误。缩减比例直接用剩余区间宽度。
evaluate <- function(o,code,cc,hidden,L,U,truth,scale,H,ref,gr,greedyFloor){
 I <- seq_len(B); idx <- I+(o-1L)*B
 must(all(tabulate(as.vector(idx),B*H)==1L),"顺序不是排列")
 g <- code[idx]; y <- hidden[idx]
 ks <- ceiling(pct*H/100); den <- U-L
 gain <- err <- opp <- rem <- list()
 stopK <- matrix(0,B,3)
 for(j in 1:3){
  co <- matrix(cc[g,j],B,H)
  up <- co*y-pmin(co,0); dn <- pmax(co,0)-co*y
  l <- L[,j]+t(apply(up,1,cumsum)); u <- U[,j]-t(apply(dn,1,cumsum))
  must(all(l<=truth[j] & u>=truth[j]) && all(l[,H]==u[,H]),"参考风险差超界")
  stopK[,j] <- (sign(L[,j])!=sign(U[,j]))+rowSums(sign(l)!=sign(u))
  gain[[j]] <- 1-(u-l)/den[,j]
  mid <- (l[,ks,drop=FALSE]+u[,ks,drop=FALSE])/2
  err[[j]] <- abs(mid-truth[j])*scale[j]
  opp[[j]] <- (sign(mid)!=sign(truth[j]))*1
  rem[[j]] <- (u[,ks,drop=FALSE]-l[,ks,drop=FALSE])*scale[j]
 }
 avg <- (gain[[1]]+gain[[2]]+gain[[3]])/3
 low <- pmin(gain[[1]],gain[[2]],gain[[3]])
 must(all(avg<=ref+1e-9) && all(avg>=ref*greedyFloor-1e-9),"理论上界或收益约束异常")
 joint <- apply(stopK,1,max)
 cost <- cbind(Kage=stopK[,1],Ksex=stopK[,2],Kasa=stopK[,3],Kjoint=joint,Kfraction=joint/H,
   Khalf=1+rowSums(avg<.5-1e-12),KallHalf=1+rowSums(low<.5-1e-12),
   MeanAUC=(rowSums(avg)-.5)/H,WorstAUC=(rowSums(low)-.5)/H,SameOrder=rowSums(o!=gr)==0)
 curve <- cbind(K=0:H,Mean=c(0,colMeans(avg)),Worst=c(0,colMeans(low)),Joint=tabulate(joint+1,H+1))
 curve[,4] <- cumsum(curve[,4])/B
 inv <- matrix(0L,B,H); inv[idx] <- rep(seq_len(H),each=B)
 at <- inv[I+(gr-1L)*B];dim(at) <- c(B,H)
 metrics <- lapply(seq_along(ks),function(t){
  k <- ks[t]
  overlap <- rowSums(at[,1:k,drop=FALSE]<=k)
  cbind(Mean=avg[,k],Worst=low[,k],Gap=ref[,k]-avg[,k],Retention=avg[,k]/ref[,k],
   Age=gain[[1]][,k],Sex=gain[[2]][,k],ASA=gain[[3]][,k],
   AgePP=rem[[1]][,t],SexPP=rem[[2]][,t],ASAPP=rem[[3]][,t],
   AgeAE=err[[1]][,t],SexAE=err[[2]][,t],ASAAE=err[[3]][,t],
   MAE=(err[[1]][,t]+err[[2]][,t]+err[[3]][,t])/3,
   WorstAE=pmax(err[[1]][,t],err[[2]][,t],err[[3]][,t]),
   AgeMismatch=opp[[1]][,t],SexMismatch=opp[[2]][,t],ASAMismatch=opp[[3]][,t],
   Joint=joint<=k,ASAResolved=stopK[,3]<=k,SameSet=overlap==k,Overlap=overlap/k)
 })
 list(metrics=metrics,cost=cost,curve=curve)
}

G <- as.matrix(expand.grid(rep(list(0:1),3)))
makeTrain <- function(){
 p <- c(5,10,20,30,40,50)
 counts <- function(n,rate,a,label){
  d <- expand.grid(ASApct=p,HighEvents=a)
  data.frame(Panel=label,N=n,ASApct=d$ASApct,HighEvents=d$HighEvents,Total=round(n*rate))
 }
 fixed <- bind(lapply(c(-2,0,2),function(z){
    h <- 20*p; e <- round(h*(5+z/2)/100)
    data.frame(Panel=paste0("RD",z),N=2000,ASApct=p,HighEvents=e,Total=e+round((2000-h)*(5-z/2)/100))
 }))
 d <- rbind(counts(2000,.05,c(0,1,2,3,5,10),"Main"),fixed,
    counts(1000,.05,c(1,3,5),"N1000"),counts(2000,.03,c(1,3,5),"Rate03"),counts(2000,.08,c(1,3,5),"Rate08"))
 d$High <- round(d$N*d$ASApct/100)
 d$TrueRD <- 100*(d$HighEvents/d$High-(d$Total-d$HighEvents)/(d$N-d$High))
 d$Rate <- d$Total/d$N
 d$H <- round(d$N*.03);d$K <- ceiling(d$H*.20)
 d <- rbind(data.frame(Template="CL01",d),data.frame(Template="CL02",d))
 d$Cell <- seq_len(nrow(d))
 d
}
# 构成取自两队列各自的年龄、性别联合分布，按结局分层最大余数取整。


makeDesign <- function(){
 panel <- function(stage,sizes){
   d <- expand.grid(Template=c("CL01","CL02"),ASApct=c(5,7.5,10,12.5,20,40),
      HighEvents=c(1,4,8),OverallRate=c(.04,.065),N=sizes,stringsAsFactors=FALSE)
   d$Stage <- stage
   d
 }
 d <- rbind(panel("Screen",c(1200,1800)),panel("Confirm",c(1600,2200)))
 d$Total <- round(d$N*d$OverallRate);d$High <- round(d$N*d$ASApct/100)
 d$H <- round(d$N*.03);d$K <- ceiling(d$H*.20)
 d$TrueRD <- with(d,100*(HighEvents/High-(Total-HighEvents)/(N-High)))
 d$Cell <- seq_len(nrow(d));d$Seed <- 17100000L+d$Cell
 d
}
# 输入只含已知组人数、遮蔽组人数、可见结局计数和由暴露产生的理论收益。
visibleOnly <- function(n,high,h,u,a,b,top){
 low <- n-high;v <- h-u
 x <- u/high;y <- v/low
 nh <- high-u;nl <- low-v
 stopifnot(all(nh>0),all(nl>0),all(a>=0&a<=nh),all(b>=0&b<=nl))
 p <- high/n
 data.frame(P=p,HighN=high,Leverage=low/high,HiddenShare=u/h,HiddenHigh=u,
   MissingHigh=x,MissingLow=y,Gap=x-y,Ratio=ifelse(y>0,x/y,NA_real_),
   NoLowHidden=as.numeric(y==0),LogRatio=log(((u+.5)/high)/((v+.5)/low)),
   VisibleHighEvents=a,VisibleHighRate=a/nh,VisibleLowRate=b/nl,VisibleRate=(a+b)/(nh+nl),
   SmoothRatio=((a+.5)/(nh+1))/((b+.5)/(nl+1)),Width=100*(x+y),BestMean=top)
}
environment(visibleOnly) <- baseenv()
unit <- function(d,train=FALSE){
 n <- d$N; H <- d$H; I <- seq_len(B); v <- templates[[as.character(d$Template)]]
 allocate <- function(y,size){
  q <- v[,y+1L]
  q <- size*q/sum(q); a <- floor(q)
  a <- a+as.numeric(order(order(-(q-a)))<=size-sum(a))
  rep(1:4,a)
 }
 t <- d$Total
 base <- c(allocate(1,t),allocate(0,n-t))
 Y <- as.numeric(seq_len(n)<=t)
 n1 <- c(colSums(G[base,1:2]),d$High);n0 <- n-n1
 total1 <- c(colSums(G[base[1:t],1:2]),d$HighEvents)
 truth <- total1*n0-(t-total1)*n1
 must(abs(100*truth[3]/(n1[3]*n0[3])-d$TrueRD)<1e-9,"风险差错误")
 # 筛选和确认单元各用独立种子。在事件与非事件中分别随机指定高ASA，保留年龄性别与事件交叉人数。
 set.seed(as.integer(d$Seed),kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
 code <- hidden <- matrix(0L,B,H)
 N8 <- E8 <- matrix(0,B,8)
 mm <- mm0
 for(j in seq_len(R)){
   a <- runif(n)
   high <- c(order(order(a[1:t]))<=d$HighEvents,order(order(a[(t+1):n]))<=d$High-d$HighEvents)
   cell <- base+4L*high
   X <- G[cell,,drop=FALSE]
   ix <- j+R*(0:7)
   N8[ix,] <- rep(tabulate(cell,8),each=8)
   E8[ix,] <- rep(tabulate(cell[1:t],8),each=8)
   for(l in 1:8){
     h <- masker(X,Y,rep(1,n),mm[l,])[1:H]
     h <- h[order(runif(n)[h])]
     code[ix[l],] <- cell[h];hidden[ix[l],] <- Y[h]
   }
 }
 must(all(N8%*%G==matrix(n1,B,3,byrow=TRUE))&&all(E8%*%G==matrix(total1,B,3,byrow=TRUE))&&
   all(rowSums(E8)==t)&all(rowSums(N8)==n),"边际分布未固定")
 C <- sweep(G,2,n0,"*")-sweep(1-G,2,n1,"*")
 scale <- 100/(n1*n0); coef <- sweep(C,2,scale,"*")

 cc <- C; Z <- G; types <- 1:8
 ww <- sweep(abs(cc),2,scale,"*")
 heads <- matrix(H+1L,B,length(types)); after <- matrix(H+1L,B,H)
 for(k in H:1){
  pos <- I+(code[,k]-1)*B
  after[,k] <- heads[pos]; heads[pos] <- k
 }
 cnt <- sapply(seq_along(types),function(j)rowSums(code==j))
 ev <- sapply(seq_along(types),function(j)rowSums((code==j)*hidden))
 wt <- 1+(types-1)%/%8
 e1 <- matrix(total1,B,3,byrow=TRUE)-ev%*%(Z*wt)
 e0 <- t-drop(ev%*%wt)-e1
 v1 <- matrix(n1,B,3,byrow=TRUE)-cnt%*%(Z*wt)
 v0 <- n-drop(cnt%*%wt)-v1
 anchor <- sweep(e1,2,n0,"*")-sweep(e0,2,n1,"*")
 L <- anchor+cnt%*%pmin(cc,0); U <- anchor+cnt%*%pmax(cc,0)
 den <- cnt%*%ww
 de <- e1*v0-e0*v1
 on <- sign(L)!=sign(U)
 pass <- !on | (v1>0 & v0>0 & sign(L+U)*sign(de)>0 & sweep(abs(de),2,pmin(n1,n0),"*")>v1*v0)
 gate <- rowSums(pass)==3
 ranked <- function(z) t(apply(z,1,function(x)order(-x,method="radix")))
 raw <- ranked(matrix(round(round(rowMeans(ww),12)*1e9)[code],B,H))
 fx <- ranked(matrix(round(round(rowMeans(ww[,1:2]),12)*1e9)[code],B,H))
 val <- (matrix(ww[code,1],B,H)/den[,1]+matrix(ww[code,2],B,H)/den[,2]+matrix(ww[code,3],B,H)/den[,3])/3
 opt <- ranked(round(val,13))
 ref <- t(apply(matrix(val[I+(opt-1L)*B],B,H),1,cumsum))
 features <- visibleOnly(n,n1[3],H,drop(cnt%*%G[,3]),e1[,3],e0[,3],ref[,d$K])
 dyn <- function(mode) path(mode,heads,after,cc,ww,L,U,den,ref,H,function(pos)hidden[I+(pos-1L)*B])
 if(train) orders <- list(Random=matrix(rep(1:H,each=B),B,H)) else {
 bg <- dyn("Boundary")
 ags <- raw; ag1 <- fx
 ags[gate,] <- bg[gate,,drop=FALSE]; ag1[gate,] <- bg[gate,,drop=FALSE]

 orders <- list(AllGuardStatic=ags,NormalizedOptimal=opt,ActiveWidth=dyn("Active"),
   Random=matrix(rep(1:H,each=B),B,H),StaticWidth=raw)
 }
 floors <- c(Greedy95=.95)
 for(m in names(floors)){
   orders[[m]] <- path("Greedy",heads,after,cc,ww,L,U,den,ref,H,rho=floors[m])
   r <- (d$Cell-1L)%%B+1L
   h <- code[r,]
   test <- greedy(G[h,,drop=FALSE],n1,n0,rep(1,H),1:H,floors[m])
   must(all(test==orders[[m]][r,]),paste("冻结函数复现失败",m,r))
 }

 methods <- names(orders)
 k <- ceiling(.2*H)
 mat <- bind(lapply(methods,function(m){
    fl <- if(m%in%names(floors)) floors[m] else if(m=="NormalizedOptimal") 1 else 0
    z <- evaluate(orders[[m]],code,cc,hidden,L,U,truth,scale,H,ref,orders$Greedy95,fl)

    cbind(z$metrics[[1]][,c(1:10,19:22)],z$cost)
 }))
 pos <- bind(lapply(methods,function(m)I+(orders[[m]][,(k+1):H]-1)*B))
 nr <- nrow(pos)
 left <- matrix(code[pos],nr,H-k)
 ly <- matrix(hidden[pos],nr,H-k)
 M <- sapply(1:8,function(j)rowSums(left==j))
 hid <- sapply(1:8,function(j)rowSums((left==j)*ly))
 ii <- rep(I,length(methods))
 visible <- N8[ii,]-M;events <- E8[ii,]-hid
 must(all(rowSums(visible)==n-H+k),"已知分母")
 preds <- predictOnly(visible,events,G,ridge)
 lower <- events%*%C+M%*%pmin(C,0); upper <- events%*%C+M%*%pmax(C,0)
 must(max(abs(sweep(upper-lower,2,scale,"*")-mat[,8:10]))<1e-8,"剩余宽度复算失败")
 errors <- lapply(preds,function(p){
    pred <- (events+p*M)%*%C
    must(all(pred>=lower-1e-7 & pred<=upper+1e-7),"估计越界")
    dif <- sweep(sweep(pred,2,truth,"-"),2,scale,"*")
    ae <- abs(dif)
    wrong <- sign(round(pred,8))!=matrix(sign(truth),nr,3,byrow=TRUE)
    cbind(MAE=rowMeans(ae),MSE=rowMeans(dif^2),WorstAE=pmax(ae[,1],ae[,2],ae[,3]),
     AgeAE=ae[,1],SexAE=ae[,2],ASAAE=ae[,3],AgeBias=dif[,1],SexBias=dif[,2],ASABias=dif[,3],
     AgeWrong=wrong[,1],SexWrong=wrong[,2],ASAWrong=wrong[,3],AnyWrong=rowSums(wrong)>0)
 })

 grab <- function(m) (match(m,methods)-1)*B+I
 outcomes <- lapply(methods,function(m){
    j <- grab(m)
    cbind(mat[j,c("Mean","Worst","Kjoint"),drop=FALSE],errors$Ridge[j,c("AgeAE","SexAE","ASAAE","AnyWrong"),drop=FALSE],
          sapply(errors,function(e)e[j,"MAE"]))
 })
 names(outcomes) <- methods
 list(features=features,outcomes=outcomes)
}
fitScore <- function(x,y,level){
 z <- basis(x,level)
 mu <- colMeans(z);s <- apply(z,2,sd)
 keep <- s>1e-10
 z <- sweep(sweep(z[,keep,drop=FALSE],2,mu[keep],"-"),2,s[keep],"/")
 co <- drop(solve(crossprod(z)+diag(ncol(z))*.01*nrow(z),crossprod(z,y-mean(y))))
 list(level=level,center=mu[keep],scale=s[keep],beta=co,intercept=mean(y))
}
# 固定候选，不以独立测试结果修改阈值。目标为Greedy95减Random的三因素平均绝对误差（Ridge）。
basis <- function(x,level){
 z <- cbind(P=x$P,Leverage=x$Leverage,InvHighN=1/x$HighN)
 if(level>=2)z <- cbind(z,HiddenShare=x$HiddenShare,Gap=x$Gap,LogRatio=x$LogRatio,
    EmptyHigh=1*(x$HiddenHigh==0),EmptyLow=x$NoLowHidden,BestMean=x$BestMean,Width=x$Width)
 if(level>=3)z <- cbind(z,HighEventsVisible=x$VisibleHighEvents,HighRate=x$VisibleHighRate,
    LowRate=x$VisibleLowRate,OverallRate=x$VisibleRate,SmoothRatio=x$SmoothRatio,
    HighRateByLeverage=x$VisibleHighRate*x$Leverage,LowRateByLeverage=x$VisibleLowRate*x$Leverage,
    HighRateByGap=x$VisibleHighRate*x$Gap,LowRateByGap=x$VisibleLowRate*x$Gap,
    HighRateByShare=x$VisibleHighRate*x$HiddenShare,LowRateByShare=x$VisibleLowRate*x$HiddenShare)
 z
}
environment(basis) <- baseenv()
# 评分接口不接收模拟设计、隐藏结局、策略表现、机制身份或模板编号。
score <- function(x,fit,transformer){
 z <- transformer(x,fit$level)[,names(fit$center),drop=FALSE]
 drop(sweep(sweep(z,2,fit$center,"-"),2,fit$scale,"/")%*%fit$beta)+fit$intercept
}
environment(score) <- baseenv()
# 固定规则清单。Full01表示只有预测误差下降超过0.01个百分点才切换。
baseRules <- c("Random","Greedy95","AllGuardStatic","StaticWidth","ActiveWidth","NormalizedOptimal")
rules <- data.frame(Rule=c(baseRules,"P10"),Model=c(rep("Fixed",6),"P10"),Limit=c(rep(FALSE,6),TRUE),Threshold=NA_real_)
for(m in c("Pattern","Full"))for(u in c(FALSE,TRUE)){
 a <- c(0,.01,.02,.05,.10)
 rules <- rbind(rules,data.frame(Rule=paste0(if(u)"Gate_" else "",m,c("0","01","02","05","10")),
    Model=m,Limit=u,Threshold=a))
}
decide <- function(x,models,rules,score,basis){
 a <- x$P<=.10
 pred <- list(Full=score(x,models$Full,basis),Pattern=score(x,models$Pattern,basis))
 stopifnot(all(is.finite(unlist(pred))))
 z <- list(P10=a)
 for(i in which(rules$Model%in%names(pred))){
   hit <- pred[[rules$Model[i]]] < -rules$Threshold[i]
   z[[rules$Rule[i]]] <- if(rules$Limit[i])hit&a else hit
 }
 z
}
environment(decide) <- baseenv()
weights <- function(mm){
 Z <- diag(8);rownames(Z)<-paste0("Only_",mm)
 w <- rbind(Equal=rep(1/8,8),Z,(1-Z)/7)
 rownames(w)[10:17] <- paste0("Drop_",mm)
 for(j in seq_along(mm))for(q in c(.25,.5,.75)){
    v <- rep((1-q)/7,8);v[j] <- q
    w <- rbind(w,v);rownames(w)[nrow(w)] <- paste0(mm[j],"_",round(100*q))
 }
 colnames(w)<-mm
 w
}
# 先按核查前可见特征决定，随后读取各策略实际误差。共享分配下的八种机制为一簇。
evaluateCell <- function(v,models,mm){
 picks <- decide(v$features,models,rules,score,basis)
 Y <- v$outcomes
 r <- Y$Random;g <- Y$Greedy95
 z <- lapply(rules$Rule,function(nm){
   if(nm%in%baseRules){
     m <- Y[[nm]]
     use <- if(nm=="Greedy95")1 else if(nm=="Random")0 else NA_real_
   } else {
     use <- picks[[nm]]
     m <- r;m[use,] <- g[use,,drop=FALSE]
   }
   cbind(m,UseGreedy=as.numeric(use),VsRandom=m[,"Ridge"]-r[,"Ridge"],
    VsP10=m[,"Ridge"]-ifelse(picks$P10,g[,"Ridge"],r[,"Ridge"]),
    VsFull0=m[,"Ridge"]-ifelse(picks$Full0,g[,"Ridge"],r[,"Ridge"]),
    VsPattern0=m[,"Ridge"]-ifelse(picks$Pattern0,g[,"Ridge"],r[,"Ridge"]))
 })
 names(z) <- rules$Rule
 u <- bind(z)
 m <- rowsum(u,rep(seq_len(nrow(rules)*8),each=R),reorder=FALSE)/R
 q <- rowsum(u,rep(rep(seq_len(R),8),nrow(rules))+rep(seq_len(nrow(rules))-1L,each=B)*R,reorder=FALSE)/8
 mech <- data.frame(Rule=rep(rules$Rule,each=8),Mechanism=rep(mm,nrow(rules)),m,row.names=NULL)
 eq <- data.frame(Rule=rules$Rule,rowsum(q,rep(seq_len(nrow(rules)),each=R),reorder=FALSE)/R,row.names=NULL)
 for(k in c("VsRandom","VsP10","VsFull0","VsPattern0"))
   eq[[paste0(k,"_Var")]] <- apply(matrix(q[,k],R),2,var)/R
 must(max(abs(eq$Ridge-colMeans(matrix(mech$Ridge,8))))<1e-9,"八机制重算不一致")
 list(eq=eq,mech=mech,paired=matrix(u[,"Ridge"],B,dimnames=list(NULL,rules$Rule)))
}
summarizeStage <- function(z,D,mm,W){
 ix <- as.integer(names(z))
 stage <- unique(D$Stage[ix]);must(length(stage)==1,"阶段混用")
 cells <- bind(lapply(names(z),function(j)data.frame(Cell=as.integer(j),z[[j]]$eq)))
 cells <- data.frame(D[cells$Cell,,drop=FALSE],cells[,-1],row.names=NULL)
 mech <- bind(lapply(names(z),function(j)data.frame(Cell=as.integer(j),z[[j]]$mech)))
 mech$Template <- D$Template[mech$Cell]
 mech$Stage <- stage
 mech$Regret <- mech$Ridge-ave(mech$Ridge,mech$Cell,mech$Mechanism,FUN=min)
 cells$Regret <- cells$Ridge-ave(cells$Ridge,cells$Cell,FUN=min)
 fields <- names(z[[1]]$eq)[-1]
 overall <- bind(lapply(c("CL01","CL02"),function(t){
   x <- cells[cells$Template==t,]
   bind(lapply(rules$Rule,function(r){
    a <- x[x$Rule==r,]
    v <- colMeans(a[fields])
    vars <- endsWith(names(v),"_Var")
    v[vars] <- sqrt(v[vars]/nrow(a)); names(v) <- sub("_Var$","_MCSE",names(v))
    data.frame(Stage=stage,Template=t,Rule=r,t(v),MaxCellLoss=max(a$VsRandom),
      MaxCellRegret=max(a$Regret),BetterCells=sum(a$VsRandom< -1e-10),WorseCells=sum(a$VsRandom>1e-10),
      Cells=nrow(a),row.names=NULL)
   }))
 }))
 mix <- bind(lapply(c("CL01","CL02"),function(t){
   a <- mech[mech$Template==t,]
   # 设计组合等权，先求每种机制的期望误差，再比较同一混合分布下的规则。
   mat <- tapply(a$Ridge,list(a$Mechanism,a$Rule),mean)[mm,rules$Rule,drop=FALSE]
   loss <- W%*%mat
   data.frame(Stage=stage,Template=t,Mixture=rep(rownames(W),ncol(loss)),
    Rule=rep(colnames(loss),each=nrow(W)),Ridge=as.vector(loss),
    VsRandom=as.vector(loss-loss[,"Random"]),VsP10=as.vector(loss-loss[,"P10"]),
    Regret=as.vector(loss-apply(loss,1,min)))
 }))
 robust <- bind(lapply(rules$Rule,function(r){
   a <- mix[mix$Rule==r,];p <- a[startsWith(a$Mixture,"Only_"),]
   y <- cells[cells$Rule==r,];h <- mech[mech$Rule==r,]
   must(abs(max(p$Regret)-max(a$Regret))<1e-10,"极端机制最大遗憾未复现")
   j <- which.max(p$Regret)
   data.frame(Stage=stage,Rule=r,MeanMAE=mean(y$Ridge),MeanVsRandom=mean(y$VsRandom),
    MaxRegret=max(p$Regret),WorstTemplate=p$Template[j],WorstMechanism=p$Mixture[j],
    MaxVsRandom=max(p$VsRandom),MaxDropLoss=max(a$VsRandom[startsWith(a$Mixture,"Drop_")]),
    MaxCellLoss=max(y$VsRandom),MaxCellRegret=max(y$Regret),
    MaxCellMechanismLoss=max(h$VsRandom),MaxCellMechanismRegret=max(h$Regret),
    MeanGain=mean(y$Mean),WeakGain=mean(y$Worst),JointK=mean(y$Kjoint))
 }))
 robust <- robust[order(robust$MaxRegret,robust$MaxVsRandom,robust$MeanMAE,robust$Rule),]
 robust$Rank <- seq_len(nrow(robust))
 list(Overall=overall,Robust=robust,Mixtures=mix,ByCell=cells,ByMechanism=mech)
}
 # Each checkpoint retains only synthetic training features/targets or rule summaries.
 # A version, template counts, the simulation design, and fitted models bind each cache entry.
 D0 <- makeTrain()
 D0 <- D0[!startsWith(D0$Panel,"RD"),]
 D0$Source <- D0$Cell
 D0$Cell <- seq_len(nrow(D0))
 D0$Seed <- 16900000L+D0$N
 D0$Stage <- "Train"
 D <- makeDesign()
 W <- weights(mm)
 tr <- if(full)seq_len(nrow(D0)) else c(1,18,36,37,55,90,91,108,126,127,145,180)
 cp <- function(d,models=NULL){
    train <- is.null(models)
    z <- unit(d,train)
    if(train) a <- list(x=z$features,y=z$outcomes$Greedy95[,"Ridge"]-z$outcomes$Random[,"Ridge"]) else
      a <- evaluateCell(z,models,mm)[c("eq","mech")]

    a
 }
 blocks <- function(idx,plan,models=NULL){
   chunks <- split(idx,ceiling(seq_along(idx)/12))
   ans <- lapply(chunks,function(ix){
     tag <- sprintf("Grid%s%03d",plan$Stage[ix[1]],ix[1])
     logline("  ",tag,"–",tail(ix,1))
     cache(tag,function() setNames(lapply(ix,function(i)cp(plan[i,],models)),as.character(ix)))
   })
   do.call(c,unname(ans))
 }
 train <- unname(blocks(tr,D0))
 X <- bind(lapply(train,"[[","x"))
 Y <- unlist(lapply(train,"[[","y"),use.names=FALSE)
 must(nrow(X)==length(Y)&&all(is.finite(Y))&&(!full||nrow(X)==144000L))
 models <- list(Pattern=fitScore(X,Y,2),Full=fitScore(X,Y,3))
 co <- bind(lapply(names(models),function(m){
   fit <- models[[m]]
   data.frame(Model=m,Term=names(fit$center),Center=fit$center,Scale=fit$scale,
              Beta=fit$beta,Intercept=fit$intercept,row.names=NULL)
 }))
 fit <- models$Full
 Z <- basis(X,3)[,names(fit$center),drop=FALSE]
 Z <- sweep(sweep(Z,2,fit$center,"-"),2,fit$scale,"/")
 ztz <- crossprod(Z)/nrow(Z); colnames(ztz) <- paste0("Z_",colnames(ztz))
 mom <- data.frame(Term=names(fit$center),TrainingRows=nrow(Z),Lambda=.01,Intercept=fit$intercept,
    Center=fit$center,Scale=fit$scale,Zy=drop(crossprod(Z,Y-mean(Y)))/nrow(Z),ztz,row.names=NULL)
 must(max(abs(drop(solve(ztz+diag(ncol(Z))*.01,mom$Zy))-fit$beta))<1e-8)
 message("Grid model fitted to ",nrow(X)," synthetic rows, intercept ",signif(fit$intercept,10))
 tables <- list()
 for(stage in c("Screen","Confirm")){
    ix <- which(D$Stage==stage)
    if(!full)ix <- ix[c(1,2,71,72,73,74,143,144)]
    res <- blocks(ix,D,models)
    a <- summarizeStage(res,D,mm,W)
    tables[[stage]] <- a
    if(stage=="Screen"){
      selected <- a$Robust$Rule[1L]
      message("Screening selection before running second grid: ",selected)
    }
 }
 combine <- function(nm)bind(lapply(tables,"[[",nm))
 ranks <- combine("Robust")
 mech <- combine("ByMechanism")
 must(nrow(ranks)==54L&&(!full||nrow(mech)==62208L))
 ranks$SelectedAtScreen <- ranks$Rule==selected
 plans <- list(Train=D0[tr,],Screen=D[unique(tables$Screen$ByCell$Cell),],Confirm=D[unique(tables$Confirm$ByCell$Cell),])
 info <- bind(lapply(names(plans),function(p)data.frame(Mode=mode,Stage=p,Cells=nrow(plans[[p]]),
      AllocationsPerCell=R,Mechanisms=length(mm),Rows=nrow(plans[[p]])*B)))
 output <- list(GridPlan=info,GridModel=co,GridMoments=mom,GridRules=rules,GridRanks=ranks,GridMechanisms=mech,
                GridCells=combine("ByCell"),GridMixtures=combine("Mixtures"),GridOverall=combine("Overall"))
 lapply(output,function(x){rownames(x)<-NULL;x$RunMode <- mode;x})
}

# Figure 3. Full paths use the pre-review score at the original 20% budget.
ablation <- function(cohorts,cache){
 P <- list(inputs=setNames(cohorts,c("CL01","CL02")),tables=list(Mechanisms=masks))
 bind <- function(l)do.call(rbind,l)
B <- 1000L;pct <- c(10,20,30,50,75)
G <- as.matrix(expand.grid(rep(list(0:1),3)))
rules <- c("StaticWidth","StaticRelativeWidth","GreedyMaximin","Greedy95")
pairs <- data.frame(Component=c("Normalize","Protect","Floor95","Net","ProtectedVsRelative"),
 Ref=rules[c(1,2,3,1,2)],New=rules[c(2,3,4,4,4)])
must <- function(ok,msg="计算校验失败") if(!isTRUE(ok)) stop(msg,call.=FALSE)
 metrics <- c("Ridge","Mean","Worst","Joint","AgeAE","SexAE","ASAAE","AnyWrong","AgeWrong","SexWrong","ASAWrong","Retention","ASAPP","ASAResolved")
# 以8个联合暴露格子的可见人数和事件数拟合。主效应岭逻辑回归，截距不惩罚，三个斜率惩罚系数1。
# 按批次并行求解4维Newton方程。独立标量优化抽查。
path <- function(mode,head0,after,cc,ww,lo,hi,den,ref,H,reveal=NULL,rho=0){
 heads <- head0; I <- seq_len(B); ord <- matrix(0L,B,H)
 a <- b <- c0 <- numeric(B)
 gg <- mode=="Greedy"
 for(k in seq_len(H)){
  if(gg){

   # 各行独立选出最弱收益最大者，同分比较均值及共享优先级
   x <- sweep(ww[,1] %o% (1/den[,1]),2,a,"+")
   y <- sweep(ww[,2] %o% (1/den[,2]),2,b,"+")
   z <- sweep(ww[,3] %o% (1/den[,3]),2,c0,"+")
   v <- (x+y+z)/3
   m <- round(pmin(x,y,z),12)
   m[t(heads)>H | v<rep(ref[,k]*(rho-1e-11),each=nrow(ww))] <- -Inf
   findMax <- function(d)d[max.col(t(d),ties.method="first")+(I-1L)*nrow(ww)]
   top <- findMax(m)
   must(all(is.finite(top)),"无可行前缀")
   u <- round(v,12)
   u[m!=rep(top,each=nrow(ww))] <- -Inf
   pri <- heads
   pri[t(u)!=findMax(u)] <- H+1L
   pick <- max.col(-pri,ties.method="first")
   a <- a+ww[pick,1]/den[,1]; b <- b+ww[pick,2]/den[,2]; c0 <- c0+ww[pick,3]/den[,3]
  }
  loc <- I+(pick-1L)*B
  pos <- heads[loc]; ord[,k] <- pos
  heads[loc] <- after[I+(pos-1L)*B]
 }
 ord
}
makeDesign <- function(P){
 d <- expand.grid(Mask=c("Pct3","H22","Pct5"),Mech=1:8,CI=1:2,stringsAsFactors=FALSE)
 d$Cohort <- c("CL01","CL02")[d$CI]
 d$Mechanism <- P$tables$Mechanisms$Mechanism[d$Mech]
 d$N <- c(2369L,771L)[d$CI]
 d$H <- ifelse(d$Mask=="H22",22L,round(d$N*ifelse(d$Mask=="Pct3",.03,.05)))
 d$K <- ceiling(.2*d$H)
 d$SeedBase <- 17200000L+100000L*d$CI+2000L*d$Mech
 d$Cell <- seq_len(nrow(d))
 d
}
 scoreExtra <- function(sel,k,code,hidden,N8,E8,cnt,ev,C,scale,truth,top){
    I <- seq_len(B); H <- ncol(code)
    take <- bind(lapply(0:3,function(j)sel[,j*k+seq_len(k),drop=FALSE]))
    row <- rep(I,4)
    idx <- row+(take-1L)*B
    group <- matrix(code[idx],length(row),k)
    y <- matrix(hidden[idx],length(row),k)
    reviewed <- sapply(1:8,function(g)rowSums(group==g))
    events <- sapply(1:8,function(g)rowSums((group==g)*y))
    left <- cnt[row,]-reviewed
    visible <- N8[row,]-left
    known <- E8[row,]-ev[row,]+events
    must(all(left>=0)&all(rowSums(left)==H-k)&all(known>=0&known<=visible),"新增策略分母或事件不符")
    lo <- known%*%C+left%*%pmin(C,0)
    hi <- known%*%C+left%*%pmax(C,0)
    tr <- matrix(truth,nrow(lo),3,byrow=TRUE)
    must(all(lo<=tr&hi>=tr),"参考效应超出识别界")
    prob <- ridge(visible,known,G)
    pred <- (known+left*prob)%*%C
    must(all(pred>=lo-1e-7&pred<=hi+1e-7),"风险差超界")
    ae <- abs(sweep(pred-tr,2,scale,"*"))
    wrong <- sign(round(pred,8))!=sign(tr)
    resolved <- (lo>0|hi<0)
    gain <- 1-(hi-lo)/(cnt[row,]%*%abs(C))
    v <- cbind(Ridge=rowMeans(ae),Mean=rowMeans(gain),Worst=pmin(gain[,1],gain[,2],gain[,3]),
       Joint=rowSums(resolved)==3,AgeAE=ae[,1],SexAE=ae[,2],ASAAE=ae[,3],
       AnyWrong=rowSums(wrong)>0,AgeWrong=wrong[,1],SexWrong=wrong[,2],ASAWrong=wrong[,3],
       Retention=rowMeans(gain)/top[row],ASAPP=(hi[,3]-lo[,3])*scale[3],ASAResolved=resolved[,3])
    must(all(is.finite(v))&&all(v[,"Retention"]<=1+1e-9)&&all(gain>=-1e-10),"新增策略指标非法")
    setNames(lapply(0:3,function(j)v[I+j*B,metrics,drop=FALSE]),rules)
 }


 design <- makeDesign(P)
 plan <- do.call(rbind,lapply(1:48,function(j){
    d <- design[j,];data.frame(Cell=j,Cohort=d$Cohort,Mask=d$Mask,H=d$H,Budget=pct,K=ceiling(d$H*pct/100),Mechanism=d$Mechanism)
 }))
unit <- function(P,d){
 v <- P$inputs[[d$Cohort]];X <- v$X;Y <- v$Y
 n <- length(Y);H <- d$H;I <- seq_len(B)
 n1 <- colSums(X);n0 <- n-n1;t <- sum(Y)
 total1 <- colSums(X*Y);truth <- total1*n0-(t-total1)*n1
 mech <- P$tables$Mechanisms[d$Mech,]
 # 同一机制不同遮蔽人数共用随机前缀及优先数；不将遮蔽排序传给策略。
 ids <- t(vapply(d$SeedBase+I,function(seed){
    set.seed(seed,kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
    h <- order(-log(runif(n))/(mech$Age^X[,1]*mech$ASA^X[,3]*mech$Event^Y))[1:H]
    h[order(runif(n)[h])]
 },integer(H)))
 must(!anyNA(ids)&&!any(apply(ids,1,anyDuplicated)),"遮蔽身份错误")
 cell <- drop(1+X%*%c(1,2,4))
 code <- matrix(cell[ids],B,H);hidden <- matrix(Y[ids],B,H)
 N8 <- matrix(tabulate(cell,8),B,8,byrow=TRUE)
 E8 <- matrix(tabulate(cell[Y==1],8),B,8,byrow=TRUE)
 C <- sweep(G,2,n0,"*")-sweep(1-G,2,n1,"*")
 scale <- 100/(n1*n0); coef <- sweep(C,2,scale,"*")

 cc <- C; Z <- G; types <- 1:8
 ww <- sweep(abs(cc),2,scale,"*")
 heads <- matrix(H+1L,B,length(types)); after <- matrix(H+1L,B,H)
 for(k in H:1){
  pos <- I+(code[,k]-1)*B
  after[,k] <- heads[pos]; heads[pos] <- k
 }
 cnt <- sapply(seq_along(types),function(j)rowSums(code==j))
 ev <- sapply(seq_along(types),function(j)rowSums((code==j)*hidden))
 den <- cnt%*%ww
 ranked <- function(z)t(apply(z,1,function(x)order(-x,method="radix")))
 raw <- ranked(matrix(round(round(rowMeans(ww),12)*1e9)[code],B,H))
 val <- (matrix(ww[code,1],B,H)/den[,1]+matrix(ww[code,2],B,H)/den[,2]+matrix(ww[code,3],B,H)/den[,3])/3
 opt <- ranked(round(val,13))
 ref <- t(apply(matrix(val[I+(opt-1L)*B],B,H),1,cumsum))

 orders <- list(StaticWidth=raw,StaticRelativeWidth=opt,
   GreedyMaximin=path("Greedy",heads,after,cc,ww,NULL,NULL,den,ref,H,rho=0),
   Greedy95=path("Greedy",heads,after,cc,ww,NULL,NULL,den,ref,H,rho=.95))

 # First review count with strict joint resolution. Hidden labels are revealed only in fixed order.
 costs <- function(o){
    L <- (E8-ev)%*%C + cnt%*%pmin(C,0)
    U <- (E8-ev)%*%C + cnt%*%pmax(C,0)
    k <- rep(NA_integer_,B);k[rowSums(L>0|U<0)==3] <- 0L
    for(j in 1:H){
      at <- I+(o[,j]-1L)*B
      q <- C[code[at],,drop=FALSE]
      L <- L + q*hidden[at]-pmin(q,0)
      U <- U + q*hidden[at]-pmax(q,0)
      k[is.na(k)&rowSums(L>0|U<0)==3] <- j
    }
    must(!anyNA(k)&&all(L==U)&&all(t(L)==truth))
    k
 }
 randomN <- costs(matrix(rep(1:H,each=B),B,H))
 gr <- costs(orders$Greedy95)
 u <- rowSums(cnt[,5:8])
 assigned <- gate(n,n1[3],H,u,rowSums((E8-ev)[,5:8]),rowSums((E8-ev)[,1:4]),ref[,d$K])$use
 costsByRule <- list(Random=randomN,Greedy95=gr,StaticWidth=costs(raw),P10=if(n1[3]/n<=.1)gr else randomN,
      Gate_Full0=ifelse(assigned,gr,randomN),P10_VisibleStructure=ifelse(n1[3]/n<=.1&u>0,gr,randomN))
 ccost <- bind(lapply(names(costsByRule),function(nm){
    w <- costsByRule[[nm]]
    data.frame(d[c("Cohort","Mask","H","K","Mechanism")],Rule=nm,MeanK=mean(w),Joint0=mean(w==0),
        JointK=mean(w<=d$K),Delta=mean(w-randomN),MCSE=sd(w-randomN)/sqrt(B))
 }))
 ratios <- lapply(orders,function(o){
   must(all(t(apply(o,1,sort))==matrix(rep(1:H,each=B),B,H)))
   v <- t(apply(matrix(val[I+(o-1)*B],B,H),1,cumsum))/ref
   must(max(v)<1+1e-9&&max(abs(v[,H]-1))<1e-9)
   v
 })
 must(min(ratios[[4]])>=.95-1e-9&&min(ratios[[2]])>=1-1e-9)
 out <- lapply(seq_along(pct),function(b){
   meta <- plan[plan$Cell==d$Cell&plan$Budget==pct[b],1:7]
   k <- meta$K
   sel <- lapply(orders,function(o)o[,1:k,drop=FALSE])
   vals <- scoreExtra(do.call(cbind,sel),k,code,hidden,N8,E8,cnt,ev,C,scale,truth,ref[,k])
   sets <- lapply(sel,function(z)t(apply(z,1,sort)))
   for(m in rules){
     mn <- apply(ratios[[m]][,1:k,drop=FALSE],1,min)
     vals[[m]] <- cbind(vals[[m]],MinPrefix=mn,Below95=mn<.95-1e-10)
     must(max(abs(vals[[m]][,"Retention"]-ratios[[m]][,k]))<1e-9)
   }
   ds <- lapply(1:5,function(j)vals[[pairs$New[j]]]-vals[[pairs$Ref[j]]])
   must(max(abs(ds[[1]]+ds[[2]]+ds[[3]]-ds[[4]]))<1e-10)
   stats <- bind(lapply(1:5,function(j){
     x <- ds[[j]];m <- pairs$New[j];q <- pairs$Ref[j]
     data.frame(meta,pairs[j,],Metric=colnames(x),Delta=colMeans(x),MCSE=apply(x,2,sd)/sqrt(B),
       Positive=colMeans(x>1e-10),Negative=colMeans(x< -1e-10),
       SetChanged=mean(rowSums(sets[[m]]!=sets[[q]])>0),OrderChanged=mean(rowSums(sel[[m]]!=sel[[q]])>0),row.names=NULL)
   }))

   list(Values=data.frame(meta,Rule=rules,bind(lapply(vals,colMeans)),row.names=NULL),Pairs=stats)
 })
 list(Values=bind(lapply(out,"[[","Values")),Pairs=bind(lapply(out,"[[","Pairs")),Costs=ccost)
}
lst <- lapply(1:48,function(i){
 if(i%%4==0||i==1)logline("  ",i,"/48  ",design$Cohort[i]," ",design$Mask[i]," ",design$Mechanism[i])
 cache(sprintf("Paths%02d",i),function()unit(P,design[i,]))
})
collect <- function(nm)bind(lapply(lst,"[[",nm))
v <- collect("Values");p <- collect("Pairs"); z <- collect("Costs")
stopifnot(nrow(v)==960,nrow(p)==19200,nrow(z)==288,all(is.finite(p$Delta)))
key <- c("Cohort","Mask","H","Budget","K")
summaryV <- aggregate(v[,c(metrics,"MinPrefix","Below95")],v[,c(key,"Rule")],mean)
by <- c(key,"Component","Ref","New","Metric")
pool <- bind(lapply(split(p,interaction(p[,c("Cohort","Mask","Budget","Component","Metric")],drop=TRUE)),function(q){
 stopifnot(nrow(q)==8,length(unique(q$Mechanism))==8)
 # 不同机制的模拟随机种子分开；各遮蔽比例与名额之间不做独立合并。
 data.frame(q[1,by],Delta=mean(q$Delta),MCSE=sqrt(sum(q$MCSE^2))/8,MinDelta=min(q$Delta),MaxDelta=max(q$Delta),
  PositiveMech=sum(q$Delta>1e-10),NegativeMech=sum(q$Delta< -1e-10),
  Positive=mean(q$Positive),Negative=mean(q$Negative),SetChanged=mean(q$SetChanged),OrderChanged=mean(q$OrderChanged))
}))
stopifnot(nrow(pool)==2400,nrow(summaryV)==120)

 cp <- bind(lapply(split(z,interaction(z$Cohort,z$Mask,z$Rule)),function(d){
  must(nrow(d)==8L)
  data.frame(d[1,c("Cohort","Mask","H","K","Rule")],MeanK=mean(d$MeanK),Joint0=mean(d$Joint0),JointK=mean(d$JointK),
                  Delta=mean(d$Delta),MCSE=sqrt(sum(d$MCSE^2))/8)
 }))
 v2 <- subset(cp,Cohort=="CL02"&Mask=="Pct3"&Rule=="Gate_Full0")
 must(nrow(v2)==1 && round(v2$MeanK,2)==17.92 && round(v2$Delta,2)== -3.24 && round(v2$MCSE,2)==.02,"Full review path mismatch")
 list(Figure3=pool,AblationMeans=summaryV,AblationCells=v,AblationContrasts=p,FullCosts=cp,FullCostCells=z)
}

# Appendix S2. Probability samples only. Inputs must preserve original row order.
# Uses check_cohort(), G, masks, fit(), ridge() and design() from the main script.
# Only aggregate results are returned. The caller controls all exports.
reproduce_probability <- function(cohorts,output_dir,full=FALSE) {
  stopifnot(length(cohorts)==2L,is.logical(full),length(full)==1L,!is.na(full))
  B <- if(full) 1000L else 50L
  I <- seq_len(B)
  methods <- c("Random","ASA_Balanced","AOptimal_RD","Maximin_RD","AOptimal_RD_Min2","Maximin_RD_Min2")
  join <- function(x) { z <- do.call(rbind,x); rownames(z) <- NULL; z }
  mcse <- function(delta) sqrt(sum(vapply(split(delta,rep(1:8,each=B)),var,numeric(1)))/B)/8
  counts <- function(code,weight=1) vapply(1:8,function(g)rowSums((code==g)*weight),numeric(B))
  # Conditional allocation uses profiles and visible-label predictions only.
  quotas <- function(code,pre,n1,n,K,coin) {
    H <- ncol(code)
    ans <- t(vapply(I,function(i){
      x <- code[i,]; Xp <- G[x,,drop=FALSE]
      d <- design(Xp,n1,n,pre[i,x],K,coin[i])
      h <- sum(x>4); l <- H-h
      ok <- which(d$k>=min(2,h) & K-d$k>=min(2,l))
      qm <- d$kh[2:3]
      if(length(ok) && any(!qm%in%d$k[ok])) {
        z <- d$k[ok]; tied <- abs(z*H-K*h)
        trace <- signif(rowSums(d$V)[ok],12)
        ratio <- signif(apply(sweep(d$V[ok,,drop=FALSE],2,d$V0,"/"),1,max),12)
        qm <- c(z[order(trace,tied,z)[1]],z[order(ratio,trace,tied,z)[1]])
      }
      stopifnot((length(ok)>0)==(min(2,h)+min(2,l)<=K),!length(ok)||all(qm%in%d$k[ok]))
      c(h,length(d$k),length(ok),d$kh,qm)
    },numeric(8)))
    colnames(ans) <- c("High","Options","Min2Options",methods[-1])
    as.data.frame(ans)
  }
  # Estimate on a paired sample. Truth is used for scoring and checks only.
  cell <- function(v,ci,mi) {
    X <- v$X; Y <- v$Y; n <- length(Y); n1 <- colSums(X); n0 <- n-n1
    H <- round(.03*n); K <- ceiling(.2*H)
    mech <- masks[mi,]; w0 <- mech$Age^X[,1]*mech$ASA^X[,3]*mech$Event^Y
    seed0 <- 17200000L+100000L*ci+2000L*mi
    # Small-budget feasibility requires high-ASA totals for three nested pool sizes.
    sizes <- c(H,22L,round(.05*n))
    raw <- t(vapply(seed0+I,function(seed){
      set.seed(seed,kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
      h <- order(-log(runif(n))/w0)[seq_len(max(sizes))]
      totals <- cumsum(X[h,3])[sizes]
      a <- h[seq_len(H)]
      c(a[order(runif(n)[a])],runif(1),totals)
    },numeric(H+4L)))
    ix <- raw[,seq_len(H),drop=FALSE]; coin <- raw[,H+1L]
    grid <- join(lapply(seq_along(sizes),function(j){
      size <- sizes[j]; high <- raw[,H+1L+j]
      need2 <- pmin(2,high)+pmin(2,size-high)
      pct <- c(10,20,30,50,75); k <- ceiling(size*pct/100)
      data.frame(Pool=c("Pct3","H22","Pct5")[j],H=size,BudgetPct=pct,K=k,
        Infeasible=vapply(k,function(b)sum(need2>b),numeric(1)))
    }))
    typ <- drop(1+X%*%c(1,2,4))
    code <- matrix(typ[ix],B,H); hidden <- matrix(Y[ix],B,H)
    N <- matrix(tabulate(typ,8),B,8,byrow=TRUE)
    E <- matrix(tabulate(typ[Y==1],8),B,8,byrow=TRUE)
    pool <- counts(code); missing <- counts(code,hidden)
    nv <- N-pool; yv <- E-missing
    pre <- t(vapply(I,function(i)fit(nv[i,],yv[i,],G),numeric(8)))
    stopifnot(max(abs(pre-ridge(nv,yv,G)))<1e-6)
    q <- quotas(code,pre,n1,n,K,coin)
    h <- q$High; l <- H-h
    stopifnot(all(h==raw[,H+2L]),all(q$Min2Options>=1))
    high <- code>4
    rankH <- t(apply(high,1,cumsum))
    rankL <- t(apply(!high,1,cumsum))
    C <- sweep(G,2,n0,"*")-sweep(1-G,2,n1,"*")
    truth <- E%*%C
    calc <- function(s) {
      if(s=="Random") {
        sel <- matrix(rep(seq_len(H)<=K,each=B),B,H)
        wt <- sel*(H/K)
        hs <- ls <- rep(FALSE,B)
      } else {
        b <- q[[s]]
        stopifnot(all(b<=h & K-b<=l & (h==0|b>0) & (l==0|K>b)))
        sel <- (high & rankH<=b) | (!high & rankL<=K-b)
        wt <- sel*(high*(h/pmax(1,b))+(!high)*(l/pmax(1,K-b)))
        hs <- h>1 & b==1
        ls <- l>1 & K-b==1
      }
      stopifnot(all(rowSums(sel)==K),all(wt[sel]>=1),max(abs(rowSums(wt)-H))<1e-9)
      reviewed <- counts(code,sel); event <- counts(code,sel*hidden)
      left <- pool-reviewed; known <- yv+event
      stopifnot(all(left>=0),all(rowSums(left)==H-K))
      rr <- (known+left*ridge(nv+reviewed,known,G))%*%C
      ht <- (yv+counts(code,wt*hidden))%*%C
      gd <- (yv+pool*pre+counts(code,wt*hidden)-counts(code,wt)*pre)%*%C
      # Independent recordwise check using pre-review predictions.
      p <- matrix(pre[I+(code-1)*B],B,H)
      for(j in 1:3) {
        cw <- wt*matrix(C[code,j],B,H)
        stopifnot(max(abs(ht[,j]-drop(yv%*%C[,j])-rowSums(cw*hidden)))<1e-6,
          max(abs(gd[,j]-drop((yv+pool*pre)%*%C[,j])-rowSums(cw*(hidden-p))))<1e-6)
      }
      lo <- known%*%C+left%*%pmin(C,0); hi <- known%*%C+left%*%pmax(C,0)
      stopifnot(all(lo<=truth & truth<=hi),all(rr>=lo-1e-7 & rr<=hi+1e-7))
      ae <- function(z) abs(sweep(z-truth,2,100/(n1*n0),"*"))
      outside <- function(z) rowSums(z<lo-1e-7 | z>hi+1e-7)>0
      project <- function(z) pmin(hi,pmax(lo,z))
      r <- ae(rr); a <- ae(ht); g <- ae(gd)
      ap <- ae(project(ht)); gp <- ae(project(gd))
      stopifnot(all(ap<=a+1e-10),all(gp<=g+1e-10))
      data.frame(Ridge=rowMeans(r),HT=rowMeans(a),GD=rowMeans(g),
        RidgeSq=rowMeans(r*r),HTSq=rowMeans(a*a),GDSq=rowMeans(g*g),
        HTOutside=outside(ht),GDOutside=outside(gd),HTProj=rowMeans(ap),GDProj=rowMeans(gp),
        HTProjSq=rowMeans(ap*ap),GDProjSq=rowMeans(gp*gp),
        HighSingle=hs,LowSingle=ls,MaxWeight=apply(wt,1,max))
    }
    list(q=q,grid=grid,loss=setNames(lapply(methods,calc),methods))
  }
  cohort <- function(ci) {
    v <- cohorts[[ci]]; check_cohort(v,ci)
    id <- c("CL01","CL02")[ci]; n <- length(v$Y); H <- round(n*.03)
    runs <- lapply(1:8,function(mi)cell(v,ci,mi))
    q <- join(lapply(runs,function(d)d$q))
    grid <- runs[[1]]$grid
    grid$Infeasible <- Reduce("+",lapply(runs,function(d)d$grid$Infeasible))
    losses <- setNames(lapply(methods,function(m)join(lapply(runs,function(d)d$loss[[m]]))),methods)
    stopifnot(all(q$Options>=1),!any(losses$ASA_Balanced$HighSingle|losses$ASA_Balanced$LowSingle))
    a <- data.frame(Cohort=id,N=n,H=H,K=ceiling(H*.2),Replicates=8*B,One=sum(q$Options==1),
      Multiple=sum(q$Options>1),MeanOptions=mean(q$Options),Agree=sum(q$AOptimal_RD==q$Maximin_RD),
      EmptyHigh=sum(q$High==0),SingleHigh=sum(q$High==1),Min2Forced=sum(q$Min2Options==1))
    m <- join(lapply(methods[1:4],function(s){
      z <- losses[[s]]; d <- z$HT-z$Ridge; f <- z$GD-z$Ridge
      data.frame(Cohort=id,Design=s,Replicates=nrow(z),Ridge=mean(z$Ridge),HT=mean(z$HT),GD=mean(z$GD),
        HTminusRidge=mean(d),HT_MCSE=mcse(d),GDminusRidge=mean(f),GD_MCSE=mcse(f))
    }))
    p <- join(lapply(methods[1:4],function(s){
      z <- losses[[s]]
      data.frame(Cohort=id,Design=s,Replicates=nrow(z),HTOutside=sum(z$HTOutside),GDOutside=sum(z$GDOutside),
        ProjectedHT_MAE=mean(z$HTProj),ProjectedGD_MAE=mean(z$GDProj),
        HTdropPct=100*(1-mean(z$HTProjSq)/mean(z$HTSq)),GDdropPct=100*(1-mean(z$GDProjSq)/mean(z$GDSq)),
        HTOutsideSharePct=100*sum(z$HTSq[z$HTOutside])/sum(z$HTSq),
        GDOutsideSharePct=100*sum(z$GDSq[z$GDOutside])/sum(z$GDSq))
    }))
    singles <- join(lapply(methods[3:4],function(s){
      z <- losses[[s]]
      join(lapply(c(TRUE,FALSE),function(f){
        w <- z[(z$HighSingle|z$LowSingle)==f,]
        if(!nrow(w))return(NULL)
        data.frame(Cohort=id,Design=s,Singleton=f,N=nrow(w),MaxWeight=max(w$MaxWeight),
          HT_MAE=mean(w$HT),GD_MAE=mean(w$GD),GD_RMSE=sqrt(mean(w$GDSq)))
      }))
    }))
    changes <- join(lapply(methods[3:4],function(s){
      t <- paste0(s,"_Min2"); z <- losses[[s]]; w <- losses[[t]]; d <- w$Ridge-z$Ridge
      changed <- q[[s]]!=q[[t]]
      stopifnot(all(changed==(z$HighSingle|z$LowSingle)),!any(w$HighSingle|w$LowSingle),
        all(abs(d[!changed])<1e-8),all(abs(w$GD[!changed]-z$GD[!changed])<1e-8),
        all(abs(w$HT[!changed]-z$HT[!changed])<1e-8))
      data.frame(Cohort=id,Design=s,Replicates=nrow(z),Changed=sum(changed),
        DeltaRidge=mean(d),MCSE=mcse(d),DeltaHT=mean(w$HT-z$HT),DeltaGD=mean(w$GD-z$GD),
        Min2Ridge=mean(w$Ridge),HighN=sum(z$HighSingle),LowN=sum(z$LowSingle),
        HighDelta=if(any(z$HighSingle))mean(d[z$HighSingle]) else NA_real_,
        LowDelta=if(any(z$LowSingle))mean(d[z$LowSingle]) else NA_real_)
    }))
    tail <- join(lapply(methods[c(4,6)],function(s){
      z <- losses[[s]]
      j <- order(-z$Ridge,seq_len(nrow(z)))[seq_len(ceiling(.05*nrow(z)))]
      data.frame(Cohort=id,Design=s,Replicates=nrow(z),TopN=length(j),
        MSEsharePct=100*sum(z$RidgeSq[j])/sum(z$RidgeSq),MSEcontribution=sum(z$RidgeSq[j])/nrow(z))
    }))
    list(S2_1_Allocation=a,S2_2_Error=m,S2_3_Projection=p,S2_4_Singleton=singles,
         S2_5_Min2=changes,S2_Tail=tail,S2_Feasibility=data.frame(Cohort=id,Replicates=8*B,grid))
  }
  both <- lapply(1:2,cohort)
  out <- Map(function(a,b)join(list(a,b)),both[[1]],both[[2]])

  # Compare only completed estimates against displayed Appendix S2 values.
  # No reference values enter selection, fitting or computation of losses.
  if(full) {
    check <- function(x,values,digits) {
      actual <- as.matrix(x)
      ref <- matrix(values,ncol=ncol(actual),byrow=TRUE)
      stopifnot(length(values)==length(actual),length(digits)==ncol(actual))
      ok <- vapply(seq_along(digits),function(j) {
        all(round(actual[,j],digits[j])==ref[,j])
      },logical(1))
      if(!all(ok))stop("S2 displayed values differ for ",paste(colnames(actual)[!ok],collapse=", "),
                       ". Check cohort order and software versions.")
      length(values)
    }
    checked <- c(
      check(out[[1]][,c(2:4,6:9)],c(
        2369,71,15,0,8000,13.258,6545,
        771,23,5,2333,5667,2.715,2389),c(0,0,0,0,0,3,0)),
      check(out[[2]][,4:10],c(
        0.3122,0.3842,0.3746,0.0720,0.0026,0.0624,0.0026,
        0.3401,0.4217,0.4159,0.0816,0.0030,0.0758,0.0029,
        0.3114,0.3740,0.3680,0.0627,0.0026,0.0567,0.0025,
        0.3119,0.3734,0.3673,0.0615,0.0026,0.0554,0.0025,
        0.5535,0.9959,1.0040,0.4424,0.0088,0.4505,0.0084,
        0.4512,0.7970,0.7979,0.3458,0.0066,0.3467,0.0064,
        0.4456,0.7809,0.7812,0.3353,0.0065,0.3356,0.0063,
        0.5204,0.8899,0.8890,0.3694,0.0070,0.3685,0.0068),rep(4,7)),
      check(out[[3]][,4:9],c(
        26,21,0.3840,0.3745,0.24,0.13,
        77,59,0.4208,0.4153,1.08,0.75,
        15,13,0.3739,0.3679,0.22,0.14,
        14,13,0.3732,0.3672,0.22,0.14,
        893,999,0.9118,0.9292,27.33,25.27,
        739,1810,0.7689,0.7741,9.00,7.67,
        828,1673,0.7479,0.7535,12.31,10.65,
        486,1048,0.8767,0.8783,2.90,2.35),c(0,0,4,4,2,2)),
      check(out[[4]][,4:8],c(
        167,8.00,0.5679,0.5538,0.6929,
        7833,7.00,0.3699,0.3641,0.4954,
        152,8.00,0.5573,0.5439,0.6814,
        7848,6.50,0.3698,0.3639,0.4955,
        324,16.00,1.2069,1.2204,2.0137,
        7676,9.50,0.7630,0.7627,1.2027,
        3930,5.25,0.8438,0.8479,1.4220,
        4070,6.50,0.9343,0.9286,1.5725),c(0,2,4,4,4)),
      check(out[[5]][,4:8],c(
        167,0.00031,0.00006,0.00041,0.00041,
        152,0.00027,0.00005,0.00048,0.00046,
        324,0.00012,0.00054,-0.00205,-0.00229,
        3930,-0.04270,0.00164,-0.06488,-0.06506),c(0,5,5,5,5)))
    a <- out[[1]]; p <- out[[3]]; d <- out[[5]]; w <- out[[6]]; h <- out[[7]]
    stopifnot(a$EmptyHigh[2]==1094,a$SingleHigh[2]==1239,all(a$Min2Forced==c(2,3457)),
      round(p$HTOutsideSharePct[5],2)==51.08,all(d$HighN[3:4]==c(55,3930)),all(d$LowN[3:4]==c(269,0)),
      all(round(d$HighDelta[3:4],4)==c(-0.2628,-0.0869)),round(d$LowDelta[3],4)==0.0573,
      round(d$Min2Ridge[4],4)==0.4777,all(w$TopN==400),
      all(round(w$MSEsharePct[3:4],2)==c(40.84,45.43)),
      all(round(w$MSEcontribution[3:4],4)==c(0.2953,0.2817)),
      all(h$Infeasible[h$K!=3]==0),all(h$Infeasible[h$K==3]==c(7747,5667,5556)))
    out$S2_Checks <- data.frame(Table=names(out)[1:5],NumbersChecked=checked,Match=TRUE)
  }
  out
}

# Exact finite-pool sensitivity, original windows (Appendix S3) and Figure 4.
# Requires gate(), model, fit() and design() from the common reproduction code.
# "Shared" is a mixture weight. These are hypothetical label distributions.
# The caller writes aggregate output. No patient-level values are returned.
verify_weights <- function(inputs, cohorts, output_dir, full=FALSE) {
bind <- function(x) do.call(rbind,x)
clean <- function(d,need) {
  stopifnot(is.data.frame(d),!anyDuplicated(names(d)),all(need %in% names(d)))
  lapply(d[need],function(v) {
    v <- trimws(as.character(v))
    v[!nzchar(v)] <- NA_character_
    v
  })
}
x <- clean(inputs[[1]],c("Fuga_unificado","grado_fuga","asa","edad","sexo","diagnostico_60"))
z <- clean(inputs[[3]],c("AL_GradeABC","AL_subtype","AL_duration","Early_delay_AL","age","sex_coding","ASA","DM"))
u <- x$Fuga_unificado%in%"1"&is.na(x$grado_fuga)
keep <- !is.na(x$Fuga_unificado)&!is.na(x$asa)
bc <- function(x)x%in%c("B","C")
A <- list(X=cbind(Age70=as.numeric(x$edad)>=70,Sex1=x$sexo=="V",ASA3=x$asa%in%c("ASA 3","ASA 4"))[keep,]*1L,
 Y=bc(x$grado_fuga)[keep],U=u[keep])
B <- list(X=cbind(Age70=as.numeric(z$age)>=70,Sex1=z$sex_coding=="1",ASA3=z$ASA=="3",DM=z$DM=="1")*1L,
 Y=z$AL_subtype!="0"&bc(z$AL_GradeABC),U=z$AL_subtype=="0"&bc(z$AL_GradeABC))
stopifnot(sum(A$U)==18,sum(B$U)==22,sum(A$Y)==126,sum(B$Y)==133,nrow(A$X)==2387,nrow(B$X)==2035)
A$rare <- x$diagnostico_60[u]=="Reintervenci\u00f3n"
B$rare <- z$AL_GradeABC[B$U]=="B"
stopifnot(!anyNA(A$rare),!anyNA(B$rare),length(unique(A$rare))==2,
          length(unique(B$rare))==2,all(x$diagnostico_60[u] %in% c("TAC/ EnemaTC","Reintervenci\u00f3n")))

stopifnot(!anyNA(A$X),!anyNA(B$X),!anyNA(B$U),!anyNA(B$Y),
          all(A$X[!A$U,]==cohorts[[1]]$X),all(A$Y[!A$U]==cohorts[[1]]$Y),
          all(colSums(B$X)>0 & colSums(B$X)<nrow(B$X)))
day <- as.numeric(z$AL_duration)
pos <- bc(z$AL_GradeABC)
stopifnot(all(is.finite(day[pos])),all(z$Early_delay_AL[pos]%in%c("1","2")),
          all((day[pos]<=30)==(z$Early_delay_AL[pos]=="1")))
# The bridge retains all fixed events and changes only the unresolved pool.
bridge <- B
bridge$U <- B$U & day<=30
day30 <- bridge
day30$Y <- B$Y & day<=30
stopifnot(all(day30$U<=B$U),all(day30$Y<=B$Y),!any(day30$U & day30$Y))
# Only the original windows are reweighted. M = imaging in CL01, C in CL03.
# S = reoperation in CL01, B in CL03. S13 is the equal-probability anchor.
pp <- c(.1,.25,.5,.75,.9)
scen <- expand.grid(Pmain=pp,Psmall=pp,Shared=c(0,.25,.75),KEEP.OUT.ATTRS=FALSE)
scen$Scenario <- sprintf("S%02d",seq_len(nrow(scen)))
scen$CrossCorr <- with(scen,Shared*(pmin(Pmain,Psmall)-Pmain*Psmall)/sqrt(Pmain*(1-Pmain)*Psmall*(1-Psmall)))
anchorID <- with(scen,which(Pmain==.5&Psmall==.5&Shared==0))

# A mixed-radix grid of counts. Each row represents many exchangeable subsets.
grid <- function(cap)as.matrix(expand.grid(lapply(cap,function(k)0:k),KEEP.OUT.ATTRS=FALSE))
rad <- function(cap)head(cumprod(c(1,cap+1)),-1)
mult <- function(g,cap)Reduce("*",lapply(seq_along(cap),function(j)round(choose(cap[j],g[,j]))))
add <- function(x,y)sweep(x,2,y,"+")
mul <- function(x,y)sweep(x,2,y,"*")
low <- function(x)pmin(x[,1],x[,2],x[,3])

analyse <- function(d,co,weighted=TRUE){
 X <- d$X[,1:3];Y <- d$Y;u <- d$U;Z <- X[u,];N <- nrow(X);H <- nrow(Z);n1 <- colSums(X);n0 <- N-n1
 G <- as.matrix(expand.grid(rep(list(0:1),3)))
 cell <- drop(1+X%*%c(1,2,4));code <- cell[u]

 # Group information for weighting never enters selection.
 if(!weighted) d$rare <- rep(FALSE,H)
 cls <- code+8L*d$rare;ix <- match(cls,sort(unique(cls)))
 special <- as.integer(sort(unique(cls))>8)
 T <- Z[match(seq_len(max(ix)),ix),,drop=FALSE]
 cap <- tabulate(ix);M <- grid(cap);K <- rowSums(M);cnt <- mult(M,cap);radix <- rad(cap)
 stopifnot(all(drop(M%*%radix)==seq_len(nrow(M))-1),all(M+M[nrow(M):1,]==matrix(cap,nrow(M),length(cap),byrow=TRUE)))
 stopifnot(sum(cnt)==2^H,all(as.vector(rowsum(cnt,K))==round(choose(H,0:H))))
 C <- add(T*N,-n1);sc <- 100/(n1*n0);W <- mul(abs(C),sc)
 R <- mul(W,1/drop(cap%*%W));val <- rowMeans(R)
 gain <- M%*%R;avg <- rowMeans(gain);weak <- low(gain)
 top <- c(0,cumsum(sort(val[ix],decreasing=TRUE)))
 base <- colSums(X[Y,,drop=FALSE])*N-sum(Y)*n1
 anchor <- ceiling(.2*H)

 # Compute the policy once at the 20% ceiling. Only observed outcomes enter.
 high <- unname(n1[3])
 eh <- sum(X[Y,3])
 decision <- gate(N,high,H,sum(Z[,3]),eh,sum(Y)-eh,top[anchor+1])
 small <- high/N <= .10
 branch <- c(P10=small, Gate_Full0=unname(decision$use), P10_VisibleStructure=small && sum(Z[,3])>0)
 policy <- data.frame(Window=co,N=N,Base=sum(Y),Unresolved=H,Assignments=sum(cnt),
      SmallerGroup=if(weighted)sum(d$rare) else NA_integer_,HighASA=high,
      Prevalence=high/N,Budget=anchor,Score=unname(decision$score),GreedyBranch=unname(decision$use))
 # Sequential maximin with the 95% prefix constraint. Ties use original order.
 gr <- integer()
 current <- numeric(3)
 for(k in seq_len(H)){
    pool <- setdiff(seq_len(H),gr)
    candidate <- add(R[ix[pool],,drop=FALSE],current)
    ok <- which(rowMeans(candidate)>=(.95-1e-11)*top[k+1])
    stopifnot(length(ok)>0)
    chosen <- ok[order(-round(low(candidate)[ok],12),-round(rowMeans(candidate)[ok],12),pool[ok])[1]]
    gr <- c(gr,pool[chosen])
    current <- candidate[chosen,]
 }
 fitted <- fit(tabulate(cell[!u],8),tabulate(cell[!u&Y],8),G)
 prob <- fitted[code]
 q <- prob*(1-prob)
 ord <- list(StaticWidth=order(-round(round(rowMeans(W[ix,]),12)*1e9),seq_len(H)),Greedy95=gr,
  Uncertainty=order(-signif(q,12),seq_len(H)),ExpectedVariance_RD=order(-signif(rowSums(W[ix,]^2*q),12),seq_len(H)))

 # Joint resolution depends on observed labels, midpoint error on remaining
 # labels. Compute each marginal exactly using the complementary count grid.
 labs <- c("Joint","AgeResolved","SexResolved","ASAResolved","MidpointMAEpp","AgeMAEpp","SexMAEpp","ASAMAEpp")

 params <- if(weighted)scen[1:25,] else scen[anchorID,]
 ids <- if(weighted)scen$Scenario else scen$Scenario[anchorID]
 ns <- length(ids)
 p1 <- params$Pmain;p2 <- params$Psmall
 sharedW <- rbind(1-pmax(p1,p2),pmax(p1-p2,0),pmax(p2-p1,0),pmin(p1,p2))
 stopifnot(max(abs(colSums(sharedW)-1))<1e-12)
 block <- function(i){
  m <- M[i,];left <- cap-m;w <- grid(m);mults <- mult(w,m)
  r <- drop(w%*%special);s <- rowSums(w)-r
  wc <- w%*%C
  lo <- add(wc,base+drop(left%*%pmin(C,0)));hi <- add(wc,base+drop(left%*%pmax(C,0)))
  hit <- lo>0 | hi<0
  stopifnot(all(hit==(sign(lo)==sign(hi))))
  err <- mul(abs(add(wc,-drop(m%*%C)/2)),sc)
  values <- cbind(rowSums(hit)==3,hit,rowMeans(err),err)

   if(!weighted) return(drop(crossprod(mults/2^sum(m),values)))
   # Independent labels: group-wise binomial multiplicities.
  nr <- sum(m*special);n <- sum(m)-nr
  wt <- exp(outer(s,log(p1))+outer(n-s,log1p(-p1))+outer(r,log(p2))+outer(nr-r,log1p(-p2)))*mults

   # One common uniform threshold gives four possible group patterns.
  rr <- rad(m);jj <- 1+c(0,sum(m*(1-special)*rr),sum(m*special*rr),sum(m*rr))
  stopifnot(max(abs(colSums(wt)-1))<1e-10,max(abs(drop(crossprod(wt,s))-n*p1))<1e-9,
   max(abs(drop(crossprod(wt,r))-nr*p2))<1e-9,all(s[jj]==c(0,n,0,n)),all(r[jj]==c(0,0,nr,nr)))
  ind <- crossprod(wt,values);shared <- crossprod(sharedW,values[jj,,drop=FALSE])
  as.vector(rbind(ind,.75*ind+.25*shared,.25*ind+.75*shared))
 }

 D <- t(vapply(seq_len(nrow(M)),block,numeric(ns*length(labs))))
 errCols <- (4*ns+1):ncol(D)
 D[,errCols] <- D[nrow(D):1,errCols]
 stopifnot(all(is.finite(D)),min(D)> -1e-10,max(D[,1:(4*ns)])<1+1e-9,
   max(abs(D[nrow(D),errCols]))<1e-9)
 V <- cbind(Mean=avg,Weak=weak,D)

 rules <- list()
 # For a random rule, count each subset equally. For a stratified rule,
 # condition on high-ASA allocation first, then average over both coin values.
 for(k in 0:H){
  idx <- which(K==k)
  mix <- function(ii)drop(crossprod(cnt[ii]/sum(cnt[ii]),V[ii,,drop=FALSE]))
  one <- function(selected)1+sum(tabulate(ix[selected],length(cap))*radix)
  random <- mix(idx);stopifnot(abs(random[1]-k/H)<1e-10)
  ans <- list(Random=random)
  for(nm in names(ord))ans[[nm]] <- V[one(ord[[nm]][seq_len(k)]),]
  for(nm in names(branch))ans[[nm]] <- if(branch[nm])ans$Greedy95 else random
  stopifnot(ans$Greedy95[1]+1e-10>=.95*top[k+1])
  if(k>=2){
   draw <- function(coin)design(Z,n1,N,prob,k,coin)
   d1 <- draw(.25);d2 <- draw(.75)
   nh <- drop(M[idx,,drop=FALSE]%*%T[,3])
   for(j in 1:3){
    nm <- names(d1$kh)[j];h1 <- d1$kh[j];h2 <- d2$kh[j]
    ans[[nm]] <- (mix(idx[nh==h1])+mix(idx[nh==h2]))/2
   }
   for(nm in c("Uncertainty","ExpectedVariance_RD"))stopifnot(max(abs(ans[[nm]]-V[one(d1$sel[[nm]]),]))<1e-9)
  }
  if(k==0)for(nm in names(c(ASA_Balanced=1,AOptimal_RD=1,Maximin_RD=1)))ans[[nm]] <- random
  data <- bind(ans)
  data[abs(data-1)<1e-14] <- 1;data[abs(data)<1e-14] <- 0
  getMetric <- function(j)as.vector(t(data[,2+(j-1)*ns+seq_len(ns),drop=FALSE]))
  v <- data.frame(Cohort=co,K=k,Method=rep(names(ans),each=ns),Scenario=rep(ids,length(ans)),
    Mean=rep(data[,1],each=ns),Weak=rep(data[,2],each=ns))
  for(j in seq_along(labs))v[[labs[j]]] <- getMetric(j)
  v$BestSubsetMAE <- rep(apply(D[idx,4*ns+seq_len(ns),drop=FALSE],2,min),length(ans))
  v$MaxSubsetJoint <- rep(apply(D[idx,seq_len(ns),drop=FALSE],2,max),length(ans))
  v$MAERegret <- v$MidpointMAEpp-ave(v$MidpointMAEpp,v$Scenario,FUN=min)
  v$JointRegret <- ave(v$Joint,v$Scenario,FUN=max)-v$Joint
  v$DeltaRandom <- v$MidpointMAEpp-rep(v$MidpointMAEpp[v$Method=="Random"],length(ans))
  v$DeltaStatic <- v$MidpointMAEpp-rep(v$MidpointMAEpp[v$Method=="StaticWidth"],length(ans))
  stopifnot(all(v$Joint<=v$MaxSubsetJoint+1e-9),all(v$MidpointMAEpp>=v$BestSubsetMAE-1e-9))
  rules[[k+1]] <- v
 }
 tab <- bind(rules)
 stopifnot(nrow(tab)==ns*(11*(H+1)-3))

 # Only nested paths admit a first-passage cost. Sum unresolved probabilities.
 cost <- bind(lapply(c("Random",names(ord),names(branch)),function(m){
  v <- tab[tab$Method==m,];J <- matrix(v$Joint,ns)
  stopifnot(min(J[,-1]-J[,-ncol(J)])> -1e-9)
  post <- if(m=="Random"||(m%in%names(branch)&&!branch[[m]])){
   ii <- K<H
   drop(crossprod(cnt[ii]/choose(H,K[ii])*(1-avg[ii])/(H-K[ii]),D[ii,seq_len(ns),drop=FALSE]))
  } else drop(J[,1:H]%*%diff(v$Mean[v$Scenario==ids[1]]))
  data.frame(Cohort=co,Method=m,Scenario=ids,MeanJointCost=rowSums(1-J),PostStopMeanGain=post)
 }))
 cost$CostRegret <- cost$MeanJointCost-ave(cost$MeanJointCost,cost$Scenario,FUN=min)

 if(co=="CL01") stopifnot(max(abs(cost$MeanJointCost))<1e-9)
 robust <- bind(lapply(split(tab,interaction(tab$K,tab$Method,drop=TRUE)),function(v){
   stopifnot(nrow(v)==ns)
   data.frame(Cohort=co,K=v$K[1],Method=v$Method[1],Mean=v$Mean[1],Weak=v$Weak[1],
    MinMAE=min(v$MidpointMAEpp),MaxMAE=max(v$MidpointMAEpp),MaxRegret=max(v$MAERegret),
    WorstRegretID=v$Scenario[which.max(v$MAERegret)],MaxLossVsRandom=max(v$DeltaRandom),
    MinJoint=min(v$Joint),MaxJoint=max(v$Joint),MaxJointRegret=max(v$JointRegret),
    BetterRandom=sum(v$DeltaRandom< -1e-10),WorseRandom=sum(v$DeltaRandom>1e-10),
    BetterStatic=sum(v$DeltaStatic< -1e-10),WorseStatic=sum(v$DeltaStatic>1e-10),
    TiedBest=sum(v$MAERegret<1e-10))
 }))

 # At fixed size, decreasing mean contribution gives the largest possible
 # cumulative gain at every prefix. Delete the lowest contribution to test
 # the preceding prefix. The grid index decreases at each deletion.
 terminal <- avg+1e-11>=.95*top[K+1]
 valid <- terminal
 for(i in which(K>0)){
    last <- which.min(ifelse(M[i,]>0,val,Inf))
    valid[i] <- terminal[i] && valid[i-radix[last]]
 }
 gx <- tab[tab$Scenario=="S13" & tab$Method=="Greedy95",]
 benchmarks <- bind(lapply(1:H,function(k){
    data.frame(Window=co,K=k,Unrestricted=max(weak[K==k]),Terminal=max(weak[K==k&terminal]),
          Prefix=max(weak[K==k&valid]),Greedy95=gx$Weak[gx$K==k])
 }))
 # Additional direct check of all 32 assignments for the first five choices.
 # Return counts only. No record identifiers or patient-level data are written.
 ix5 <- gr[1:5]
 Y5 <- grid(rep(1,5))
 known <- add(Y5%*%C[ix[ix5],],base)
 rem <- C[ix[-ix5],,drop=FALSE]
 L5 <- add(known,colSums(pmin(rem,0)))
 H5 <- add(known,colSums(pmax(rem,0)))
 resolved <- L5>0 | H5<0
 joint <- rowSums(resolved)==3
 pat <- data.frame(Window=co,Base=sum(Y),Unresolved=H,Assignments=nrow(Y5),
      Age=sum(resolved[,1]),Sex=sum(resolved[,2]),ASA=sum(resolved[,3]),
      JointCount=sum(joint),JointAgeNegative=sum(joint&H5[,1]<0),
      JointASAPositive=sum(joint&L5[,3]>0),JointASANegative=sum(joint&H5[,3]<0),
      JointFraction=mean(joint))
 stopifnot(abs(gx$Joint[gx$K==5]-mean(joint))<1e-10)
 if(co=="Day30") stopifnot(pat$JointAgeNegative==pat$JointCount,pat$JointCount==19)
 list(Results=tab,Stopping=cost,Robust=robust,Policy=policy,Patterns=pat,Benchmark=benchmarks)
}
a <- analyse(A,"CL01")
b <- analyse(B,"CL03")
w <- analyse(bridge,"Bridge",FALSE)
t30 <- analyse(day30,"Day30",FALSE)
policy <- rbind(a$Policy,b$Policy,w$Policy,t30$Policy)
patterns <- rbind(b$Patterns,w$Patterns,t30$Patterns)
bench <- rbind(a$Benchmark,b$Benchmark)
stopifnot(all(patterns$JointCount==c(0,0,19)),nrow(bench)==40,
          all(abs(bench$Prefix-bench$Greedy95)<=1e-11))
res <- rbind(a$Results,b$Results)
rob <- rbind(a$Robust,b$Robust)
cost <- rbind(a$Stopping,b$Stopping)
# For the window curves, S13 assigns all binary label vectors equal weight.
curves <- rbind(b$Results[b$Results$Scenario=="S13",],w$Results,t30$Results)
names(curves)[1] <- "Window"
rd <- function(d,label){
  X <- d$X
  n <- colSums(X)
  coef <- function(y)100*(colSums(X[y,,drop=FALSE])/n - (sum(y)-colSums(X[y,,drop=FALSE]))/(nrow(X)-n))
  data.frame(Window=label,Factor=c("Age70","Male","HighASA","Diabetes"),Denominator=nrow(X),
       FixedEvents=sum(d$Y),Unresolved=sum(d$U),RD_BasePP=coef(d$Y),RD_AllPP=coef(d$Y|d$U),row.names=NULL)
}
effects <- rbind(rd(B,"CL03"),rd(bridge,"Bridge"),rd(day30,"Day30"))
# Independent numerical checks of the published five-review contrasts.
d <- subset(rob,Cohort=="CL03"&K==5)
s <- subset(rob,Cohort=="CL03"&K>0&K<22&Method=="Greedy95")
ex <- subset(res,Cohort=="CL03"&Method=="Gate_Full0"&DeltaRandom>1e-10)
ex <- merge(ex,scen,by="Scenario",sort=FALSE)
match0 <- subset(res,Cohort=="CL03"&Method=="Gate_Full0"&Scenario%in%scen$Scenario[scen$Shared==0])
ref <- match(paste(ex$K,sprintf("S%02d",match(ex$Scenario,scen$Scenario)-50L)),
             paste(match0$K,match0$Scenario))
ex$DeltaIndependent <- match0$DeltaRandom[ref]
ex$Crossover <- -ex$Shared*ex$DeltaIndependent/(ex$DeltaRandom-ex$DeltaIndependent)
stopifnot(nrow(res)==34200L,all(policy$GreedyBranch==c(FALSE,TRUE,TRUE,TRUE)),
          nrow(d)==11,d$WorseStatic[d$Method=="Gate_Full0"]==75,
          sum(s$BetterRandom)==1567,sum(s$WorseRandom)==8,
          nrow(ex)==8,all(ex$Shared==.75),sum(ex$K==9)==6,sum(ex$K==10)==2,
          all(ex$Crossover>.25 & ex$Crossover<.75),
          all(s$BetterStatic[match(5:8,s$K)]==c(0,16,45,61)),
          sum(subset(curves,K==5&Window=="Day30")$Joint==19/32)==6,
          all(subset(curves,K==5&Window!="Day30")$MaxSubsetJoint==0),
          abs(max(res$MidpointMAEpp[res$K==5 & res$Method=="ExpectedVariance_RD"])-.3218)<.000051)
# Return all 11 methods at budget five for the original CL03 window.
d$ReferenceMAE <- subset(res,Cohort=="CL03"&K==5&Scenario=="S13")$MidpointMAEpp[
    match(d$Method,subset(res,Cohort=="CL03"&K==5&Scenario=="S13")$Method)]
out <- list(S3_Policy=policy,S3_Scenarios=scen,S3_Budgets=rob,S3_Results=res,
            S3_Stopping=cost,S3_Exceptions=ex,Figure4_Effects=effects,
            Figure4_Curves=curves,Figure4D=d,Figure4B=patterns,S1_RealPools=bench)
lapply(out,function(v){rownames(v) <- NULL; v})
}

# Supplementary Appendix S1. Counts and integer arithmetic only.
# Setting full=TRUE adds the complete bounded composition enumeration.
verify_compositions <- function(output_dir,full=FALSE,profiles) {
 G <- as.matrix(expand.grid(rep(list(0:1),3),KEEP.OUT.ATTRS=FALSE))
 cap <- as.numeric(tabulate(drop(1+profiles%*%c(1,2,4)),8))
 N <- sum(cap)
 n1 <- drop(cap%*%G)
 n0 <- N-n1
 budgets <- c(3L,5L,7L,11L)
 stopifnot(N==771,all(n1==colSums(profiles)),all(n0>0 & n1>0))
 # Generate bounded four-type layers. Verify cardinalities by convolution.
 layer <- function(h,b){
   a <- as.matrix(expand.grid(lapply(b[1:3],function(m)0:min(h,m))))
   v <- h-rowSums(a)
   cbind(a,v)[v>=0&v<=b[4],,drop=FALSE]
 }
 number <- function(h,b){
   p <- c(1,rep(0,h))
   for(k in b){
     oldp <- p
     for(i in 0:h)p[i+1] <- sum(oldp[(i-min(k,i)):i+1])
   }
   p[h+1]
 }

 # Common denominator L makes prefix tests and final score comparisons exact.
 prepare <- function(C,G,n1,N,budgets,ratio=c(19,20)){
   n <- nrow(C); I <- seq_len(n); H <- rowSums(C)
   stopifnot(all(H==23),ncol(C)==8,all(C>=0),all(C==floor(C)),all(n1>0 & n1<N))
   M <- C%*%G
   den <- sweep(M,2,N-n1,"*")+sweep(H-M,2,n1,"*")
   L <- den[,1]*den[,2]*den[,3]
   stopifnot(all(3*ratio[2]*L<2^53))
   W <- lapply(1:3,function(j)(L/den[,j]) %o% ifelse(G[,j]==1,N-n1[j],n1[j]))
   for(w in W)stopifnot(all(rowSums(w*C)==L))
   V <- W[[1]]+W[[2]]+W[[3]]
   ord <- matrix(order(rep(I,8),-as.vector(V),method="radix"),n,8,byrow=TRUE)
   K <- max(budgets)
   top <- matrix(0,n,K);used <- numeric(n)
   for(j in 1:8){
     e <- ord[,j]
     for(k in seq_len(K))top[,k] <- top[,k]+pmin(C[e],pmax(0,k-used))*V[e]
     used <- used+C[e]
   }
   list(C=C,W=W,V=V,ord=ord,L=L,top=top,B=budgets,p=ratio[1],q=ratio[2])
 }
 environment(prepare) <- baseenv()

 # Greedy95 selects in type-number order for residual ties. Each candidate
 # swap is checked against every prefix, ordered by decreasing individual mean.
 chooseOne <- function(d){
   C <- d$C; W <- d$W; V <- d$V; L <- d$L
   n <- nrow(C);I <- seq_len(n)
   rem <- C; x <- y <- z <- pathG <- numeric(n)
   ans <- list()
   for(k in seq_len(max(d$B))){
     a <- W[[1]]+x;b <- W[[2]]+y;c0 <- W[[3]]+z
     s <- a+b+c0
     good <- d$q*s>=d$p*d$top[,k] & rem>0
     stopifnot(all(good==((s/d$top[,k]>=d$p/d$q-1e-11)&rem>0)))
     low <- pmin(a,b,c0)
     low[!good] <- -1
     u <- low[I+(max.col(low,"first")-1L)*n]
     stopifnot(all(u>=0))
     eq <- round(low/L,12)==round(u/L,12)&good
     q <- round(s/(3*L),12)
     q[!eq] <- -1
     j <- max.col(q,"first")
     idx <- I+(j-1L)*n
     rem[idx] <- rem[idx]-1
     x <- a[idx]; y <- b[idx];z <- c0[idx]
     pathG <- pathG*10+j
     if(!k%in%d$B)next
     sel <- C-rem
     g <- pmin(x,y,z); baseSum <- x+y+z
     swap <- g; pathS <- pathG; pair <- integer(n)
     count <- integer(n); short <- vector("list",64)
     for(i in 1:8){
       take <- which(sel[,i]>0)
       if(!length(take))next
       for(j in setdiff(1:8,i)){
         r <- take[rem[take,j]>0]
         if(!length(r))next
         count[r] <- count[r]+1L
         sum2 <- baseSum[r]+(V[r,j]-V[r,i])
         r <- r[d$q*sum2>=d$p*d$top[r,k]]
         if(!length(r))next
         m <- pmin(x[r]-W[[1]][r,i]+W[[1]][r,j],y[r]-W[[2]][r,i]+W[[2]][r,j],
                   z[r]-W[[3]][r,i]+W[[3]][r,j])
         ok <- m>g[r]
         if(any(ok))short[[8*(i-1)+j]] <- cbind(r[ok],i,j,m[ok])
       }
     }
     alt <- do.call(rbind,short)
     if(!is.null(alt)){
       r <- alt[,1]; a <- sel[r,,drop=FALSE]; ii <- seq_along(r)
       pos <- cbind(ii,alt[,2]);a[pos] <- a[pos]-1
       pos <- cbind(ii,alt[,3]);a[pos] <- a[pos]+1
       ok <- rep(TRUE,length(r)); seqS <- av <- numeric(length(r))
       for(l in seq_len(k)){
         scores <- V[r,,drop=FALSE];scores[a==0] <- -1
         j <- max.col(scores,"first");loc <- cbind(ii,j)
         av <- av+scores[loc]
         ok <- ok & d$q*av>=d$p*d$top[r,l]
         seqS <- seqS*10+j
         a[loc] <- a[loc]-1
       }
       ix <- which(ok)
       if(length(ix)){
         ix <- ix[order(r[ix],-alt[ix,4],-av[ix],seqS[ix],method="radix")]
         ix <- ix[!duplicated(r[ix])]
         q <- r[ix];swap[q] <- alt[ix,4];pathS[q] <- seqS[ix]
         pair[q] <- 10*alt[ix,2]+alt[ix,3]
       }
     }
     ans[[as.character(k)]] <- data.frame(Gnum=g,Snum=swap,GreedyPath=pathG,SwapPath=pathS,
           Move=pair,Candidates=count+1L)
   }
   ans
 }
 environment(chooseOne) <- baseenv()

 # Independently enumerate feasible type multisets in decreasing mean order.
 # Each multiset is visited once. A failed prefix excludes every extension.
 exact <- function(d){
   C <- d$C;V <- d$V;W <- d$W;ord <- d$ord
   n <- nrow(C);I <- seq_len(n)
   pool <- I; last <- copies <- ax <- ay <- az <- seqcode <- numeric(n)
   ans <- list()
   for(k in seq_len(max(d$B))){
     parts <- vector("list",8)
     for(j in 1:8){
       id <- ord[pool,j]
       cnt <- (last==j)*copies+1
       s <- ax+ay+az+V[id]
       can <- last<=j & cnt<=C[id]
       top <- d$top[pool,k]
       valid <- d$q*s>=d$p*top
       stopifnot(!any(can & !valid & s/top>=d$p/d$q-1e-11))
       take <- which(can & valid)
       if(!length(take))next
       e <- id[take]
       parts[[j]] <- cbind(pool[take],j,cnt[take],ax[take]+W[[1]][e],
           ay[take]+W[[2]][e],az[take]+W[[3]][e],seqcode[take]*10+(e-1)%/%n+1)
     }
     u <- do.call(rbind,parts)
     pool <- u[,1];last <- u[,2];copies <- u[,3]
     ax <- u[,4];ay <- u[,5];az <- u[,6];seqcode <- u[,7]
     if(!k%in%d$B)next
     scores <- pmin(ax,ay,az)
     rank <- order(pool,-scores,seqcode,method="radix")
     pick <- rank[!duplicated(pool[rank])]
     stopifnot(length(pick)==n,all(pool[pick]==I))
     ans[[as.character(k)]] <- data.frame(OptNum=scores[pick],OptPath=seqcode[pick],Feasible=tabulate(pool,n))
   }
   ans
 }
 environment(exact) <- baseenv()

 # After one exchange, test residual misses with a separate unbatched solver.
 # This routine has no access to stored paths or optimum values.
 replay <- function(caps,k,n){
   G <- cbind(rep(0:1,4),rep(0:1,each=2,times=2),rep(0:1,each=4))
   pool <- rep(1:8,caps)
   stopifnot(length(pool)==23)
   raw <- sweep(G,2,771-n,"*")+sweep(1-G,2,n,"*")
   d <- colSums(raw[pool,,drop=FALSE])
   L <- prod(d)
   stopifnot(60*L<2^53)
   w <- sweep(raw,2,L/d,"*")
   v <- rowSums(w)
   top <- cumsum(sort(v[pool],decreasing=TRUE))[seq_len(k)]
   left <- pool; g <- integer(); gain <- numeric(3)
   for(i in seq_len(k)){
     j <- unique(left)
     z <- sweep(w[j,,drop=FALSE],2,gain,"+")
     ok <- which(20*rowSums(z)>=19*top[i])
     low <- pmin(z[,1],z[,2],z[,3])
     u <- ok[order(-round(low[ok]/L,12),-round(rowSums(z)[ok]/(3*L),12),j[ok])[1]]
     g <- c(g,j[u]);gain <- z[u,]
     left <- left[-match(j[u],left)]
   }
   once <- function(x){
     best <- min(colSums(w[x,,drop=FALSE]));orig <- best
     b <- x;move <- 0;tot <- 0;key <- Inf
     for(i in unique(x))for(j in which(tabulate(x,8)<caps)){
       if(i==j)next
       y <- c(x[-match(i,x)],j)
       y <- y[order(-v[y],y)]
       if(any(20*cumsum(v[y])<19*top))next
       val <- min(colSums(w[y,,drop=FALSE]))
       if(val<=orig)next
       sm <- sum(v[y]); ky <- sum(y*10^rev(0:(k-1)))
       if(val>best||(val==best&&(sm>tot||(sm==tot&&ky<key)))){
         b <- y;best <- val;tot <- sm;key <- ky;move <- 10*i+j
       }
     }
     list(path=b,value=best,move=move)
   }
   s <- once(g);q <- once(s$path)
   encode <- function(x)paste(x,collapse="")
   data.frame(G=encode(g),First=encode(s$path),Second=encode(q$path),Move1=s$move,Move2=q$move,
    Gnum=min(gain),Snum=s$value,Qnum=q$value,Den=L,
    MinRetention=min(cumsum(v[q$path])/top),AgeSexASA=paste(round(100*colSums(w[q$path,,drop=FALSE])/L,6),collapse="/"))
 }
 environment(replay) <- baseenv()

 # Sufficient bounds over all seven nonempty subsets of factors, K=5.
 certificates <- function(d,greedy,best){
   C <- d$C; W <- d$W; n <- nrow(C); L <- d$L
   top5 <- function(scores,C) {
      ord <- matrix(order(rep(seq_len(n),8),-as.vector(scores),method="radix"),n,8,byrow=TRUE)
      total <- numeric(n)
      left <- rep(5,n)
      for(j in 1:8){
         idx <- ord[,j]
         b <- pmin(left,C[idx])
         total <- total+b*scores[idx]
         left <- left-b
      }
      total
   }
   upper6 <- 6*L
   req <- matrix(0,n,3)
   fav <- sweep(G,2,as.numeric(n1>n0),"!=")*1
   for(j in 1:3){
     lo <- pmin(W[[j]][,1],W[[j]][,8])
     hi <- pmax(W[[j]][,1],W[[j]][,8])
     for(k in 0:5)req[,j] <- req[,j]+((5-k)*lo+k*hi<=greedy)
   }
   cert <- rep(FALSE,n)
   for(i in 2:8){
     J <- which(G[i,]==1)
     r <- Reduce("+",W[J])
     upper6 <- pmin(upper6,(6/length(J))*top5(r,C))
     m <- rowSums(fav[,J,drop=FALSE])
     limit <- numeric(n)
     for(d in seq_along(J))limit <- limit+pmin(5,drop(C%*%as.numeric(m>=d)))
     cert <- cert | rowSums(req[,J,drop=FALSE])>limit
   }

   stopifnot(all(upper6>=6*best),!any(cert & best>greedy))
   c(MeanCert=sum(upper6==6*greedy),CountCert=sum(cert),Either=sum(cert|upper6==6*greedy))
 }
 # Compact batch summaries and composition-level marginal codes.
 process <- function(C,h){
    d <- prepare(C,G,n1,N,budgets)
    alg <- chooseOne(d)
    opt <- exact(d)
    cert <- certificates(d,alg[["5"]]$Gnum,opt[["5"]]$OptNum)
    margin <- 1+drop(C%*%G%*%c(1,24,576))
    missed <- alg[["5"]]$Gnum < opt[["5"]]$OptNum
    res <- list()
    tab <- lapply(budgets,function(k){
      a <- alg[[as.character(k)]]; b <- opt[[as.character(k)]]
      stopifnot(all(a$Gnum<=a$Snum & a$Snum<=b$OptNum))
      g <- 100*(b$OptNum-a$Gnum)/d$L
      s <- 100*(b$OptNum-a$Snum)/d$L
      id <- which(s>0)
      if(length(id)){
         z <- do.call(rbind,lapply(id,function(i)replay(C[i,],k,n1)))
         stopifnot(all(z$Gnum==a$Gnum[id]),all(z$Snum==a$Snum[id]),all(z$Qnum==b$OptNum[id]),
             all(z$First==sprintf("%.0f",a$SwapPath[id])),all(z$G==sprintf("%.0f",a$GreedyPath[id])),
             all(z$MinRetention>=.95-1e-11),all(z$Den==d$L[id]))
         res[[as.character(k)]] <<- data.frame(K=k,Composition=drop(C[id,,drop=FALSE]%*%24^(0:7)),
                           MinRetention=z$MinRetention,Move1=z$Move1,Move2=z$Move2)
      }
      data.frame(HighASA=h,K=k,Pools=nrow(C),GreedyFail=sum(g>0),Repaired=sum(g>0&s==0),
                  Swap1Fail=sum(s>0),Swap2Fail=0,MaxGreedyGapPP=max(g),MaxSwap1GapPP=max(s))
    })
    list(summary=do.call(rbind,tab),res=do.call(rbind,res),cert=cert,
         hits=unique(margin[!missed]),miss=unique(margin[missed]))
 }
 # Fixed quick examples for the counterexample and two identical margins.
 examples <- rbind(c(0,1,0,7,1,0,3,11),c(0,1,5,7,2,2,4,2),c(5,0,6,2,0,0,0,10))
 stopifnot(all(sweep(examples,2,cap,"<=")))
 d <- prepare(examples,G,n1,N,5L)
 alg <- chooseOne(d)[["5"]]
 opt <- exact(d)[["5"]]
 ex <- data.frame(Composition=apply(examples,1,paste,collapse=","),
      Age70=drop(examples%*%G[,1]),Male=drop(examples%*%G[,2]),HighASA=drop(examples%*%G[,3]),
      Greedy95=alg$Gnum/d$L,Swap1=alg$Snum/d$L,Optimum=opt$OptNum/d$L,
      GapPP=100*(opt$OptNum-alg$Gnum)/d$L)
 stopifnot(all(round(ex$GapPP,4)==c(2.0062,.1085,0)),all(ex$Swap1==ex$Optimum))
 # Independent direct enumeration of all five-record subsets in S1.4.
 types <- rep(1:8,examples[1,])
 v <- d$V[1,]
 w <- sapply(d$W,function(m)m[1,])
 y <- types[order(-v[types],types)]
 sets <- t(utils::combn(y,5))
 total <- numeric(nrow(sets))
 feasible <- rep(TRUE,nrow(sets))
 value <- matrix(0,nrow(sets),3)
 for(k in 1:5){
    total <- total+v[sets[,k]]
    feasible <- feasible & 20*total>=19*d$top[1,k]
    value <- value+w[sets[,k],]
 }
 weak <- pmin(value[,1],value[,2],value[,3])
 best <- max(weak[feasible]); hit <- feasible & weak==best
 counter <- data.frame(All=nrow(sets),Feasible=sum(feasible),Optimal=sum(hit),Analytic=choose(11,4))
 stopifnot(nrow(sets)==33649,sum(feasible)==2772,sum(hit)==330,best==opt$OptNum[1],
       all(rowSums(sets[hit,]==8)==4),all(rowSums(sets[hit,]==2)==1))
 path <- function(tag,s){
    gain <- apply(w[s,],2,cumsum)/d$L[1]
    held <- cumsum(v[s])/d$top[1,]
    stopifnot(min(held)>=.95-1e-12)
    data.frame(Path=tag,Step=1:5,Type=apply(G[s,],1,paste,collapse=""),
        Age=gain[,1],Sex=gain[,2],ASA=gain[,3],Weak=apply(gain,1,min),Retained=held)
 }
 trace <- rbind(path("Greedy95",as.numeric(strsplit(as.character(alg$GreedyPath[1]),"")[[1]])),
                path("Optimal",sets[which(hit)[1],]))
 layer_n <- vapply(0:23,function(h)number(23-h,cap[1:4])*number(h,cap[5:8]),numeric(1))
 stopifnot(sum(layer_n)==1974661,sum(layer_n)==number(23,cap),sum(layer_n[1:10])==692120)
 out <- list(S1_Capacity=data.frame(HighASA=0:23,Compositions=layer_n),
             S1_Examples=ex,S1_Counterexample=counter,S1_Paths=trace)
 if(!full)return(out)
 layers <- certs <- second <- list()
 seen <- missed <- logical(24^3)
 for(h in 0:23){
    l <- layer(23-h,cap[1:4]); r <- layer(h,cap[5:8])
    n <- nrow(l)*nrow(r)
    stopifnot(n==layer_n[h+1L])
    for(start in seq(0,n-1,by=5000L)){
      ix <- start:min(n-1,start+4999)
      C <- cbind(l[ix%%nrow(l)+1,,drop=FALSE],r[ix%/%nrow(l)+1,,drop=FALSE])
      p <- process(C,h)
      b <- length(layers)+1
      layers[[b]] <- p$summary
      certs[[b]] <- data.frame(HighASA=h,t(p$cert))
      if(nrow(p$summary) && !is.null(p$res))second[[length(second)+1]] <- p$res
      seen[p$hits] <- TRUE
      missed[p$miss] <- TRUE
    }
    message(sprintf("S1 enumeration %d/24, %d of %d compositions",h+1,sum(layer_n[1:(h+1)]),sum(layer_n)))
 }
 x <- do.call(rbind,layers)
 cert <- do.call(rbind,certs)
 rem <- do.call(rbind,second)
 summarize <- function(z,keys){
    a <- aggregate(z[c("Pools","GreedyFail","Repaired","Swap1Fail","Swap2Fail")],z[keys],sum)
    b <- aggregate(z[c("MaxGreedyGapPP","MaxSwap1GapPP")],z[keys],max)
    m <- merge(a,b,by=keys,sort=TRUE)
    m$GreedyOptimal <- m$Pools-m$GreedyFail
    m
 }
 byK <- summarize(x,"K")
 byKH <- summarize(x,c("K","HighASA"))
 byKH <- byKH[order(byKH$K,byKH$HighASA),]
 crt <- aggregate(cert[c("MeanCert","CountCert","Either")],cert["HighASA"],sum)
 b5 <- merge(subset(byKH,K==5),crt,by="HighASA",sort=TRUE)
 b5$ExactOnly <- b5$GreedyOptimal-b5$Either
 b5$Band <- cut(b5$HighASA,c(-1,9,10,13,15,21,23),labels=c("0-9","10","11-13","14-15","16-21","22-23"))
 bands <- aggregate(b5[c("Pools","GreedyFail","GreedyOptimal","MeanCert","CountCert","Either","ExactOnly")],
                    b5["Band"],sum)
 swap2 <- aggregate(list(Misses=rem$K),rem[c("K","Move1","Move2")],length)
 scope <- data.frame(Compositions=sum(layer_n),DistinctMargins=sum(seen|missed),
                     BothOutcomes=sum(seen&missed),Swap2Pairs=nrow(rem),
                     Swap2Compositions=length(unique(rem$Composition)),
                     MinSwap2Retention=min(rem$MinRetention))
 stopifnot(nrow(byK)==4,nrow(byKH)==96,all(byK$K==budgets),
           all(byK$Pools==1974661),all(byK$GreedyFail==c(0,2874,6909,15090)),
           all(byK$Repaired==c(0,2874,6905,14932)),all(byK$Swap1Fail==c(0,0,4,158)),
           all(round(byK$MaxGreedyGapPP,4)==c(0,2.0062,3.4298,7.1555)),
           all(round(byK$MaxSwap1GapPP,4)==c(0,0,2.2930,3.5778)),
           all(b5$Pools==layer_n),all(bands$GreedyFail==c(0,3,491,1770,610,0)),
           sum(b5$CountCert)==998771,sum(b5$MeanCert)==701034,sum(b5$Either)==998771,
           sum(b5$ExactOnly)==973016,bands$Either[1]==150431,bands$ExactOnly[1]==541689,
           scope$DistinctMargins==12855,scope$BothOutcomes==210,scope$Swap2Pairs==162,
           scope$Swap2Compositions==160,round(scope$MinSwap2Retention*100,5)==95.00012)
 out <- c(out,list(S1_Budgets=byK,S1_BudgetASA=byKH,S1_Bounds=b5,S1_Bands=bands,
                   S1_Swap2=swap2,S1_Scope=scope))
 lapply(out,function(d){rownames(d)<-NULL; d})
}

# Appendix S1.1 and the simulation column of Table S1.2.
# Regenerate the 8,000 main CL02 pools. Counts of selected types are reachable
# only if at least one predecessor passes the previous prefix constraints.
verify_prefix <- function(cohorts){
  rng <- RNGkind()
  had <- exists(".Random.seed",globalenv(),inherits=FALSE)
  if(had) old <- get(".Random.seed",globalenv())
  on.exit({
    do.call(RNGkind,as.list(rng))
    if(had) assign(".Random.seed",old,globalenv()) else
      if(exists(".Random.seed",globalenv(),inherits=FALSE)) rm(".Random.seed",envir=globalenv())
  })
  G <- as.matrix(expand.grid(rep(list(0:1),3),KEEP.OUT.ATTRS=FALSE))
  X <- cohorts[[2]]$X; Y <- cohorts[[2]]$Y
  n <- nrow(X); n1 <- colSums(X)
  typ <- drop(1+X%*%c(1,2,4))
  stopifnot(n==771,all(drop(tabulate(typ,8)%*%G)==n1),nrow(masks)==8)
  weights <- sweep(G,2,1/n1,"*")+sweep(1-G,2,1/(n-n1),"*")
  # All nonnegative eight-type count vectors at each budget up to five.
  unit <- 6^(0:7)
  prior <- 0
  states <- lapply(1:5,function(k){
    bars <- t(utils::combn(k+7,7))
    m <- cbind(bars,k+8)-cbind(0,bars)-1
    key <- drop(m%*%unit)
    parent <- lapply(seq_len(nrow(m)),function(j)match(key[j]-unit[m[j,]>0],prior))
    stopifnot(!anyNA(unlist(parent)),!anyDuplicated(key))
    prior <<- key
    list(count=m,parent=parent)
  })
  B <- 1000L; H <- 23L; I <- seq_len(B)
  one <- function(mi){
    mech <- masks[mi,]
    p <- mech$Age^X[,1]*mech$ASA^X[,3]*mech$Event^Y
    code <- t(vapply(17400000L+2000L*mi+I,function(seed){
      set.seed(seed,kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
      h <- order(-log(runif(n))/p)[1:H]
      typ[h[order(runif(n)[h])]]
    },numeric(H)))
    cap <- sapply(1:8,function(j)rowSums(code==j))
    den <- cap%*%weights
    R <- lapply(1:3,function(j)matrix(weights[code,j],B,H)/den[,j])
    v <- Reduce("+",R)/3
    top <- t(apply(v,1,function(r)cumsum(r[order(-round(r,13),seq_along(r))])[1:5]))
    available <- matrix(TRUE,B,H)
    gain <- matrix(0,B,3)
    prev <- matrix(TRUE,B,1)
    for(k in 1:5){
      add <- lapply(1:3,function(j)R[[j]]+gain[,j])
      avg <- Reduce("+",add)/3
      weak <- round(pmin(add[[1]],add[[2]],add[[3]]),12)
      weak[!available | avg<(.95-1e-11)*top[,k]] <- -Inf
      best <- weak[I+(max.col(weak,"first")-1)*B]
      stopifnot(all(is.finite(best)))
      secondary <- round(avg,12)
      secondary[weak!=best] <- -Inf
      picked <- I+(max.col(secondary,"first")-1)*B
      available[picked] <- FALSE
      gain <- sapply(add,function(a)a[picked])
      # Enumerate all states, applying the threshold only at the current step
      # for the terminal benchmark and requiring reachability for the prefix one.
      s <- states[[k]]
      a <- s$count%*%weights
      reach <- matrix(FALSE,B,nrow(a))
      terminal <- prefix <- rep(-Inf,B)
      for(j in seq_len(nrow(a))){
         cts <- s$count[j,]
         ok <- rep(TRUE,B)
         for(t in which(cts>0))ok <- ok & cap[,t]>=cts[t]
         if(!any(ok)) next
         r1 <- a[j,1]/den[,1]; r2 <- a[j,2]/den[,2]; r3 <- a[j,3]/den[,3]
         valid <- ok & (r1+r2+r3)/3>=(.95-1e-11)*top[,k]
         if(!any(valid))next
         w <- pmin(r1,r2,r3)
         viable <- valid & rowSums(prev[,s$parent[[j]],drop=FALSE])>0
         reach[,j] <- viable
         terminal[valid] <- pmax(terminal[valid],w[valid])
         prefix[viable] <- pmax(prefix[viable],w[viable])
      }
      prev <- reach
    }
    g <- pmin(gain[,1],gain[,2],gain[,3])
    stopifnot(all(is.finite(prefix)),all(g<=prefix+1e-11),all(terminal>=prefix-1e-11))
    data.frame(Mechanism=mech$Mechanism,HighASA=rowSums(cap[,5:8]),Greedy95=g,
         PrefixHit=abs(g-prefix)<=1e-11,TerminalHit=abs(g-terminal)<=1e-11,
         CostPP=100*(terminal-prefix))
  }
  summarize <- function(d,label) data.frame(Mechanism=label,Replicates=nrow(d),
      PrefixHits=sum(d$PrefixHit),TerminalHits=sum(d$TerminalHit),MeanWeak=mean(d$Greedy95),
      MeanCostPP=mean(d$CostPP),MaxCostPP=max(d$CostPP))
  blocks <- lapply(1:8,one)
  d <- do.call(rbind,blocks)
  tab <- rbind(do.call(rbind,Map(summarize,blocks,masks$Mechanism)),summarize(d,"All"))
  bands <- cut(d$HighASA,c(-1,9,10,13,15,21,23),labels=c("0-9","10","11-13","14-15","16-21","22-23"))
  cnt <- data.frame(Band=levels(bands),Replicates=as.numeric(table(bands)))
  stopifnot(all(tab$PrefixHits==tab$Replicates),all(tab$TerminalHits==c(996,1000,997,1000,1000,1000,991,1000,7984)),
    round(tab$MeanCostPP[9],4)==.0043,round(tab$MaxCostPP[9],4)==2.5899,
    all(cnt$Replicates==c(7906,64,30,0,0,0)))
  rownames(tab) <- NULL
  list(S1_Simulations=tab,S1_MaskedBands=cnt)
}

# Internal, aggregate-data audit redraws. These are independent of the publication artwork.
# Figure 2 uses pp. In Figure 3 the two fractional width gains are multiplied by 100.
draw_audit <- function(tabs,path){
  need <- c("Figure2","Figure3","Figure4_Effects","Figure4_Curves","Figure4D","Figure4B")
  stopifnot(all(need%in%names(tabs)),!file.exists(path),dir.exists(dirname(path)))
  f2 <- tabs$Figure2; f3 <- tabs$Figure3; ef <- tabs$Figure4_Effects
  cv <- tabs$Figure4_Curves; rng <- tabs$Figure4D; five <- tabs$Figure4B
  one <- function(x){stopifnot(nrow(x)==1L); x}
  ink <- "#152F48"; blue <- "#234F7B"; teal <- "#006F6C"; grey <- "#435F72"
  orange <- "#AC480F"; pale <- "#F1F5F8"; green <- "#E4F2EF"; grid <- "#C6D5DF"
  tmp <- tempfile("audit_redraw_",tmpdir=dirname(path),fileext=".pdf")
  grDevices::pdf(tmp,width=8.5,height=10.2,onefile=TRUE,paper="special",family="Helvetica",
       title="Internal reproducibility redraws | Outcome verification",pointsize=10,
       colormodel="srgb",useDingbats=FALSE)
  dev <- grDevices::dev.cur()
  on.exit({
    if(dev%in%grDevices::dev.list()) grDevices::dev.off(dev)
    unlink(tmp)
  },add=TRUE)
  graphics::par(mar=rep(0,4),xaxs="i",yaxs="i",lend="butt",family="Helvetica")
  tx <- function(x,y,s,sz=10,c=ink,b=FALSE,a=0){
    graphics::text(x,1200-y,labels=s,adj=base::c(a,.5),cex=sz/10,col=c,font=if(b)2 else 1)
  }
  box <- function(l,t,r,b,fill) graphics::rect(l,1200-b,r,1200-t,col=fill,border=NA)
  seg <- function(x,y,u,v,c=grid,w=1,l=1) graphics::segments(x,1200-y,u,1200-v,col=c,lwd=w,lty=l)
  mark <- function(x,y,i=1,z=1,c=base::c(blue,teal)[i]){
    graphics::points(x,1200-y,pch=if(i==1)16 else 22,col=c,bg="white",lwd=1.45,cex=z)
  }
  chart <- function(x,y,i=1,z=.9,c=base::c(blue,teal)[i]){
    graphics::lines(x,1200-y,col=c,lwd=1.85,lty=if(i==1)1 else 2)
    mark(x,y,i,z,c)
  }
  header <- function(i,title,sub){
    graphics::plot.new(); graphics::plot.window(c(0,1000),c(0,1200))
    tx(40,48,sprintf("FIGURE %d    /    INTERNAL REPRODUCIBILITY REDRAW",i),9,teal,TRUE)
    tx(960,48,sprintf("%02d   /   04",i),9,grey,TRUE,1)
    tx(40,92,title,17,ink,TRUE)
    tx(40,132,sub,10,grey)
    seg(40,1150,960,1150)
    tx(40,1171,"INTERNAL AUDIT     /     Reconstructed from aggregate results",8.6,grey,TRUE)
    tx(960,1171,"Independent of submission artwork",8.6,grey,FALSE,1)
  }
  band <- function(y,s,c=blue){box(40,y,960,y+44,c); tx(55,y+22,s,11,"white",TRUE)}
  pct <- function(x) sprintf("%.1f%%",100*x)
  # 1. Pre-review protocol and true unresolved pools
  header(1,"Prioritizing verification under a fixed review budget",
     "Outcome of interest    /    Grade B or C anastomotic leak")
  band(165,"Greedy95 ranks records before their outcomes are revealed")
  tx(40,246,"Crude risk differences compare age (70+ vs. under 70), sex and high vs. lower ASA class.",10.6)
  steps <- list(c("Measure gain","Calculate the proportional","decrease in interval width","for each factor."),
                c("Apply the 95% rule","Retain choices delivering","at least 95% of the best mean","gain at this review count."),
                c("Protect the weakest gain","Maximize the smallest","cumulative gain across the","three factors. Repeat."))
  for(i in 1:3){
    x <- 40+310*(i-1)
    box(x,280,x+300,473,pale)
    tx(x+15,314,paste0(i,"    ",steps[[i]][1]),10.6,teal,TRUE)
    tx(x+15,c(360,397,434),steps[[i]][-1],10)
  }
  tx(40,507,"Break ties by higher mean gain, then by the fixed priority order.",10,grey)
  box(40,545,486,594,blue); box(514,545,960,594,teal)
  tx(263,569,"Paired masking experiments",11.2,"white",TRUE,.5)
  tx(737,569,"Hypothetical review",11.2,"white",TRUE,.5)
  seg(500,606,500,1116)
  tx(52,636,"Mask 3% of outcomes",11,blue,TRUE)
  tx(52,c(677,711),c("CL01    2,369 records    /    Review 15 of 71","CL02       771 records    /    Review   5 of 23"),10)
  tx(52,762,"Gate_Full0",11,blue,TRUE)
  tx(52,c(801,835,869),c("Choose Greedy95 if high ASA prevalence","is at most 10% and the score is below zero.","Otherwise use random review."),10)
  tx(52,923,"Compare with random review",11,blue,TRUE)
  tx(52,c(960,994,1028),c("After review, a ridge model predicts","probabilities of masked events. Compare","mean absolute error (MAE) in percentage points."),10)
  box(40,1061,486,1119,pale)
  tx(263,1090,"Negative differences favor Gate_Full0.",10,blue,TRUE,.5)
  x0 <- one(five[five$Window=="CL03",])
  tx(526,636,"Unresolved outcomes",11,teal,TRUE)
  tx(526,c(677,711),c("Expanded CL01   /   18 missing grades",sprintf("CL03   /   %d subtype-grade conflicts",x0$Unresolved)),10)
  tx(526,762,"CL03 interval reductions with Greedy95",10.8,teal,TRUE)
  a <- cv[cv$Window=="CL03"&cv$Method=="Greedy95"&cv$K<=5,]
  a <- a[order(a$K),];stopifnot(identical(as.integer(a$K),0:5))
  xx <- 587+50*a$K; yy <- function(v) 985-369*v
  for(d in c(0,.2,.4)){
    seg(587,yy(d),837,yy(d)); tx(577,yy(d),paste0(100*d,"%"),9,grey,FALSE,1)
  }
  chart(xx,yy(a$Mean),1,.9,teal);chart(xx,yy(a$Weak),2,.9,orange)
  tx(xx,1008,0:5,9,grey,FALSE,.5)
  tx(712,1040,"Records reviewed",9,grey,FALSE,.5)
  tx(852,yy(a$Mean[6])-12,"Mean",9,teal,TRUE);tx(852,yy(a$Mean[6])+12,pct(a$Mean[6]),9.5,teal,TRUE)
  tx(852,yy(a$Weak[6])+3,"Minimum",9,orange,TRUE);tx(852,yy(a$Weak[6])+27,pct(a$Weak[6]),9.5,orange,TRUE)
  box(514,1061,960,1119,green)
  tx(737,1090,"No disputed record was adjudicated.",10,teal,TRUE,.5)

  # 2. Paired point estimates and 95% Monte Carlo intervals
  header(2,"Mean absolute error by masking mechanism",
         "Strategy minus random review, in percentage points (pp). Negative differences favor the strategy.")
  methods <- c("Gate_Full0","ExpectedVariance_RD")
  mech <- c("Random","Clinical","Event","Weak","Reference","Strong","ReverseClinical","ReverseEvent","Overall")
  captions <- c("Random","Clinical only","Event only","Weak joint","Reference joint","Strong joint","Reversed clinical","Reversed event","Overall")
  cohorts <- c("CL01","CL02")
  mark(51,179,1); tx(71,179,methods[1],10.5,blue,TRUE)
  mark(256,179,2); tx(276,179,methods[2],10.5,teal,TRUE)
  tx(960,179,"CL01   15 of 71 reviewed      /      CL02   5 of 23",9.5,grey,FALSE,1)
  tx(44,227,"Mechanism",10,ink,TRUE);tx(224,227,"Cohort",10,ink,TRUE,.5)
  tx(475,227,"Difference in MAE (pp)",10,ink,TRUE,.5)
  tx(958,227,"Estimate    [95% MC interval]",10,ink,TRUE,1)
  ys <- 296+(0:8)*84
  for(i in seq_along(ys)){
    if(i%%2==0||i>=7)box(40,ys[i]-42,960,ys[i]+42,if(i==9)green else if(i==7)"#FFF4EB" else pale)
    tx(46,ys[i],captions[i],9.5,if(i==7)orange else ink,TRUE)
  }
  fx <- function(v)280+(v+.63)*550
  for(t in (-6:1)/10){
    seg(fx(t),254,fx(t),1010,if(t==0)blue else grid,if(t==0)1.5 else .65)
    tx(fx(t),1033,if(t==0)"0" else sprintf("%+.1f",t),9,grey,FALSE,.5)
  }
  for(i in seq_along(ys))for(j in 1:2){
    y <- ys[i]+c(-20,20)[j]
    tx(224,y,cohorts[j],9.4,grey,i==9,.5)
    for(m in 1:2){
      r <- one(f2[f2$Cohort==cohorts[j]&f2$Mechanism==mech[i]&f2$Rule==methods[m],])
      v <- r$D_Random_Ridge; se <- r$SE_Random_Ridge
      lo <- v-1.96*se; hi <- v+1.96*se
      stopifnot(is.finite(v),is.finite(se),se>=0,lo>=-.63,hi<=.11)
      h <- y+c(-9,9)[m]; col <- c(blue,teal)[m]
      seg(fx(lo),h,fx(hi),h,col,1.5)
      seg(fx(c(lo,hi)),h-4,fx(c(lo,hi)),h+4,col,1.15)
      mark(fx(v),h,m,.83,col)
      mark(702,h,m,.78,col)
      tx(785,h,if(v==0)"0" else sprintf("%+.4f",v),9,col,TRUE,1)
      tx(955,h,if(v==0&&se==0)"Exact tie" else sprintf("[%+.4f, %+.4f]",lo,hi),8.8,grey,i==9,1)
    }
  }
  tx(40,1082,"The overall estimate weights the eight mechanisms equally within each cohort.",9.7,grey)
  tx(40,1115,"Whiskers show paired Monte Carlo (MC) uncertainty only. Each mechanism used 1,000 paired replicates.",9.7,grey)

  # 3. Ordered ablations and descriptive counts
  header(3,"Trade-offs in constructing Greedy95",
         "Post hoc comparisons within paired replicates. Component effects depend on the order of introduction.")
  band(166,"A    Increment at each step     /     3% masked, 20% reviewed")
  mark(50,242,1);tx(68,242,"CL01   15 of 71 reviewed",10,blue,TRUE)
  mark(394,242,2);tx(412,242,"CL02   5 of 23 reviewed",10,teal,TRUE)
  tx(960,242,"New minus reference",10,grey,FALSE,1)
  tx(46,294,"Design change",10.6,ink,TRUE)
  components <- c("Normalize","Protect","Floor95","Net")
  metrics <- c("Mean","Worst","Ridge")
  mnames <- c("Mean gain","Minimum gain","Risk difference MAE")
  caption <- c("Standardization","Weakest-factor protection","95% prefix constraint","All steps")
  refs <- c("Relative vs absolute","Maximin vs relative","Greedy95 vs maximin","Greedy95 vs absolute")
  ys <- c(366,446,526,606)
  box(40,406,960,486,pale);box(40,566,960,646,green)
  for(i in 1:4){
    tx(46,ys[i]-14,caption[i],10,ink,TRUE)
    tx(46,ys[i]+15,refs[i],9.2,grey)
  }
  for(k in 1:3){
    mid <- 365+(k-1)*220; span <- c(6,6,.18)[k]
    tx(mid+43,282,mnames[k],10,ink,TRUE,.5)
    tx(mid+43,310,if(k==3)"Lower is better (pp)" else "Higher is better (pp)",9,grey,FALSE,.5)
    seg(mid,326,mid,646,grey)
    seg(mid-65,646,mid+65,646)
    tx(mid+c(-65,0,65),671,c(paste0("-",span),"0",paste0("+",span)),9,grey,FALSE,.5)
    for(i in 1:4)for(j in 1:2){
      r <- one(f3[f3$Mask=="Pct3"&f3$Budget==20&f3$Component==components[i]&
                       f3$Cohort==cohorts[j]&f3$Metric==metrics[k],])
      d <- r$Delta*if(k==3)1 else 100
      stopifnot(is.finite(d),abs(d)<=span)
      x <- mid+d*65/span; y <- ys[i]+c(-16,16)[j]
      col <- c(blue,teal)[j]
      seg(mid,y,x,y,col,1.75);mark(x,y,j,.95,col)
      tx(mid+150,y,if(abs(d)<1e-10)"0" else sprintf(if(abs(d)<.001)"%+.5f" else "%+.4f",d),9.4,col,TRUE,1)
    }
  }
  tx(40,715,"Gain measures proportional narrowing of the risk difference interval. MAE is mean absolute error.",9.5,grey)
  band(748,"B    Greedy95 versus the relative static ranking     /     All masking levels and budgets",teal)
  cols <- c(teal,"#829AAE","#ECAC79")
  for(i in 1:3){
    x <- 44+145*(i-1)
    box(x,819,x+17,836,cols[i]);tx(x+24,828,c("Better","Tied","Worse")[i],9.7,grey,TRUE)
  }
  tx(958,828,"Bars show proportions. Counts follow the same order.",9.3,grey,FALSE,1)
  tx(46,869,"Cohort",10,ink,TRUE); tx(139,869,"Comparison",10,ink,TRUE)
  box(40,978,960,1065,pale)
  for(k in 1:3){
    left <- 317+221*(k-1)
    tx(left+97,869,mnames[k],9.8,ink,TRUE,.5)
    for(j in 1:2){
      a <- f3[f3$Component=="ProtectedVsRelative"&f3$Metric==metrics[k]&f3$Cohort==cohorts[j],]
      stopifnot(nrow(a)==15L,!anyDuplicated(a[c("Mask","Budget")]))
      signs <- rbind(c(sum(a$Delta>1e-10),sum(a$Delta< -1e-10)),c(sum(a$PositiveMech),sum(a$NegativeMech)))
      if(k==3)signs <- signs[,2:1]
      for(z in 1:2){
        h <- 915+85*(j-1)+41*(z-1)
        if(k==1){
          tx(46,h,cohorts[j],9.5,c(blue,teal)[j],TRUE)
          tx(139,h,c("15 settings","120 scenarios")[z],9.5,grey)
        }
        n <- c(15,120)[z]; w <- c(signs[z,1],n-sum(signs[z,]),signs[z,2])
        stopifnot(all(w>=0),sum(w)==n)
        breaks <- left+95*c(0,cumsum(w))/n
        for(s in which(w>0))box(breaks[s],h-7,breaks[s+1],h+7,cols[s])
        tx(left+197,h,paste(w,collapse=" / "),9.2,ink,FALSE,1)
      }
    }
  }
  tx(40,1090,"Each setting combines one masking level (22 records, 3% or 5%) and one budget (10%, 20%, 30%, 50% or 75%).",9,grey)
  tx(40,1119,"Scenarios count the eight mechanisms separately. These comparisons share data.",9,grey)

  # 4. CL03 conflict definitions, scenario counts, curves, and scenario extrema
  header(4,"Outcome coding and hypothetical review in CL03",
         "Both windows retain 2,035 records. Follow-up completeness is unverified. The conflicts remain unresolved.")
  band(156,"A    Crude risk differences under two definitions of grade B/C leak")
  tx(46,227,"Window",9.6,ink,TRUE);tx(192,227,"Factor",9.6,ink,TRUE)
  tx(513,227,"Risk difference (pp)",9.6,ink,TRUE,.5)
  mark(690,227,1,.85);tx(706,227,"Subtype > 0",9.3,blue,TRUE)
  mark(853,227,2,.85);tx(868,227,"All B/C",9.3,teal,TRUE)
  box(40,305,960,367,pale)
  fx <- function(d) 360+100*(d+2)
  for(v in -2:1){
    seg(fx(v),247,fx(v),367,if(v==0)grey else grid)
    tx(fx(v),382,v,8.6,grey,FALSE,.5)
  }
  windows <- c("CL03","Day30")
  for(j in 1:2)for(k in 1:2){
    a <- one(ef[ef$Window==windows[j]&ef$Factor==c("HighASA","Diabetes")[k],])
    y <- 259+62*(j-1)+30*(k-1)
    tx(46,y,c("Original","30 days")[j],9.3,ink,TRUE)
    tx(192,y,c("ASA class III","Diabetes")[k],9.3)
    seg(fx(a$RD_BasePP),y,fx(a$RD_AllPP),y,grey,1.25)
    mark(fx(a$RD_BasePP),y,1,.85);mark(fx(a$RD_AllPP),y,2,.85)
    tx(788,y,sprintf("%+.3f",a$RD_BasePP),9.3,blue,TRUE,1)
    tx(930,y,sprintf("%+.3f",a$RD_AllPP),9.3,teal,TRUE,1)
  }
  band(404,"B    Direction resolution after five Greedy95 reviews     /     Equally weighted patterns",teal)
  tx(46,475,"Scenario",9.4,ink,TRUE)
  cc <- c(215,333,436,518,603)
  tx(cc,475,c("Base events","Conflicts","Age","Sex","ASA"),9.4,ink,TRUE,.5)
  tx(812,475,"All three directions resolved",9.4,ink,TRUE,.5)
  for(j in 1:3){
    a <- one(five[five$Window==c("CL03","Bridge","Day30")[j],])
    n <- a$Assignments; y <- 505+(j-1)*32
    if(j>1)box(40,y-16,960,y+16,if(j==3)green else pale)
    tx(46,y,c("Original","Bridge","30 days")[j],9.4,ink,TRUE)
    tx(cc,y,c(a$Base,a$Unresolved,paste0(c(a$Age,a$Sex,a$ASA),"/",n)),9.2,ink,FALSE,.5)
    x <- 667+4.4*(seq_len(n)-1)
    box(x,y-6,x+3.4,y+6,ifelse(seq_len(n)<=a$JointCount,teal,grid))
    tx(864,y,paste0(a$JointCount,"/",n),9.5,ink,TRUE,1)
    tx(950,y,pct(a$JointFraction),9.5,teal,TRUE,1)
  }
  tx(40,610,"The bridge limits the unresolved pool. The 30-day definition also limits fixed events.",9,grey)
  band(632,"C    Joint resolution by review budget")
  mark(650,654,1,.9,"white");tx(665,654,"Greedy95",9.3,"white",TRUE)
  mark(796,654,2,.9,"white");tx(812,654,"Random review",9.3,"white",TRUE)
  for(j in 1:2){
    l <- 104+(j-1)*478
    a <- cv[cv$Window==windows[j],]; n <- max(a$K)
    tx(l+179,701,sprintf("%s window   /   %d conflicts",c("Original","30-day")[j],n),10,ink,TRUE,.5)
    xx <- function(k) l+360*k/n
    yy <- function(y) 854-130*y
    box(xx(4.5),724,xx(5.5),854,"#FFE7CA")
    for(v in c(0,.5,1)){
      seg(l,yy(v),l+360,yy(v));tx(l-12,yy(v),paste0(v*100,"%"),8.8,grey,FALSE,1)
    }
    at <- c(0,5,10,15,n)
    tx(xx(at),873,at,9,c(grey,orange,grey,grey,grey),FALSE,.5)
    for(k in 2:1){
      b <- a[a$Method==c("Greedy95","Random")[k],]; b <- b[order(b$K),]
      stopifnot(identical(as.integer(b$K),0:as.integer(n)),all(b$Joint>=0 & b$Joint<=1))
      graphics::lines(xx(b$K),1200-yy(b$Joint),lty=k,col=c(blue,teal)[k],lwd=1.8)
      mark(xx(at),yy(b$Joint[at+1]),k,c(.75,1.05)[k])
    }
  }
  tx(500,900,"Number of records reviewed",9.3,grey,TRUE,.5)
  band(921,"D    Midpoint error across 75 scenarios     /     Five reviews in the original window",teal)
  tx(46,986,"Strategy",9.1,ink,TRUE)
  tx(c(328,463,672,886),986,c("Mean gain","Min. gain","Midpoint MAE (pp)","Range (pp)"),9.1,ink,TRUE,.5)
  box(40,1001,960,1029,green);box(40,1057,960,1085,pale)
  fx <- function(v)540+660*(v-.1)
  for(v in (1:5)/10){seg(fx(v),1001,fx(v),1113);tx(fx(v),1129,v,8.5,grey,FALSE,.5)}
  for(j in 1:4){
    a <- one(rng[rng$Method==c("Greedy95","StaticWidth","ExpectedVariance_RD","Random")[j]&rng$K==5,])
    y <- 1015+28*(j-1)
    tx(46,y,a$Method,9,ink,j==1)
    tx(c(328,463),y,pct(c(a$Mean,a$Weak)),9,ink,j==1,.5)
    xs <- fx(c(a$MinMAE,a$MaxMAE))
    seg(xs[1],y,xs[2],y,blue,1.8);seg(xs,y-5,xs,y+5,blue,1.5)
    tx(886,y,sprintf("%.3f to %.3f",a$MinMAE,a$MaxMAE),9,ink,j==1,.5)
  }
  grDevices::dev.off(dev)
  stopifnot(file.info(tmp)$size>1000,!file.exists(path),file.rename(tmp,path))
  invisible(path)
}

    rng <- RNGkind()
    had <- exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
    if(had) prevSeed <- get(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
    on.exit({
      do.call(RNGkind,as.list(rng))
      if(had) assign(".Random.seed",prevSeed,envir=.GlobalEnv) else if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE))rm(".Random.seed",envir=.GlobalEnv)
    },add=TRUE)
    if(summaryOnly){
      need(moment_check(mom,model)<1e-9 && nrow(target)==176L,"Summary check failed")
      examples()
      tests <- aggregate_cells(target)
      z <- tests[tests$Rule=="Gate_Full0",c("Cohort","Rule","Ridge","D_Random_Ridge","SE_Random_Ridge")]
      need(near(z$D_Random_Ridge,c(0,-.164838661),1e-8),"Summary main comparison changed")
      message("SUMMARY ONLY. Stored aggregates and synthetic examples. No records, training or simulations rerun.")
      print(z,row.names=FALSE,digits=9)
      return(invisible(z))
    }
    logline("【1/9】核验三份源数据，检查特征、分母和等级")
    raw <- args[2:4]
    inputs <- lapply(1:3,function(j)read_input(raw[j],j,TRUE))
    need(all(vapply(inputs,nrow,integer(1))==c(2389,2122,2035)),"Unexpected workbook size")
    sources <- data.frame(Cohort=c("CL01","CL02","CL03"),Type=if(portable)args[1] else "project",
        Rows=vapply(inputs,nrow,integer(1)),Bytes=unname(file.size(raw)),MD5=unname(tools::md5sum(raw)))
    # Checkpoints are scoped to the actual input, R version, platform and relevant function definitions.
    hashobj <- function(x){
       f <- tempfile();on.exit(unlink(f));saveRDS(x,f,compress=FALSE,version=3)
       unname(tools::md5sum(f))
    }
    coreid <- hashobj(list("Step3.20-R0",step,sources,R.version.string,R.version$platform,model,masks))
    reused <- saved <- 0L
    cache <- function(tag,fun){
       group <- sub("[0-9]+$","",tag)
       deps <- if(startsWith(group,"Grid"))list(regenerate_grids) else if(group=="Paths")list(ablation,ridge,gate) else
           if(group=="Prob")list(reproduce_probability,fit,ridge,design) else if(group=="Sensitive")list(verify_weights,gate,fit,design) else
           if(group=="Boundary")list(verify_compositions) else list(one_cell,select,gate,ridge,fit,design,sign_minima)
       sig <- hashobj(list(coreid,tag,lapply(deps,function(f)deparse(body(f)))))
       pre <- paste0(step,"CP_",tag,"_",substr(sig,1,12),"_")
       cand <- list.files(clean,full.names=TRUE)
       for(f in cand[startsWith(basename(cand),pre)]){
         if(!endsWith(f,".rds")||!identical(basename(f),paste0(pre,unname(tools::md5sum(f)),".rds")))next
         obj <- tryCatch(readRDS(f),error=function(e)NULL)
         if(is.list(obj)&&identical(obj$signature,sig)&&is.list(obj$value)){
           reused <<- reused+1L
           return(obj$value)
         }
       }
       val <- fun()
       temp <- tempfile(pattern=paste0(step,"temp_"),tmpdir=clean)
       on.exit(unlink(temp),add=TRUE)
       obj <- list(signature=sig,value=val)
       saveRDS(obj,temp,version=3)
       need(identical(readRDS(temp),obj),"断点回读失败")
       final <- file.path(clean,paste0(pre,unname(tools::md5sum(temp)),".rds"))
       need(!file.exists(final)&&file.rename(temp,final),"无法安全写入断点，请确认没有并发运行。")
       saved <<- saved+1L
       val
    }
    cohorts <- lapply(1:2,function(i)normalize_cohort(inputs[[i]],i))
    for(i in 1:2)check_cohort(cohorts[[i]],i)
    t1 <- cohort_tables(inputs,cohorts)
    need(nrow(target)==176L&&nrow(masks)==8 && moment_check(mom,model)<1e-9,"训练摘要或冻结机制不符")
    logline("【2/9】同一随机种子及优先数，重算 16,000 次配对遮蔽与零核查基线")
    ex <- examples()
    rec <- list()
    for(ci in 1:2) {
      v <- normalize_cohort(inputs[[ci]],ci)
      check_cohort(v,ci)
      for(mi in 1:8) {
        out1 <- cache(paste0("Main",ci,mi),function()one_cell(v,ci,mi))
        ref <- target[target$Cohort==c("CL01","CL02")[ci]&target$Mechanism==masks$Mechanism[mi],]
        delta <- compare_rows(out1$stat,ref)
        need(delta$maximum<1e-8,paste("数值复核未通过",ci,mi,delta$field,delta$maximum))
        out1$check <- data.frame(Cohort=ref$Cohort[1],Mechanism=ref$Mechanism[1],Rows=nrow(ref),
               MaxDelta=delta$maximum,MaxField=if(delta$maximum==0)"None" else delta$field)
        rec[[length(rec)+1L]] <- out1
        logline("CL0",ci,"   ",ref$Mechanism[1],"   复核通过   ",signif(delta$maximum,4))
      }
    }
    bind <- function(k)do.call(rbind,lapply(rec,"[[",k))
    stats <- aggregate_cells(bind("stat"))
    tt <- utils::read.csv(text="Cohort,Rule,Ridge,D_Random_Ridge,SE_Random_Ridge,D_Gate_Full0_Ridge,SE_Gate_Full0_Ridge,MeanPct,WorstPct,AnyWrongPct,AgeWrongPct,ASAWrongPct,JointPct
CL01,Random,0.312221406954783,0,0,0,0,21.1281709484134,20.5502232109372,0,0,0,43.225
CL01,Greedy95,0.35635084935892,0.0441294424041368,0.000950181628979099,0.0441294424041368,0.000950181628979099,22.8110779870456,21.671807674152,0.0125,0.0125,0,51.675
CL01,StaticWidth,0.376394301899033,0.0641728949442495,0.000979659377198622,0.0641728949442495,0.000979659377198622,23.4554632340505,20.9225117307667,0.1125,0.1125,0,67.425
CL01,P10,0.312221406954783,0,0,0,0,21.1281709484134,20.5502232109372,0,0,0,43.225
CL01,Gate_Full0,0.312221406954783,0,0,0,0,21.1281709484134,20.5502232109372,0,0,0,43.225
CL01,P10_VisibleStructure,0.312221406954783,0,0,0,0,21.1281709484134,20.5502232109372,0,0,0,43.225
CL01,ASA_Balanced,0.340119155434826,0.0278977484800426,0.000598409397750944,0.0278977484800426,0.000598409397750944,21.1434137775385,20.4716915526308,0.0375,0,0.0375,46.4625
CL01,AOptimal_RD,0.311366977399119,-0.000854429555664598,0.000362600329905961,-0.000854429555664598,0.000362600329905961,21.1180999755512,20.5527523926484,0,0,0,42.7625
CL01,Maximin_RD,0.31188629825958,-0.000335108695203616,0.000359300523318996,-0.000335108695203616,0.000359300523318996,21.1228928942371,20.5639034733824,0,0,0,42.975
CL01,Uncertainty,0.272131309870357,-0.0400900970844267,0.00105758258994613,-0.0400900970844267,0.00105758258994613,19.6845533705883,18.2524662042366,0.025,0.0125,0.0125,30.9
CL01,ExpectedVariance_RD,0.305423368664365,-0.00679803829041778,0.000946510337581824,-0.00679803829041778,0.000946510337581824,20.7453705340804,18.5011234535394,0.0625,0.0625,0,47.9125
CL02,Random,0.553521124915268,0,0,0.164838661101516,0.00360729635514465,21.7664377571427,16.2129125709959,42.6875,13.4125,31.2375,0
CL02,Greedy95,0.393458077091278,-0.16006304782399,0.00364847300281337,0.00477561327752529,0.000573012256154232,37.9193966654203,24.158438917953,30.3125,22.0125,8.9125,0
CL02,StaticWidth,0.381920864685295,-0.171600260229973,0.00369288038846601,-0.00676159912845756,0.00115325533008247,38.1051120305952,23.5407918948768,29.5875,22.8625,7.3875,0
CL02,P10,0.393458077091278,-0.16006304782399,0.00364847300281337,0.00477561327752529,0.000573012256154232,37.9193966654203,24.158438917953,30.3125,22.0125,8.9125,0
CL02,Gate_Full0,0.388682463813753,-0.164838661101516,0.00360729635514465,0,0,37.2750460663071,23.9369369865174,28.5,20.2,8.9125,0
CL02,P10_VisibleStructure,0.383871060620621,-0.169650064294647,0.00357176403701965,-0.00481140319313163,0.000474820731216493,37.1239580034491,23.8862637557957,27.45,19.15,8.9125,0
CL02,ASA_Balanced,0.451178466297111,-0.102342658618158,0.002747576534243,0.062496002483358,0.00275828410766988,29.9431439836486,20.5881923410079,32.0625,14.225,18.575,0
CL02,AOptimal_RD,0.44559428604904,-0.107926838866229,0.00266940870932242,0.0569118222352868,0.00277887306252386,30.2421041919969,20.6596642659547,32.7625,14.35,19.2375,0
CL02,Maximin_RD,0.520426198196473,-0.0330949267187954,0.00212888294868374,0.13174373438272,0.00339214388624758,24.854128467939,20.136879285015,39.9375,13.725,27.6,0
CL02,Uncertainty,0.63844520218043,0.0849240772651621,0.00270199334886718,0.249762738366678,0.00393158093823037,20.6830137465396,13.0067601775767,46.1625,12.5,35.575,0
CL02,ExpectedVariance_RD,0.359112143880855,-0.194408981034414,0.00370941426277436,-0.0295703199328983,0.00206787757707553,36.9244775502442,20.9579055484195,23.3,21.2,2.1875,0",stringsAsFactors=FALSE,check.names=FALSE)
    stats <- stats[match(paste(tt$Cohort,tt$Rule),paste(stats$Cohort,stats$Rule)),]
    ts <- stats[c("Cohort","Rule","Ridge","D_Random_Ridge","SE_Random_Ridge","D_Gate_Full0_Ridge",
                   "SE_Gate_Full0_Ridge","Mean","Worst","AnyWrong","AgeWrong","ASAWrong","Joint")]
    ts[8:13] <- 100*ts[8:13]; names(ts)[8:13] <- paste0(names(ts)[8:13],"Pct")
    need(identical(names(ts),names(tt)) && max(abs(ts[-(1:2)]-tt[-(1:2)]))<1e-8,"Table 2 未复现")
    logline("【3/9】检查期望收窄、零核查差值、评分增量与三项方向最少核查数")
    zero <- bind("baseline")
    zeroSum <- do.call(rbind,lapply(split(zero,interaction(zero$Cohort,zero$Rule)),function(v){
      need(nrow(v)==8L,"机制数不符")
      data.frame(v[1,c("Cohort","Rule")],Before=mean(v$Before),After=mean(v$After),ChangePP=mean(v$PairedChange),
          MCSE=sqrt(sum(v$MCSE^2))/8,MechLower=sum(v$PairedChange<0),Lower=sum(v$LowerN),Higher=sum(v$HigherN),
          BeforeCorrectPct=mean(v$BeforeAllCorrect)*100,AfterCorrectPct=mean(v$AfterAllCorrect)*100,
          BeforeJointPct=mean(v$BeforeJoint)*100,AfterJointPct=mean(v$AfterJoint)*100)
    }))
    F0 <- bind("floor")
    floorSum <- do.call(rbind,lapply(split(F0,F0$Cohort),function(d){
      data.frame(Cohort=d$Cohort[1],ExpectedPct=mean(d$UniformExpectation)*100,MeanOptimalPct=mean(d$MeanOpt)*100,
                 MeanFloorPct=mean(d$MeanFloor)*100,PoolFloorAbove=sum(d$FloorAboveExpected),
                 GreedyPct=mean(d$Achieved)*100,GreedyAboveDraws=sum(d$AchievedAboveObserved))
    }))
    dif <- bind("VG")
    v <- subset(dif,Cohort=="CL02")
    need(sum(v$Lower+v$Higher)==189 && sum(v$Lower)==158,"分歧计数未核实")
    orc <- bind("oracle")
    oracleSummary <- function(d) data.frame(Pools=nrow(d),MinTwo=min(d$Two),MinThree=min(d$Three),
       MedianThree=median(d$Three),MaxThree=max(d$Three),Possible5=sum(d$Three<=5),
       MoreForSex=sum(d$Three>d$Two),Possible10=sum(d$Three<=10),Possible15=sum(d$Three<=15))
    oq <- do.call(rbind,lapply(c(masks$Mechanism,"ALL"),function(m){
      d <- if(m=="ALL")orc else orc[orc$Mechanism==m,,drop=FALSE]
      data.frame(Mechanism=m,oracleSummary(d))
    }))
    need(nrow(orc)==8000L && all(orc$Two>=0 & orc$Two<=orc$Three & orc$Three<=23L),
         "Inconsistent minimum review counts")
    hist <- as.data.frame(table(orc$Three),stringsAsFactors=FALSE)
    names(hist) <- c("MinimumReviews","Pools");hist$MinimumReviews <- as.integer(as.character(hist$MinimumReviews))
    logline("【4/9】复核 CL03 冻结设计及前后各一日的事后敏感性")
    win <- window_replay(inputs[[3]])
    loc <- window_stress(inputs[[3]])
    need(all(loc$FixedHits==c(16,19,25)) && all(loc$BestChoices>0),"Adjacent windows differ")
    tabs <- list(Inputs=sources,Agreement=bind("check"),Table2=ts,PrePostDetails=zero,PrePost=zeroSum,
                 FloorDetails=F0,FloorSummary=floorSum,VisibleMinusGate=dif,
                 DirectionBounds=oq,CL02Histogram=hist,FrozenCL03=win,AdjacentCL03=loc)

    expectedRanks <- utils::read.csv(text="Stage,Rule,MeanMAE,MaxRegret,MaxVsRandom,Rank
Screen,Gate_Full0,0.295924354973111,0.013603332325751,0.00107757753696719,1
Screen,Full01,0.295103540289037,0.0144204123924807,-7.58414649740247e-05,2
Screen,Gate_Full01,0.295863153026569,0.0145730964667804,-8.94959693706898e-05,3
Screen,Gate_Pattern0,0.296864943187235,0.0155195710487231,0.00173670562256445,4
Screen,Gate_Pattern01,0.296985675439957,0.0158160979273284,-0.000394356003370011,5
Screen,Pattern02,0.297274731390466,0.0163208701969873,-0.000448816743775449,6
Screen,Gate_Pattern02,0.297517915373151,0.0163443118420266,-0.000448816743775449,7
Screen,Full02,0.295662770473966,0.016784759857251,-0.000194516163799952,8
Screen,Gate_Full02,0.296315064533471,0.0168209320660144,-0.000194516163799952,9
Screen,Full0,0.295326803870883,0.0190153041888511,0.0010619021272924,10
Screen,Pattern01,0.296709774201519,0.0203543696989902,-0.000394356003370011,11
Screen,Full05,0.298633266442689,0.0211254659008645,-0.00149743426761229,12
Screen,Gate_Full05,0.298765893838121,0.02114195750701,-0.00149743426761229,13
Screen,Pattern05,0.300423990966453,0.0223250628495747,-0.000332383814616255,14
Screen,Gate_Pattern05,0.300610261445789,0.0223344831860692,-0.000332383814616255,15
Screen,Pattern0,0.296972750147164,0.0273970084698247,0.00173670562256445,16
Screen,Full10,0.306765776138347,0.0325465128647551,-0.000826651362500319,17
Screen,Gate_Full10,0.306766901393696,0.0325465128647551,-0.000826651362500319,18
Screen,Pattern10,0.309407840593841,0.0346552366272922,-0.000172151403815157,19
Screen,Gate_Pattern10,0.309412654046962,0.0346552366272922,-0.000172151403815157,20
Screen,P10,0.303557691602497,0.0541692528292458,0.0525311114697385,21
Screen,Random,0.329108537328195,0.105320062858407,0,22
Screen,Greedy95,0.324094297821847,0.128872842044755,0.127234700685248,23
Screen,ActiveWidth,0.321271860476959,0.130128485602942,0.128490344243435,24
Screen,StaticWidth,0.321359448069511,0.133943483225939,0.132305341866432,25
Screen,NormalizedOptimal,0.321470112876511,0.133968822080302,0.132330680720794,26
Screen,AllGuardStatic,0.322006048686557,0.13534093699898,0.133702795639473,27
Confirm,Full01,0.273474608506135,0.0133917920926014,0.000908884729229564,1
Confirm,Gate_Full01,0.273696385390957,0.0135811994095809,0.000908884729229564,2
Confirm,Full02,0.273568169768939,0.0143104217245156,-0.000186161735323043,3
Confirm,Gate_Full02,0.273726832910183,0.0143104217245156,-0.000186161735323043,4
Confirm,Gate_Full0,0.273618392675202,0.0146484473972296,0.00109025366642329,5
Confirm,Gate_Pattern02,0.275563665366342,0.014849072614122,0.000152210750597737,6
Confirm,Pattern02,0.275562605935519,0.0161544080252645,0.000152210750597737,7
Confirm,Full05,0.275957594367681,0.0179830540186514,-0.000413281750359318,8
Confirm,Gate_Full05,0.275952171714901,0.0180112433677664,-0.000413281750359318,9
Confirm,Gate_Pattern01,0.275172017796599,0.0188533760019586,0.000198985513157168,10
Confirm,Full0,0.273580845313181,0.0197854052923901,0.00109025366642329,11
Confirm,Pattern05,0.278164979512757,0.020903700032511,-0.000140403049227522,12
Confirm,Gate_Pattern05,0.278192392560815,0.020903700032511,-0.000140403049227522,13
Confirm,Gate_Pattern0,0.275227111742158,0.022233781070695,0.00203177663013382,14
Confirm,Pattern01,0.275268888839474,0.0228012174784138,0.000198985513157168,15
Confirm,Pattern0,0.275635063781102,0.0305333861677363,0.00203177663013382,16
Confirm,Full10,0.281801103229089,0.0339671129301664,-8.77111105747619e-05,17
Confirm,Gate_Full10,0.281801103229089,0.0339671129301664,-8.77111105747619e-05,18
Confirm,Gate_Pattern10,0.285134144973749,0.037583816277814,0,19
Confirm,Pattern10,0.285134144973749,0.037583816277814,0,20
Confirm,P10,0.284579919920645,0.063728397206606,0.0633067302127492,21
Confirm,Random,0.293347606158257,0.0790354617260891,0,22
Confirm,ActiveWidth,0.291393241923825,0.139439113635212,0.139017446641356,23
Confirm,Greedy95,0.308429874270308,0.144620750420684,0.144199083426828,24
Confirm,AllGuardStatic,0.297939199512349,0.149487281761525,0.149065614767668,25
Confirm,StaticWidth,0.307737266986653,0.151015969069427,0.15059430207557,26
Confirm,NormalizedOptimal,0.307826384258168,0.15102394249334,0.150602275499483,27",stringsAsFactors=FALSE,check.names=FALSE)
    logline("【5/9】重建训练及两个选择网格，39 组断点。首次完整运行请耐心等待")
    grids <- regenerate_grids(cohorts,clean,TRUE)
    vv <- grids$GridModel
    vv <- vv[vv$Model=="Full",names(model),drop=FALSE]
    rr <- grids$GridRanks
    checknum <- function(x,y,cols) max(abs(as.matrix(x[,cols])-as.matrix(y[,cols])))
    need(identical(vv$Term,model$Term)&&identical(grids$GridMoments$Term,mom$Term)&&
        all(rr$Rule==expectedRanks$Rule & rr$Stage==expectedRanks$Stage)&&nrow(rr)==54,"训练网格顺序不符")
    deltaGrid <- c(Coefficients=checknum(vv,model,2:5),Moments=checknum(grids$GridMoments,mom,2:27),
      Ranks=checknum(rr,expectedRanks,c("MeanMAE","MaxRegret","MaxVsRandom","Rank")))
    need(all(deltaGrid<1e-8)&&all(rr$Rank[rr$SelectedAtScreen]==c(1,5))&&all(grids$GridPlan$Rows==c(144000,115200,115200)),"模型选择未复现")
    logline("  参数及网格最大偏差 ",format(max(deltaGrid),digits=5))
    logline("【6/9】重建 48 个队列与遮蔽组合、5 档名额、逐条核查路径与增量贡献")
    ab <- ablation(cohorts,cache)
    compareRules <- function(x,cols){
      ii <- match(paste(x$Cohort,x$Rule),paste(stats$Cohort,stats$Rule))
      need(!anyNA(ii)&&max(abs(x[,cols]-stats[ii,cols]))<1e-8,"共同策略复核失败")
    }
    compareRules(subset(ab$AblationMeans,Mask=="Pct3"&Budget==20&Rule%in%c("StaticWidth","Greedy95")),metrics)
    cost <- subset(ab$FullCosts,Mask=="Pct3")
    cost$Joint <- cost$JointK
    compareRules(cost,"Joint")
    d <- subset(ab$Figure3,Mask=="Pct3"&Budget==20&Component=="ProtectedVsRelative"&Metric=="Worst")
    need(near(d$Delta[order(d$Cohort)],c(.007486488,.006176470),1e-8),"Figure 3 未复现")
    logline("【7/9】概率设计、单例层、投影、非等权与结局相关性，重算三个时间窗")
    pr <- cache("Prob",function()reproduce_probability(cohorts,clean,TRUE))
    need(all(pr$S2_Checks$Match)&&sum(pr$S2_Checks$NumbersChecked)==178,"S2 展示值核验失败")
    tmp <- pr$S2_2_Error
    tmp$Rule <- tmp$Design
    compareRules(tmp,"Ridge")
    sw <- cache("Sensitive",function()verify_weights(inputs,cohorts,clean,TRUE))
    need(nrow(sw$S3_Results)==34200 && all(sw$Figure4B$JointCount==c(0,0,19))&&
      nrow(sw$S1_RealPools)==40&&near(sw$S1_RealPools$Greedy95,sw$S1_RealPools$Prefix),"S3 或实际记录池的最优值不符")
    # Independently compare window-specific estimates from both local implementations.
    for(k in c("HighASA","Diabetes")){
       d0 <- sw$Figure4_Effects[sw$Figure4_Effects$Factor==k,,drop=FALSE]
       d0 <- d0[match(win$Window,d0$Window),]
       tabkey <- if(k=="HighASA") "ASA" else "DM"
       need(near(win[[paste0(tabkey,"_Base")]], d0$RD_BasePP) &&
            near(win[[paste0(tabkey,"_All")]],d0$RD_AllPP),"Window estimates differ")
    }
    logline("【8/9】分别复核 8,000 个模拟池与 1,974,661 种构成。后者在 4 档名额下穷举")
    ps <- verify_prefix(cohorts)
    need(near(ps$S1_Simulations$MeanWeak[1:8],subset(bind("stat"),Cohort=="CL02"&Rule=="Greedy95")$Worst),"S1 模拟核对失败")
    comp <- cache("Boundary",function()verify_compositions(clean,TRUE,cohorts[[2]]$X))
    need(all(comp$S1_Budgets$GreedyFail==c(0,2874,6909,15090))&&all(comp$S1_Budgets$Swap1Fail==c(0,0,4,158))&&
      all(comp$S1_Budgets$Swap2Fail==0),"S1 全构成核对有误")
    names(comp$S1_Swap2)[names(comp$S1_Swap2)=="Misses"] <- "MissedAfterSwap1"
    cells <- bind("stat")
    poolref <- subset(cells,Rule=="Random")
    j <- match(paste(cells$Cohort,cells$Mechanism),paste(poolref$Cohort,poolref$Mechanism))
    cells$D_Random_Ridge <- cells$Ridge-poolref$Ridge[j]
    cols <- c("Cohort","Mechanism","Rule","D_Random_Ridge","SE_Random_Ridge")
    overall <- stats;overall$Mechanism <- "Overall"
    f2 <- subset(rbind(cells[cols],overall[cols]),Rule%in%c("Gate_Full0","ExpectedVariance_RD"))
    need(nrow(f2)==36,"Figure 2 分层不完整")
    f2$LowerMC <- f2$D_Random_Ridge-1.96*f2$SE_Random_Ridge
    f2$UpperMC <- f2$D_Random_Ridge+1.96*f2$SE_Random_Ridge
    chronology <- data.frame(Stage=c("Step1.163-165","Step1.169-175","Step1.176","Step2","Step3.14","Step3.15"),
       Decision=c("Initial comparison of Greedy95 and random review on interval narrowing",
       "Developed and compared switching rules using cohort templates",
       "Selected switching vs random on ridge-based MAE for reporting after both cohorts were examined",
       "Added comparator, estimator and sensitivity analyses",
       "Added no-review, sign feasibility and adjacent-window analyses after seeing results",
       "Reconstructed the analysis and checked the reported results"),
       Interpretation=c("Internal plan only","Development","Retrospective choice","Additional analyses",
       "Post hoc checks","Numerical reproduction, no external validation"))
    scope <- data.frame(Section=c("Source data","Tables 1, 2 and A-I","Figure 1-4","Grid","S1","S2","S3","Limitations"),
       Coverage=c("Three input files required in unchanged source order. Metadata such as ethics and study periods require the source publications.",
       "Recomputed counts, risk differences, 176 primary cells, contrasts, bounds and window stress tests.",
       "Numerical sources with diagnostic redraws. Publication artwork is separate.",
       "144000 training draws and two 115200-draw panels. All 27 rules, both ranks.",
       "8000 simulated pools. Four budgets per feasible count vector. Finite enumeration only.",
       "Probability estimators and singleton strata. Includes 178 displayed quantities.",
       "Two unresolved pools. Scenario weights are assumptions, not validated probabilities.",
       "No clinical adjudication, patient-level identity verification, public release or external validation."))
    tabs <- c(t1,tabs,list(Masking=masks,ScoreChecks=ex,GridCheck=data.frame(Component=names(deltaGrid),MaxError=unname(deltaGrid)),
      AllMetrics=stats,PairedCells=cells,CellDiagnostics=bind("diag"),Figure2=f2),grids,ab,ps,comp,pr,sw,
      list(Chronology=chronology,Scope=scope))
    need(!anyDuplicated(names(tabs))&&all(vapply(tabs,function(z)is.data.frame(z)&&nrow(z)>0L&&!anyDuplicated(names(z)),logical(1))),"输出表为空或名称不唯一")
    tabs <- lapply(tabs,function(x){rownames(x)<-NULL; x})
    logline("【9/9】复核图、汇总表和完整归档。复用断点 ",reused,"，新建断点 ",saved)
    pdfpath <- dest("Audit_Figures","pdf",figs)
    draw_audit(tabs,pdfpath)
    need(file.exists(pdfpath)&&file.size(pdfpath)>3000,"PDF 绘制失败")
    logline(pdfpath)
    note <- c("Step3.15-R0 | Distribution Step3.20-R0 | Private reproduction outputs",
      paste("Input mode",sources$Type[1]," | R",getRversion()),
      paste("Checkpoints reused",reused," | newly saved",saved),
      "SourceRecords contains identifier checks only for the full CL01 workbook. A distinct record ID cannot establish unique persons.",
      "Table 1 uses raw counts. Diabetes is unmapped in CL01. RD and MAE are in percentage points.",
      "Mean, Worst, Weak and Joint are fractions except when explicitly reported as percentages or pp.",
      "MCSE describes simulation variability conditional on fixed cohorts. No patient-level confidence intervals.",
      "All grids used the original templates. The second grid is not independent cohort validation.",
      "The main comparison was chosen retrospectively. No retrospective registration has been inferred.",
      "Counts in hypothetical assignments must not be interpreted as observed clinical outcomes.",
      "See Chronology and Scope. Keep checkpoints and source files private. Do not publish the local manifest.",
      "The audit plots are redraws. A successful run does not confer permission to submit or redistribute data.")
    arc <- list(step="Step3.15-R0",status="NUMERICAL_REPRODUCTION_VERIFIED",stamp=stamp,input=sources,
                checkpoints=c(reused=reused,new=saved),tables=tabs,note=note,
                session=capture.output(sessionInfo()))
    paths <- c(vapply(names(tabs),function(k)dest(k,"csv"),character(1)),
               dest("Report","txt"),dest("Archive","rds",clean))
    man <- dest("Manifest","csv")
    need(!any(file.exists(c(paths,man))),"检测到同名输出，停止以保护旧文件。")
    for(i in seq_along(tabs))utils::write.csv(tabs[[i]],paths[i],row.names=FALSE,fileEncoding="UTF-8")
    writeLines(enc2utf8(note),paths[length(paths)-1L],useBytes=TRUE)
    pp <- tail(paths,1L)
    saveRDS(arc,pp,compress="xz")
    need(identical(arc,readRDS(pp)),"归档回读失败")
    for(f in paths)logline(f)
    logline(man)
    logline(logpath)
    logline("复现完成。请查看范围表，投稿条件需另核。")
    allfiles <- c(unname(paths),pdfpath,logpath)
    manifest <- data.frame(Path=allfiles,Bytes=file.size(allfiles),MD5=unname(tools::md5sum(allfiles)))
    write.csv(manifest,man,row.names=FALSE,fileEncoding="UTF-8")
    check <- read.csv(man,stringsAsFactors=FALSE,fileEncoding="UTF-8")
    need(nrow(check)==length(allfiles)&&identical(check$Path,allfiles)&&all(check$Bytes==file.size(allfiles))&&
      all(check$MD5==unname(tools::md5sum(allfiles))),"清单回读失败")
    message("清单通过 ",nrow(check),"/",nrow(check),"。归档位于 ",pp)
    invisible(NULL)
  }
  tryCatch(audit(),error=function(e){
    logline("INCOMPLETE。请保留日志，保留本次断点，排查后重跑同一脚本。",conditionMessage(e))
    stop(conditionMessage(e),"\n",logpath,call.=FALSE)
  })
})
