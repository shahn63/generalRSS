# Base-R test script; uses installed package under R CMD check or source-mode replay.
if (!exists("rss.t.test", mode="function")) library(generalRSS)
checks <- list()
check <- function(name, expr) {
  ok <- tryCatch({ force(expr); TRUE }, error=function(e) { message(conditionMessage(e)); FALSE })
  checks[[name]] <<- ok
  cat(if(ok) "PASS " else "FAIL ", name, "\n", sep="")
}
same <- function(x,y) isTRUE(all.equal(as.numeric(x),as.numeric(y),tolerance=1e-11))
mk <- function(groups) data.frame(rank=rep(seq_along(groups),lengths(groups)), y=unlist(groups))
# Independently accumulate each rank's residual sum of squares and variance
# contribution for the equal-rank mean-difference estimand.
oracle <- function(a,b,method,alpha=.05,mu0=0) {
  H <- length(a)
  dfs <- vapply(seq_len(H),function(i)length(a[[i]])+length(b[[i]])-2,0)
  vv <- vapply(seq_len(H),function(i) {
    u <- a[[i]]; v <- b[[i]]
    ss <- sum((u-mean(u))^2)+sum((v-mean(v))^2)
    ss/dfs[i]*(1/length(u)+1/length(v))/H^2
  },0)
  m <- c(mean(vapply(a,mean,0)),mean(vapply(b,mean,0)))
  se <- sqrt(sum(vv))
  df <- if(method=="sample") sum(vv)^2/sum(vv^2/dfs) else sum(dfs)
  z <- (m[1]-m[2]-mu0)/se
  list(mean=m,t=z,df=df,ci=m[1]-m[2]+c(-1,1)*qt(1-alpha/2,df)*se,p=2*pt(-abs(z),df))
}
compare <- function(a,b,method,alpha=.05,mu0=0) {
  o <- oracle(a,b,method,alpha,mu0)
  r <- rss.t.test(mk(a),mk(b),alpha=alpha,mu0=mu0,method=method)
  stopifnot(same(r$RSS_mean,o$mean),same(r$t,o$t),same(r$df,o$df),same(r$CI,o$ci),same(r$p.value,o$p))
}
check("balanced multiple ranks, equal sample variance", {
  a <- list(c(0,2),c(1,3),c(2,4)); b <- list(c(1,3),c(2,4),c(3,5))
  compare(a,b,"naive"); compare(a,b,"sample")
})
check("unbalanced counts and unequal observed rank variances", {
  a <- list(c(1,2,4),c(0,6),c(3,4,5,9))
  b <- list(c(0,1),c(2,3,5,6,8),c(2,5,8))
  for (m in c("sample","naive")) { compare(a,b,m,.1,.3); compare(b,a,m,.05,-.3) }
})
check("one-rank two-sample pooled t agrees with stats::t.test", {
  a <- list(c(0,1,4,5)); b <- list(c(2,4,8))
  x <- rss.t.test(mk(a),mk(b),method="naive")
  o <- t.test(a[[1]],b[[1]],var.equal=TRUE)
  stopifnot(same(x$t,o$statistic),same(x$df,o$parameter),same(x$CI,o$conf.int),same(x$p.value,o$p.value))
})
check("one-sample equal-rank mean and existing variance unchanged", {
  a <- list(c(1,2,4),c(0,6),c(3,4,5,9))
  d <- mk(a); r <- rss.t.test(d,method="naive")
  m <- mean(vapply(a,mean,0)); se <- sqrt(sum(vapply(a,var,0)/lengths(a)))/length(a)
  df <- sum(lengths(a))-length(a)
  stopifnot(same(r$RSS_mean,m),same(r$t,m/se),same(r$df,df),same(r$CI,m+c(-1,1)*qt(.975,df)*se))
})
cat(sum(unlist(checks)),"/",length(checks)," checks passed\n",sep="")
if(!all(unlist(checks))) stop("Rank pooled regression failed")
