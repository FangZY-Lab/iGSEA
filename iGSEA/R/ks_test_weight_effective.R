ks.test.weight.effective <-function(x, y, ..., alternative = c("two.sided", "less", "greater"),
                                    exact = NULL, Param = 1,method = c("noweight", "oneweight", "twoweight"), returncontrol=F, droptie = F)
{
  # x<-report[1:5]
  # y<-report[6:10]
  alternative <- match.arg(alternative)
  DNAME <- deparse(substitute(x))
  #输出x的名称格式如："x"
  x <- x[!is.na(x)]
  n <- length(x)
  if(n < 1L)
    stop("not enough 'x' data")
  PVAL <- NULL

  #方法读取
  method <- match.arg(method)
  #检验x是否为数字
  if(!is.numeric(x))
    stop("'x' must be numeric ")

  if(is.numeric(y)) { ## two-sample case
    DNAME <- paste(DNAME, "and", deparse(substitute(y)))
    #输出x and y 的名称格式如："x and y"
    x<-x[order(x,decreasing = T)]
    y<-y[order(y,decreasing = T)]
    y <- y[!is.na(y)]
    n.x <- as.double(n)             # to avoid integer overflow
    n.y <- length(y)
    if(n.y < 1L)
      stop("not enough 'y' data")


    if(is.null(exact))
      exact <- (n.x * n.y < 10000)
    METHOD <- "Two-sample Kolmogorov-Smirnov test"
    TIES <- FALSE


    # #n <- n.x * n.y / (n.x + n.y)
    # #effective
    # nx <- sum(abs(x))^2/sum(abs(x)^2)
    # ny <- sum(abs(y))^2/sum(abs(y)^2)
    # n <- nx * ny/(nx + ny)
    if (method == "noweight") {
      n <- n.x * n.y / (n.x + n.y)
    }else if(method == "oneweight"){
      nx <- sum(abs(x))^2/sum(abs(x)^2)
      n <- nx * n.y/(nx + n.y)
    }else if(method == "twoweight"){
      nx <- sum(abs(x))^2/sum(abs(x)^2)
      ny <- sum(abs(y))^2/sum(abs(y)^2)
      n <- nx * ny/(nx + ny)
    }else
      break

    #NES add
    # ES.norm <- KS.mean(n)
    ES.norm <- ifelse(alternative == "two.sided",KS.mean.twosides(n),KS.mean.oneside(n))

    w <- c(x, y)
    #权重更改
    r1 = abs(x)^Param
    r2 = abs(y)^Param
    N1 = sum(r1)
    N2 = sum(r2)
    # n1<-1
    # n2<-1
    rn1 <- numeric(length(w))
    rn2 <- numeric(length(w))

    # 计算 rn1 和 rn2 的值
    if (method == "noweight") {
      z <- cumsum(ifelse(order(w, decreasing = T) <= n.x, 1 / n.x, - 1 / n.y))
    }else if(method == "oneweight"){
      rn1[order(w, decreasing = T) <= length(x)] <- (r1/N1)[seq_len(sum(order(w, decreasing = T) <= length(x)))]
      z = cumsum(ifelse(order(w, decreasing = T)<=n.x, rn1, -1/n.y))
    }else if(method == "twoweight"){
      rn1[order(w, decreasing = T) <= length(x)] <- (r1/N1)[seq_len(sum(order(w, decreasing = T) <= length(x)))]
      rn2[order(w, decreasing = T) > length(x)] <- (r2/N2)[seq_len(sum(order(w) > length(x)))]
      z = cumsum(ifelse(order(w, decreasing = T)<=n.x, rn1, -rn2))
    }else
      break

    #ES
    RES<-z
    max.ES <- max(RES)
    min.ES <- min(RES)
    if (max.ES > -min.ES) {
      # ES <- max.ES
      ES <- signif(max.ES, digits = 7)
      arg.ES <- which.max(RES)
    } else {
      # ES <- min.ES
      ES <- signif(min.ES, digits = 7)
      arg.ES <- which.min(RES)
    }
    # print(RES)
    # print(max.ES)
    # print(min.ES)
    # print(ES)
    # print(length(z))

    #NES add
    returncontrol && return(list(ES = ES, RES = RES, ES.norm = ES.norm))

    if(length(unique(w)) < (n.x + n.y)) {
      #w有重复的数值
      if (exact) {
        warning("cannot compute exact p-value with ties")
        exact <- FALSE
      } else
        warning("p-value will be approximate in the presence of ties")

      if(droptie){
        z <- z[c(which(diff(sort(w,decreasing = T)) != 0), n.x + n.y)]
        ##去除相同 sort后w值的数据 作差 不为0 并加上最后一个元素
      }

      TIES <- TRUE
    }

    STATISTIC <- switch(alternative,
                        "two.sided" = max(abs(z)),
                        "greater" = max(z),
                        "less" = - min(z))
    nm_alternative <- switch(alternative,
                             "two.sided" = "two-sided",
                             "less" = "the CDF of x lies below that of y",
                             "greater" = "the CDF of x lies above that of y")
    if(exact && (alternative == "two.sided") && !TIES)
      PVAL <- 1 - .Call(stats:::C_pSmirnov2x, STATISTIC, n.x, n.y)
    ##没有重复项的时候调用函数C_pSmirnov2x
  }

  else { ## one-sample case
    if(!is.numeric(y)) # avoid matching anything in this function
      stop("'y' must be numeric ")
  }

  names(STATISTIC) <- switch(alternative,
                             "two.sided" = "D",
                             "greater" = "D^+",
                             "less" = "D^-")

  if(is.null(PVAL)) { ## so not exact
    pkstwo <- function(x, tol = 1e-6) {
      ## Compute \sum_{-\infty}^\infty (-1)^k e^{-2k^2x^2}
      ## Not really needed at this generality for computing a single
      ## asymptotic p-value as below.
      if(is.numeric(x)) x <- as.double(x)
      else stop("argument 'x' must be numeric")
      p <- rep(0, length(x))
      p[is.na(x)] <- NA
      IND <- which(!is.na(x) & (x > 0))
      if(length(IND)) p[IND] <- .Call(stats:::C_pKS2, p = x[IND], tol)
      p
    }
    ## <FIXME>
    ## Currently, p-values for the two-sided two-sample case are
    ## exact if n.x * n.y < 10000 (unless controlled explicitly).
    ## In all other cases, the asymptotic distribution is used
    ## directly.  But: let m and n be the min and max of the sample
    ## sizes, respectively.  Then, according to Kim and Jennrich
    ## (1973), if m < n/10, we should use the
    ## * Kolmogorov approximation with c.c. -1/(2*n) if 1 < m < 80;
    ## * Smirnov approximation with c.c. 1/(2*sqrt(n)) if m >= 80.
    PVAL <- ifelse(alternative == "two.sided",
                   1 - pkstwo(sqrt(n) * STATISTIC),
                   exp(- 2 * n * STATISTIC^2))
    ## </FIXME>
  }

  ## fix up possible overshoot (PR#14671)
  PVAL <- min(1.0, max(0.0, PVAL))
  RVAL <- list(statistic = STATISTIC,
               p.value = PVAL,
               ES = ES,
               RES = RES,
               ES.norm = ES.norm,
               alternative = nm_alternative,
               method = METHOD,
               data.name = DNAME)
  class(RVAL) <- "htest"
  return(RVAL)
}

ks.test.weight <-function(x, y, ..., alternative = c("two.sided", "less", "greater"),
                          exact = NULL, Param = 1,method = c("noweight", "oneweight", "twoweight"), returncontrol=F, droptie = F)
{
  # x<-report[1:5]
  # y<-report[6:10]
  alternative <- match.arg(alternative)
  DNAME <- deparse(substitute(x))
  #输出x的名称格式如："x"
  x <- x[!is.na(x)]
  n <- length(x)
  if(n < 1L)
    stop("not enough 'x' data")
  PVAL <- NULL

  #方法读取
  method <- match.arg(method)
  #检验x是否为数字
  if(!is.numeric(x))
    stop("'x' must be numeric ")

  if(is.numeric(y)) { ## two-sample case
    DNAME <- paste(DNAME, "and", deparse(substitute(y)))
    #输出x and y 的名称格式如："x and y"
    x<-x[order(x,decreasing = T)]
    y<-y[order(y,decreasing = T)]
    y <- y[!is.na(y)]
    n.x <- as.double(n)             # to avoid integer overflow
    n.y <- length(y)
    if(n.y < 1L)
      stop("not enough 'y' data")


    if(is.null(exact))
      exact <- (n.x * n.y < 10000)
    METHOD <- "Two-sample Kolmogorov-Smirnov test"
    TIES <- FALSE
    n <- n.x * n.y / (n.x + n.y)

    #NES add
    # ES.norm <- KS.mean(n)
    ES.norm <- ifelse(alternative == "two.sided",KS.mean.twosides(n),KS.mean.oneside(n))

    w <- c(x, y)
    #权重更改
    r1 = abs(x)^Param
    r2 = abs(y)^Param
    N1 = sum(r1)
    N2 = sum(r2)
    # n1<-1
    # n2<-1
    rn1 <- numeric(length(w))
    rn2 <- numeric(length(w))

    # 计算 rn1 和 rn2 的值
    if (method == "noweight") {
      z <- cumsum(ifelse(order(w, decreasing = T) <= n.x, 1 / n.x, - 1 / n.y))
    }else if(method == "oneweight"){
      rn1[order(w, decreasing = T) <= length(x)] <- (r1/N1)[seq_len(sum(order(w, decreasing = T) <= length(x)))]
      z = cumsum(ifelse(order(w, decreasing = T)<=n.x, rn1, -1/n.y))}
    else if(method == "twoweight"){
      rn1[order(w, decreasing = T) <= length(x)] <- (r1/N1)[seq_len(sum(order(w, decreasing = T) <= length(x)))]
      rn2[order(w, decreasing = T) > length(x)] <- (r2/N2)[seq_len(sum(order(w) > length(x)))]
      z = cumsum(ifelse(order(w, decreasing = T)<=n.x, rn1, -rn2))
    }else
      break

    #ES
    RES<-z
    max.ES <- max(RES)
    min.ES <- min(RES)
    if (max.ES > -min.ES) {
      # ES <- max.ES
      ES <- signif(max.ES, digits = 7)
      arg.ES <- which.max(RES)
    } else {
      # ES <- min.ES
      ES <- signif(min.ES, digits = 7)
      arg.ES <- which.min(RES)
    }
    # print(RES)
    # print(max.ES)
    # print(min.ES)
    # print(ES)
    # print(length(z))

    #NES add
    returncontrol && return(list(ES = ES, RES = RES, ES.norm = ES.norm))

    if(length(unique(w)) < (n.x + n.y)) {
      #w有重复的数值
      if (exact) {
        warning("cannot compute exact p-value with ties")
        exact <- FALSE
      } else
        warning("p-value will be approximate in the presence of ties")

      if(droptie){
        z <- z[c(which(diff(sort(w,decreasing = T)) != 0), n.x + n.y)]
        ##去除相同 sort后w值的数据 作差 不为0 并加上最后一个元素
      }

      TIES <- TRUE
    }

    STATISTIC <- switch(alternative,
                        "two.sided" = max(abs(z)),
                        "greater" = max(z),
                        "less" = - min(z))
    nm_alternative <- switch(alternative,
                             "two.sided" = "two-sided",
                             "less" = "the CDF of x lies below that of y",
                             "greater" = "the CDF of x lies above that of y")
    if(exact && (alternative == "two.sided") && !TIES)
      PVAL <- 1 - .Call(stats:::C_pSmirnov2x, STATISTIC, n.x, n.y)
    ##没有重复项的时候调用函数C_pSmirnov2x
  }

  else { ## one-sample case
    if(!is.numeric(y)) # avoid matching anything in this function
      stop("'y' must be numeric ")
  }

  names(STATISTIC) <- switch(alternative,
                             "two.sided" = "D",
                             "greater" = "D^+",
                             "less" = "D^-")

  if(is.null(PVAL)) { ## so not exact
    pkstwo <- function(x, tol = 1e-6) {
      ## Compute \sum_{-\infty}^\infty (-1)^k e^{-2k^2x^2}
      ## Not really needed at this generality for computing a single
      ## asymptotic p-value as below.
      if(is.numeric(x)) x <- as.double(x)
      else stop("argument 'x' must be numeric")
      p <- rep(0, length(x))
      p[is.na(x)] <- NA
      IND <- which(!is.na(x) & (x > 0))
      if(length(IND)) p[IND] <- .Call(stats:::C_pKS2, p = x[IND], tol)
      p
    }
    ## <FIXME>
    ## Currently, p-values for the two-sided two-sample case are
    ## exact if n.x * n.y < 10000 (unless controlled explicitly).
    ## In all other cases, the asymptotic distribution is used
    ## directly.  But: let m and n be the min and max of the sample
    ## sizes, respectively.  Then, according to Kim and Jennrich
    ## (1973), if m < n/10, we should use the
    ## * Kolmogorov approximation with c.c. -1/(2*n) if 1 < m < 80;
    ## * Smirnov approximation with c.c. 1/(2*sqrt(n)) if m >= 80.
    PVAL <- ifelse(alternative == "two.sided",
                   1 - pkstwo(sqrt(n) * STATISTIC),
                   exp(- 2 * n * STATISTIC^2))
    ## </FIXME>
  }

  ## fix up possible overshoot (PR#14671)
  PVAL <- min(1.0, max(0.0, PVAL))
  RVAL <- list(statistic = STATISTIC,
               p.value = PVAL,
               ES = ES,
               RES = RES,
               ES.norm = ES.norm,
               alternative = nm_alternative,
               method = METHOD,
               data.name = DNAME)
  class(RVAL) <- "htest"
  return(RVAL)
}

