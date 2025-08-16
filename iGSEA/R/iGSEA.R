iGSEA <- function(geneMatrix, gene.labels ,  class.labels , geneset,
                  exact = NULL, Param = 1, method = "twoweight",
                  gs.size.threshold.min = 5,
                  gs.size.threshold.max = 1000,
                  cor.size.threshold = 2, sigma.correction = "GeneCluster",reverse.sign = F, databasefdr = F, droptie = F) {
  # alternative = c("two.sided", "less", "greater")
  # alternative <- match.arg(alternative)
  # method <- match.arg(method)
  # gc()
  if(gs.size.threshold.min<=0)
    warning("geneset should at least have one gene")
  # row_sd <- apply(geneMatrix, 1, sd)
  # drop.g.index <- which(row_sd==0)
  # print(paste("drop", length(drop.g.index) ,"genes where sd = 0"))
  # if(length(drop.g.index)!=0){
  #   geneMatrix<-geneMatrix[-drop.g.index,]
  #   gene.labels<-gene.labels[-drop.g.index]
  # }

  # dim(geneMatrix)
  cols <- length(geneMatrix[1, ])
  rows <- length(geneMatrix[, 1])
  if(rows<5000){
    warning("The number of remaining genes is less than 5,000")
  }
  # sort samples according to phenotype

  col.index <- order(class.labels, decreasing = F)
  class.labels <- class.labels[col.index]
  for (j in 1:rows) {
    geneMatrix[j, ] <- geneMatrix[j, col.index]
  }
  # colnames(geneMatrix) <- sample.names
  # rownames(geneMatrix) <- gene.labels
  # Read input gene set database
  # geneset<-examplePathways



  max.Ng <- length(geneset) #max.Ng基因集数量
  gs<-geneset

  drop.gs.index<-vector( mode = "numeric")
  gs.size.org <- vector(length = max.Ng, mode = "numeric")#每个基因集基因的数量
  gs.size <- vector(length = max.Ng, mode = "numeric")
  for (i in 1:max.Ng) {
    gs.tags<-unlist(strsplit(gs[[i]], "\\t"))
    gs.tags<-unique(gs.tags)
    gs.size.org[i] <- length(gs.tags)
    existing.set <- is.element(gs.tags, gene.labels)
    gs.size[i] <- length(existing.set[existing.set == T])
    gs[[i]] <-c(gs.tags[existing.set]) ##去重检验是否存在在矩阵中
    if ((gs.size[i] < gs.size.threshold.min) || (gs.size[i] > gs.size.threshold.max)){
      drop.gs.index <- c(drop.gs.index,i)
    }
    # if(gs.size.org[i]!=gs.size[i])
    #   print(paste(gs.size.org[i],gs.size[i]))
  }

  if (length(drop.gs.index) == 0) {
    gs.size.final<-gs.size
  } else {
    gs <- gs[-drop.gs.index]
    gs.size.final <- gs.size[-drop.gs.index]
  }


  ##check gs num
  if(length(gs)!= (max.Ng-length(drop.gs.index)))
    warning("dropping geneset has problem")

  gs.names <- names(gs)
  Ng <- length(gs)
  max.size <- max(gs.size.final)
  min.size <- min(gs.size.final)

  cor.result <- calculatecor(geneMatrix, class.labels, sigma.correction)
  cor <- cor.result$cor

  indexinf <- is.finite(cor)
  cordrop <- length(cor)-length(indexinf)
  cor <- cor[indexinf]
  gene.labels <- gene.labels[indexinf]

  if(reverse.sign == T)
    cor <- -cor
  cor.dec <- cor.result$cor.dec
  gene.list <- cor.result$gene.list#dec的index
  pos.cor <- cor[cor > 0]
  neg.cor <- cor[cor < 0]

  label.pos.index <- which(cor > 0)
  label.pos <- gene.labels[label.pos.index]

  label.neg.index <- which(cor < 0)
  label.neg <- gene.labels[label.neg.index]

  RES <- matrix(nrow = Ng, ncol = length(cor))
  ES <- vector(length = Ng, mode = "numeric")

  pos.ES <- vector(length = Ng, mode = "numeric")
  pos.p <- vector(length = Ng, mode = "numeric")
  pos.statistic <- vector(length = Ng, mode = "numeric")
  pos.RES <- matrix(nrow = Ng, ncol = length(pos.cor))
  neg.ES <- vector(length = Ng, mode = "numeric")
  neg.p <- vector(length = Ng, mode = "numeric")
  neg.statistic <- vector(length = Ng, mode = "numeric")
  neg.RES <- matrix(nrow = Ng, ncol = length(neg.cor))

  pos.ES.noteffective <- vector(length = Ng, mode = "numeric")
  pos.p.noteffective <- vector(length = Ng, mode = "numeric")
  pos.statistic.noteffective <- vector(length = Ng, mode = "numeric")
  pos.RES.noteffective <- matrix(nrow = Ng, ncol = length(pos.cor))
  neg.ES.noteffective <- vector(length = Ng, mode = "numeric")
  neg.p.noteffective <- vector(length = Ng, mode = "numeric")
  neg.statistic.noteffective <- vector(length = Ng, mode = "numeric")
  neg.RES.noteffective <- matrix(nrow = Ng, ncol = length(neg.cor))
  #NES add
  ES.norm.noteffective <- vector(length = Ng, mode = "numeric")
  ES.norm.n.noteffective <- vector(length = Ng, mode = "numeric")
  ES.norm.p.noteffective <- vector(length = Ng, mode = "numeric")
  ES.norm <- vector(length = Ng, mode = "numeric")
  ES.norm.n <- vector(length = Ng, mode = "numeric")
  ES.norm.p <- vector(length = Ng, mode = "numeric")

  pos.size <- vector(length = Ng, mode = "numeric")
  neg.size <- vector(length = Ng, mode = "numeric")

  for (i in 1:Ng) {
    print(paste("Computing ks test:", i, sep = ""))
    gene.set <- gs[[i]]
    gene.set.index <- match(gene.set, gene.labels)
    gene.set.index <- unique(na.omit(gene.set.index))
    ##double check num
    if(length(gene.set.index)!=(gs.size.final[i]-cordrop))
      warning(paste("gene number in geneset",i, "cor has problem"))
    gene.set.cor <- cor[gene.set.index]  #cor按照gene.label的顺序筛选出基因集对应的cor

    # tag.indicator <- sign(match(gene.list, gene.set.index, nomatch = 0))  # notice that the sign is 0 (no tag) or 1 (tag)
    # no.tag.indicator <- 1 - tag.indicator
    # N <- length(gene.list)
    # Nh <- length(gene.set.index)
    # Nm <- N - Nh
    # if (method == "noweight") {
    #   correl.vector1 <- rep(1, N)
    #   correl.vector2 <- rep(1, N)
    # }else if(method == "oneweight"){
    #   correl.vector1 <- cor.dec
    #   correl.vector2 <- rep(1, N)
    # }else if(method == "twoweight"){
    #   correl.vector1 <- cor.dec
    #   correl.vector2 <- cor.dec
    # }


    # alpha <- Param
    # correl.vector1 <- abs(correl.vector1^alpha)
    # sum.correl.tag1 <- sum(correl.vector1[tag.indicator == 1])
    # norm.tag <- 1/sum.correl.tag1
    # correl.vector2 <- abs(correl.vector2^alpha)
    # sum.correl.tag2 <- sum(correl.vector2[tag.indicator == 0])
    # norm.no.tag <- 1/sum.correl.tag2
    # RES <- cumsum(tag.indicator * correl.vector1 * norm.tag - no.tag.indicator * correl.vector2 * norm.no.tag)
    # max.ES <- max(RES)
    # min.ES <- min(RES)
    # if (max.ES > -min.ES) {
    #   # ES <- max.ES
    #   ES <- signif(max.ES, digits = 5)
    #   arg.ES <- which.max(RES)
    # } else {
    #   # ES <- min.ES
    #   ES <- signif(min.ES, digits = 5)
    #   arg.ES <- which.min(RES)
    # }

    if(sum(gene.set.cor != 0) < gs.size.threshold.min){
      ES[i] <- NA
      RES[i,] <- NA
    }else{
      result <- ks.test.weight.effective(gene.set.cor,cor[-gene.set.index], method = method, Param = Param, alternative = "greater", returncontrol = T, droptie = droptie)

      #NES add
      ES.norm.noteffective[i] <- KS.mean.twosides(length(gene.set.cor)*length(cor[-gene.set.index])/(length(gene.set.cor)+length(cor[-gene.set.index])))
      ES.norm[i] <- result$ES.norm


      ES[i] <- result$ES
      RES[i,] <- result$RES
    }
    #for print report
    pos.corsub <- gene.set.cor[gene.set.cor > 0]
    pos.size[i] <- length(pos.corsub)
    if(length(pos.corsub) < cor.size.threshold){
      pos.statistic[i] <- NA
      pos.p[i] <- NA
      pos.RES[i,] <- NA
      pos.ES[i] <- NA
    }else{
      label.subindex <- which(cor[gene.set.index]>0)
      sublabel <- (gene.labels[gene.set.index])[label.subindex]
      index <- match(sublabel, label.pos)

      pos.result.noteffective<-ks.test.weight(pos.corsub,pos.cor[-index], method = method, Param = Param, alternative = "greater", droptie = droptie)
      pos.statistic.noteffective[i] <- pos.result.noteffective$statistic
      pos.p.noteffective[i] <- pos.result.noteffective$p.value
      pos.RES.noteffective[i,] <- pos.result.noteffective$RES
      pos.ES.noteffective[i] <- pos.result.noteffective$ES
      #NES add
      ES.norm.p.noteffective[i] <- pos.result.noteffective$ES.norm
      if(KS.mean.oneside(length(pos.corsub)*length(pos.cor[-index])/(length(pos.corsub)+length(pos.cor[-index])))!=ES.norm.p.noteffective[i]){
        warning("stop")
        print("stop")
      }


      pos.result<-ks.test.weight.effective(pos.corsub,pos.cor[-index], method = method, Param = Param, alternative = "greater", droptie = droptie)
      pos.statistic[i] <- pos.result$statistic
      pos.p[i] <- pos.result$p.value
      pos.RES[i,] <- pos.result$RES
      pos.ES[i] <- pos.result$ES
      #NES add
      ES.norm.p[i] <- pos.result$ES.norm
    }
    neg.corsub <- gene.set.cor[gene.set.cor < 0]
    neg.size[i] <- length(neg.corsub)
    if(length(neg.corsub) < cor.size.threshold){
      neg.statistic[i] <- NA
      neg.p[i] <- NA
      neg.RES[i,] <- NA
      neg.ES[i] <- NA
    }else{
      label.subindex <- which(cor[gene.set.index]<0)
      sublabel <- (gene.labels[gene.set.index])[label.subindex]
      index <- match(sublabel, label.neg)

      neg.result.noteffective<-ks.test.weight(neg.corsub,neg.cor[setdiff(1:length(neg.cor),index)], method = method, Param = Param, alternative = "less", droptie = droptie)
      neg.statistic.noteffective[i] <- neg.result.noteffective$statistic
      neg.p.noteffective[i] <- neg.result.noteffective$p.value
      neg.RES.noteffective[i,] <- neg.result.noteffective$RES
      neg.ES.noteffective[i] <- neg.result.noteffective$ES
      #NES add
      ES.norm.n.noteffective[i] <- neg.result.noteffective$ES.norm

      neg.result<-ks.test.weight.effective(neg.corsub,neg.cor[setdiff(1:length(neg.cor),index)], method = method, Param = Param, alternative = "less", droptie = droptie)
      neg.statistic[i] <- neg.result$statistic
      neg.p[i] <- neg.result$p.value
      neg.RES[i,] <- neg.result$RES
      neg.ES[i] <- neg.result$ES
      #NES add
      ES.norm.n[i] <- neg.result$ES.norm
    }
  }

  N <- length(geneMatrix[, 1])
  Ns <- length(geneMatrix[1, ])

  print(c("Number of genes:", N))
  print(c("Number of Gene Sets:", Ng))
  print(c("Number of samples:", Ns))
  print(c("Original number of Gene Sets:", max.Ng))
  print(c("Maximum gene set size:", max.size))
  print(c("Minimum gene set size:", min.size))

  # if(databasefdr==T){
  #
  #   groups <- sub("_.*", "", gs.names)
  #
  #   pos.group.fdr <- split(pos.p, groups)
  #   neg.group.fdr <- split(neg.p, groups)
  #
  #   pos.group.fdr <- lapply(pos.group.fdr, function(x) {
  #     p.adjust(x, method = "fdr")
  #   })
  #
  #   neg.group.fdr <- lapply(neg.group.fdr, function(x) {
  #     p.adjust(x, method = "fdr")
  #   })
  #
  #   pos.group.fdr <- unlist(pos.group.fdr)
  #   neg.group.fdr <- unlist(neg.group.fdr)
  # }

  pos.FDR<-p.adjust(pos.p, method = "fdr")
  report.pos <- data.frame(gs.names, gs.size.final, pos.size ,pos.ES, pos.statistic, pos.p, pos.FDR, ES.norm.p, pos.ES.noteffective, pos.statistic.noteffective, pos.p.noteffective, ES.norm.p.noteffective, ES, ES.norm , ES.norm.noteffective)
  names(report.pos) <- c("GS", "SIZE", "pos.size" , "pos.ES", "pos.statistic" , "p.vals", "FDR", "pos.ES.norm", "pos.ES.noteffective", "pos.statistic.noteffective" , "p.vals.noteffective","pos.ES.norm.noteffective","ES", "ES.norm" , "ES.norm.noteffective")

  neg.FDR<-p.adjust(neg.p, method = "fdr")
  report.neg <- data.frame(gs.names, gs.size.final, neg.size ,neg.ES, neg.statistic, neg.p, neg.FDR, ES.norm.n, neg.ES.noteffective, neg.statistic.noteffective, neg.p.noteffective, ES.norm.n.noteffective, ES, ES.norm , ES.norm.noteffective)
  names(report.neg) <- c("GS", "SIZE", "neg.size" ,"neg.ES", "neg.statistic" , "p.vals","FDR", "neg.ES.norm", "neg.ES.noteffective", "neg.statistic.noteffective" , "p.vals.noteffective", "neg.ES.norm.noteffective","ES", "ES.norm" , "ES.norm.noteffective")


  # report.posindex <- order(pos.p, decreasing = F)
  # report.pos.rank <- report.pos[report.posindex,]
  # report.negindex <- order(neg.p, decreasing = F)
  # report.neg.rank <- report.neg[report.negindex,]

  # p.combine <- ifelse(is.na(pos.p) & is.na(neg.p), NA, ifelse(is.na(pos.p), neg.p, ifelse(is.na(neg.p), pos.p, pmin(pos.p, neg.p, na.rm = TRUE))))
  # report.index <- order(p.combine,decreasing = F)

  sign.p <- ifelse(is.na(pos.p) & is.na(neg.p), NA, ifelse(is.na(pos.p), -1, ifelse(is.na(neg.p), 1, ifelse(pos.p<neg.p, 1, -1))))

  report1 <- report.pos[which(sign.p==1),]
  report2 <- report.neg[which(sign.p==-1),]

  # pos.rank1<-order(as.numeric(report1$p.vals), decreasing = F)
  # pos.rank2<-order(as.numeric(report1$pos.statistic), decreasing = T)
  # pos.rank<-RankAggreg(rbind(pos.rank1, pos.rank2),k = length(pos.rank1), method = "CE")$top.list

  # neg.rank1<-order(as.numeric(report2$p.vals), decreasing = F)
  # neg.rank2<-order(as.numeric(report2$neg.statistic), decreasing = T)
  # neg.rank<-RankAggreg(rbind(neg.rank1, neg.rank2),k = length(neg.rank1), method = "CE")$top.list

  # report.pos.rankaggreg<-report1[pos.rank,]
  # report.neg.rankaggreg<-report2[neg.rank,]

  report1.rank <- report1[c(order(as.numeric(report1$p.vals), decreasing = F)),]
  report2.rank <- report2[c(order(as.numeric(report2$p.vals), decreasing = F)),]

  report.pos <- report.pos[c(order(as.numeric(report.pos$p.vals), decreasing = F)),]
  report.neg <- report.neg[c(order(as.numeric(report.neg$p.vals), decreasing = F)),]

  # return(list(report1 = report1.rank, report2 = report2.rank, ES = ES, RES = RES, report.all.pos = report.pos, report.all.neg = report.neg, report.pos.rankaggreg= report.pos.rankaggreg,report.neg.rankaggreg = report.neg.rankaggreg ))
  return(list(report1 = report1.rank, report2 = report2.rank, ES = ES, RES = RES, report.all.pos = report.pos, report.all.neg = report.neg,cor = cor))
}
iGSEA.deseq <- function(geneMatrix, gene.labels ,  class.labels , geneset,
                        exact = NULL, Param = 1, method = "twoweight",
                        gs.size.threshold.min = 5,
                        gs.size.threshold.max = 1000,
                        cor.size.threshold = 2, sigma.correction = "GeneCluster",reverse.sign = F, databasefdr = F, droptie = F, datacounts = datacounts, group = group) {
  # alternative = c("two.sided", "less", "greater")
  # alternative <- match.arg(alternative)
  # method <- match.arg(method)
  # gc()
  if(gs.size.threshold.min<=0)
    warning("geneset should at least have one gene")
  # row_sd <- apply(geneMatrix, 1, sd)
  # drop.g.index <- which(row_sd==0)
  # print(paste("drop", length(drop.g.index) ,"genes where sd = 0"))
  # if(length(drop.g.index)!=0){
  #   geneMatrix<-geneMatrix[-drop.g.index,]
  #   gene.labels<-gene.labels[-drop.g.index]
  # }

  dds <- DESeqDataSetFromMatrix(countData = round(datacounts),
                                colData = group,
                                design = ~ group)
  dds <- DESeq(dds)
  resultsNames(dds)
  res <- results(dds)
  #不筛选log2FC
  res_deseq2 <- as.data.frame(res)
  res_deseq2 <- res_deseq2[res_deseq2$baseMean>0,]
  res_deseq2$genes = rownames(res_deseq2)
  cluster.genes<- res_deseq2 %>% arrange(desc(log2FoldChange)) %>% dplyr::select(genes,log2FoldChange)
  ranks<- deframe(cluster.genes)
  cor <- ranks
  gene.labels <- names(cor)


  # dim(geneMatrix)
  cols <- length(geneMatrix[1, ])
  rows <- length(geneMatrix[, 1])
  if(rows<5000){
    warning("The number of remaining genes is less than 5,000")
  }
  # sort samples according to phenotype

  col.index <- order(class.labels, decreasing = F)
  class.labels <- class.labels[col.index]
  for (j in 1:rows) {
    geneMatrix[j, ] <- geneMatrix[j, col.index]
  }
  # colnames(geneMatrix) <- sample.names
  # rownames(geneMatrix) <- gene.labels
  # Read input gene set database
  # geneset<-examplePathways



  max.Ng <- length(geneset) #max.Ng基因集数量
  gs<-geneset

  drop.gs.index<-vector( mode = "numeric")
  gs.size.org <- vector(length = max.Ng, mode = "numeric")#每个基因集基因的数量
  gs.size <- vector(length = max.Ng, mode = "numeric")
  for (i in 1:max.Ng) {
    gs.tags<-unlist(strsplit(gs[[i]], "\\t"))
    gs.tags<-unique(gs.tags)
    gs.size.org[i] <- length(gs.tags)
    existing.set <- is.element(gs.tags, gene.labels)
    gs.size[i] <- length(existing.set[existing.set == T])
    gs[[i]] <-c(gs.tags[existing.set]) ##去重检验是否存在在矩阵中
    if ((gs.size[i] < gs.size.threshold.min) || (gs.size[i] > gs.size.threshold.max)){
      drop.gs.index <- c(drop.gs.index,i)
    }
    # if(gs.size.org[i]!=gs.size[i])
    #   print(paste(gs.size.org[i],gs.size[i]))
  }

  if (length(drop.gs.index) == 0) {
    gs.size.final<-gs.size
  } else {
    gs <- gs[-drop.gs.index]
    gs.size.final <- gs.size[-drop.gs.index]
  }


  ##check gs num
  if(length(gs)!= (max.Ng-length(drop.gs.index)))
    warning("dropping geneset has problem")

  gs.names <- names(gs)
  Ng <- length(gs)
  max.size <- max(gs.size.final)
  min.size <- min(gs.size.final)

  # cor.result <- calculatecor(geneMatrix, class.labels, sigma.correction)
  # cor <- cor.result$cor
  #
  # indexinf <- is.finite(cor)
  # cordrop <- length(cor)-length(indexinf)
  # cor <- cor[indexinf]
  # gene.labels <- gene.labels[indexinf]

  # if(reverse.sign == T)
  #   cor <- -cor
  # cor.dec <- cor.result$cor.dec
  # gene.list <- cor.result$gene.list#dec的index
  pos.cor <- cor[cor > 0]
  neg.cor <- cor[cor < 0]

  label.pos.index <- which(cor > 0)
  label.pos <- gene.labels[label.pos.index]

  label.neg.index <- which(cor < 0)
  label.neg <- gene.labels[label.neg.index]

  RES <- matrix(nrow = Ng, ncol = length(cor))
  ES <- vector(length = Ng, mode = "numeric")

  pos.ES <- vector(length = Ng, mode = "numeric")
  pos.p <- vector(length = Ng, mode = "numeric")
  pos.statistic <- vector(length = Ng, mode = "numeric")
  pos.RES <- matrix(nrow = Ng, ncol = length(pos.cor))
  neg.ES <- vector(length = Ng, mode = "numeric")
  neg.p <- vector(length = Ng, mode = "numeric")
  neg.statistic <- vector(length = Ng, mode = "numeric")
  neg.RES <- matrix(nrow = Ng, ncol = length(neg.cor))

  pos.ES.noteffective <- vector(length = Ng, mode = "numeric")
  pos.p.noteffective <- vector(length = Ng, mode = "numeric")
  pos.statistic.noteffective <- vector(length = Ng, mode = "numeric")
  pos.RES.noteffective <- matrix(nrow = Ng, ncol = length(pos.cor))
  neg.ES.noteffective <- vector(length = Ng, mode = "numeric")
  neg.p.noteffective <- vector(length = Ng, mode = "numeric")
  neg.statistic.noteffective <- vector(length = Ng, mode = "numeric")
  neg.RES.noteffective <- matrix(nrow = Ng, ncol = length(neg.cor))
  #NES add
  ES.norm.noteffective <- vector(length = Ng, mode = "numeric")
  ES.norm.n.noteffective <- vector(length = Ng, mode = "numeric")
  ES.norm.p.noteffective <- vector(length = Ng, mode = "numeric")
  ES.norm <- vector(length = Ng, mode = "numeric")
  ES.norm.n <- vector(length = Ng, mode = "numeric")
  ES.norm.p <- vector(length = Ng, mode = "numeric")

  pos.size <- vector(length = Ng, mode = "numeric")
  neg.size <- vector(length = Ng, mode = "numeric")

  for (i in 1:Ng) {
    print(paste("Computing ks test:", i, sep = ""))
    gene.set <- gs[[i]]
    gene.set.index <- match(gene.set, gene.labels)
    gene.set.index <- unique(na.omit(gene.set.index))
    ##double check num
    # if(length(gene.set.index)!=(gs.size.final[i]-cordrop))
    #   warning(paste("gene number in geneset",i, "cor has problem"))
    gene.set.cor <- cor[gene.set.index]  #cor按照gene.label的顺序筛选出基因集对应的cor

    # tag.indicator <- sign(match(gene.list, gene.set.index, nomatch = 0))  # notice that the sign is 0 (no tag) or 1 (tag)
    # no.tag.indicator <- 1 - tag.indicator
    # N <- length(gene.list)
    # Nh <- length(gene.set.index)
    # Nm <- N - Nh
    # if (method == "noweight") {
    #   correl.vector1 <- rep(1, N)
    #   correl.vector2 <- rep(1, N)
    # }else if(method == "oneweight"){
    #   correl.vector1 <- cor.dec
    #   correl.vector2 <- rep(1, N)
    # }else if(method == "twoweight"){
    #   correl.vector1 <- cor.dec
    #   correl.vector2 <- cor.dec
    # }


    # alpha <- Param
    # correl.vector1 <- abs(correl.vector1^alpha)
    # sum.correl.tag1 <- sum(correl.vector1[tag.indicator == 1])
    # norm.tag <- 1/sum.correl.tag1
    # correl.vector2 <- abs(correl.vector2^alpha)
    # sum.correl.tag2 <- sum(correl.vector2[tag.indicator == 0])
    # norm.no.tag <- 1/sum.correl.tag2
    # RES <- cumsum(tag.indicator * correl.vector1 * norm.tag - no.tag.indicator * correl.vector2 * norm.no.tag)
    # max.ES <- max(RES)
    # min.ES <- min(RES)
    # if (max.ES > -min.ES) {
    #   # ES <- max.ES
    #   ES <- signif(max.ES, digits = 5)
    #   arg.ES <- which.max(RES)
    # } else {
    #   # ES <- min.ES
    #   ES <- signif(min.ES, digits = 5)
    #   arg.ES <- which.min(RES)
    # }

    if(sum(gene.set.cor != 0) < gs.size.threshold.min){
      ES[i] <- NA
      RES[i,] <- NA
    }else{
      result <- ks.test.weight.effective(gene.set.cor,cor[-gene.set.index], method = method, Param = Param, alternative = "greater", returncontrol = T, droptie = droptie)

      #NES add
      ES.norm.noteffective[i] <- KS.mean.twosides(length(gene.set.cor)*length(cor[-gene.set.index])/(length(gene.set.cor)+length(cor[-gene.set.index])))
      ES.norm[i] <- result$ES.norm

      ES[i] <- result$ES
      RES[i,] <- result$RES
    }
    #for print report
    pos.corsub <- gene.set.cor[gene.set.cor > 0]
    pos.size[i] <- length(pos.corsub)
    if(length(pos.corsub) < cor.size.threshold){
      pos.statistic[i] <- NA
      pos.p[i] <- NA
      pos.RES[i,] <- NA
      pos.ES[i] <- NA
    }else{
      label.subindex <- which(cor[gene.set.index]>0)
      sublabel <- (gene.labels[gene.set.index])[label.subindex]
      index <- match(sublabel, label.pos)

      pos.result.noteffective<-ks.test.weight(pos.corsub,pos.cor[-index], method = method, Param = Param, alternative = "greater", droptie = droptie)
      pos.statistic.noteffective[i] <- pos.result.noteffective$statistic
      pos.p.noteffective[i] <- pos.result.noteffective$p.value
      pos.RES.noteffective[i,] <- pos.result.noteffective$RES
      pos.ES.noteffective[i] <- pos.result.noteffective$ES
      #NES add
      ES.norm.p.noteffective[i] <- pos.result.noteffective$ES.norm


      pos.result<-ks.test.weight.effective(pos.corsub,pos.cor[-index], method = method, Param = Param, alternative = "greater", droptie = droptie)
      pos.statistic[i] <- pos.result$statistic
      pos.p[i] <- pos.result$p.value
      pos.RES[i,] <- pos.result$RES
      pos.ES[i] <- pos.result$ES
      #NES add
      ES.norm.p[i] <- pos.result$ES.norm

    }
    neg.corsub <- gene.set.cor[gene.set.cor < 0]
    neg.size[i] <- length(neg.corsub)
    if(length(neg.corsub) < cor.size.threshold){
      neg.statistic[i] <- NA
      neg.p[i] <- NA
      neg.RES[i,] <- NA
      neg.ES[i] <- NA
    }else{
      label.subindex <- which(cor[gene.set.index]<0)
      sublabel <- (gene.labels[gene.set.index])[label.subindex]
      index <- match(sublabel, label.neg)

      neg.result.noteffective<-ks.test.weight(neg.corsub,neg.cor[setdiff(1:length(neg.cor),index)], method = method, Param = Param, alternative = "less", droptie = droptie)
      neg.statistic.noteffective[i] <- neg.result.noteffective$statistic
      neg.p.noteffective[i] <- neg.result.noteffective$p.value
      neg.RES.noteffective[i,] <- neg.result.noteffective$RES
      neg.ES.noteffective[i] <- neg.result.noteffective$ES
      #NES add
      ES.norm.n.noteffective[i] <- neg.result.noteffective$ES.norm

      neg.result<-ks.test.weight.effective(neg.corsub,neg.cor[setdiff(1:length(neg.cor),index)], method = method, Param = Param, alternative = "less", droptie = droptie)
      neg.statistic[i] <- neg.result$statistic
      neg.p[i] <- neg.result$p.value
      neg.RES[i,] <- neg.result$RES
      neg.ES[i] <- neg.result$ES
      #NES add
      ES.norm.n[i] <- neg.result$ES.norm

    }
  }

  N <- length(geneMatrix[, 1])
  Ns <- length(geneMatrix[1, ])

  print(c("Number of genes:", N))
  print(c("Number of Gene Sets:", Ng))
  print(c("Number of samples:", Ns))
  print(c("Original number of Gene Sets:", max.Ng))
  print(c("Maximum gene set size:", max.size))
  print(c("Minimum gene set size:", min.size))

  # if(databasefdr==T){
  #
  #   groups <- sub("_.*", "", gs.names)
  #
  #   pos.group.fdr <- split(pos.p, groups)
  #   neg.group.fdr <- split(neg.p, groups)
  #
  #   pos.group.fdr <- lapply(pos.group.fdr, function(x) {
  #     p.adjust(x, method = "fdr")
  #   })
  #
  #   neg.group.fdr <- lapply(neg.group.fdr, function(x) {
  #     p.adjust(x, method = "fdr")
  #   })
  #
  #   pos.group.fdr <- unlist(pos.group.fdr)
  #   neg.group.fdr <- unlist(neg.group.fdr)
  # }

  pos.FDR<-p.adjust(pos.p, method = "fdr")
  report.pos <- data.frame(gs.names, gs.size.final, pos.size ,pos.ES, pos.statistic, pos.p, pos.FDR, ES.norm.p, pos.ES.noteffective, pos.statistic.noteffective, pos.p.noteffective, ES.norm.p.noteffective, ES, ES.norm , ES.norm.noteffective)
  names(report.pos) <- c("GS", "SIZE", "pos.size" , "pos.ES", "pos.statistic" , "p.vals", "FDR", "pos.ES.norm", "pos.ES.noteffective", "pos.statistic.noteffective" , "p.vals.noteffective","pos.ES.norm.noteffective","ES", "ES.norm" , "ES.norm.noteffective")

  neg.FDR<-p.adjust(neg.p, method = "fdr")
  report.neg <- data.frame(gs.names, gs.size.final, neg.size ,neg.ES, neg.statistic, neg.p, neg.FDR, ES.norm.n, neg.ES.noteffective, neg.statistic.noteffective, neg.p.noteffective, ES.norm.n.noteffective, ES, ES.norm , ES.norm.noteffective)
  names(report.neg) <- c("GS", "SIZE", "neg.size" ,"neg.ES", "neg.statistic" , "p.vals","FDR", "neg.ES.norm", "neg.ES.noteffective", "neg.statistic.noteffective" , "p.vals.noteffective", "neg.ES.norm.noteffective","ES", "ES.norm" , "ES.norm.noteffective")


  # report.posindex <- order(pos.p, decreasing = F)
  # report.pos.rank <- report.pos[report.posindex,]
  # report.negindex <- order(neg.p, decreasing = F)
  # report.neg.rank <- report.neg[report.negindex,]

  # p.combine <- ifelse(is.na(pos.p) & is.na(neg.p), NA, ifelse(is.na(pos.p), neg.p, ifelse(is.na(neg.p), pos.p, pmin(pos.p, neg.p, na.rm = TRUE))))
  # report.index <- order(p.combine,decreasing = F)

  sign.p <- ifelse(is.na(pos.p) & is.na(neg.p), NA, ifelse(is.na(pos.p), -1, ifelse(is.na(neg.p), 1, ifelse(pos.p<neg.p, 1, -1))))

  report1 <- report.pos[which(sign.p==1),]
  report2 <- report.neg[which(sign.p==-1),]

  # pos.rank1<-order(as.numeric(report1$p.vals), decreasing = F)
  # pos.rank2<-order(as.numeric(report1$pos.statistic), decreasing = T)
  # pos.rank<-RankAggreg(rbind(pos.rank1, pos.rank2),k = length(pos.rank1), method = "CE")$top.list

  # neg.rank1<-order(as.numeric(report2$p.vals), decreasing = F)
  # neg.rank2<-order(as.numeric(report2$neg.statistic), decreasing = T)
  # neg.rank<-RankAggreg(rbind(neg.rank1, neg.rank2),k = length(neg.rank1), method = "CE")$top.list

  # report.pos.rankaggreg<-report1[pos.rank,]
  # report.neg.rankaggreg<-report2[neg.rank,]

  report1.rank <- report1[c(order(as.numeric(report1$p.vals), decreasing = F)),]
  report2.rank <- report2[c(order(as.numeric(report2$p.vals), decreasing = F)),]

  report.pos <- report.pos[c(order(as.numeric(report.pos$p.vals), decreasing = F)),]
  report.neg <- report.neg[c(order(as.numeric(report.neg$p.vals), decreasing = F)),]

  # return(list(report1 = report1.rank, report2 = report2.rank, ES = ES, RES = RES, report.all.pos = report.pos, report.all.neg = report.neg, report.pos.rankaggreg= report.pos.rankaggreg,report.neg.rankaggreg = report.neg.rankaggreg ))
  return(list(report1 = report1.rank, report2 = report2.rank, ES = ES, RES = RES, report.all.pos = report.pos, report.all.neg = report.neg,cor = cor))
}

iGSEA.deseq.stat <- function(geneMatrix, gene.labels ,  class.labels , geneset,
                             exact = NULL, Param = 1, method = "twoweight",
                             gs.size.threshold.min = 5,
                             gs.size.threshold.max = 1000,
                             cor.size.threshold = 2, sigma.correction = "GeneCluster",reverse.sign = F, databasefdr = F, droptie = F, datacounts = datacounts, group = group) {
  # alternative = c("two.sided", "less", "greater")
  # alternative <- match.arg(alternative)
  # method <- match.arg(method)
  # gc()
  if(gs.size.threshold.min<=0)
    warning("geneset should at least have one gene")
  # row_sd <- apply(geneMatrix, 1, sd)
  # drop.g.index <- which(row_sd==0)
  # print(paste("drop", length(drop.g.index) ,"genes where sd = 0"))
  # if(length(drop.g.index)!=0){
  #   geneMatrix<-geneMatrix[-drop.g.index,]
  #   gene.labels<-gene.labels[-drop.g.index]
  # }

  dds <- DESeqDataSetFromMatrix(countData = round(datacounts),
                                colData = group,
                                design = ~ group)
  dds <- DESeq(dds)
  resultsNames(dds)
  res <- results(dds)

  #不筛选stat
  res_deseq2 <- as.data.frame(res)
  res_deseq2 <- res_deseq2[res_deseq2$baseMean>0,]
  res_deseq2$genes = rownames(res_deseq2)
  cluster.genes<- res_deseq2 %>% arrange(desc(stat)) %>% dplyr::select(genes,stat)
  ranks<- deframe(cluster.genes)
  # #不筛选log2FC
  # res_deseq2 <- as.data.frame(res)
  # res_deseq2 <- res_deseq2[res_deseq2$baseMean>0,]
  # res_deseq2$genes = rownames(res_deseq2)
  # cluster.genes<- res_deseq2 %>% arrange(desc(log2FoldChange)) %>% dplyr::select(genes,log2FoldChange)
  # ranks<- deframe(cluster.genes)
  cor <- ranks
  gene.labels <- names(cor)


  # dim(geneMatrix)
  cols <- length(geneMatrix[1, ])
  rows <- length(geneMatrix[, 1])
  if(rows<5000){
    warning("The number of remaining genes is less than 5,000")
  }
  # sort samples according to phenotype

  col.index <- order(class.labels, decreasing = F)
  class.labels <- class.labels[col.index]
  for (j in 1:rows) {
    geneMatrix[j, ] <- geneMatrix[j, col.index]
  }
  # colnames(geneMatrix) <- sample.names
  # rownames(geneMatrix) <- gene.labels
  # Read input gene set database
  # geneset<-examplePathways



  max.Ng <- length(geneset) #max.Ng基因集数量
  gs<-geneset

  drop.gs.index<-vector( mode = "numeric")
  gs.size.org <- vector(length = max.Ng, mode = "numeric")#每个基因集基因的数量
  gs.size <- vector(length = max.Ng, mode = "numeric")
  for (i in 1:max.Ng) {
    gs.tags<-unlist(strsplit(gs[[i]], "\\t"))
    gs.tags<-unique(gs.tags)
    gs.size.org[i] <- length(gs.tags)
    existing.set <- is.element(gs.tags, gene.labels)
    gs.size[i] <- length(existing.set[existing.set == T])
    gs[[i]] <-c(gs.tags[existing.set]) ##去重检验是否存在在矩阵中
    if ((gs.size[i] < gs.size.threshold.min) || (gs.size[i] > gs.size.threshold.max)){
      drop.gs.index <- c(drop.gs.index,i)
    }
    # if(gs.size.org[i]!=gs.size[i])
    #   print(paste(gs.size.org[i],gs.size[i]))
  }

  if (length(drop.gs.index) == 0) {
    gs.size.final<-gs.size
  } else {
    gs <- gs[-drop.gs.index]
    gs.size.final <- gs.size[-drop.gs.index]
  }


  ##check gs num
  if(length(gs)!= (max.Ng-length(drop.gs.index)))
    warning("dropping geneset has problem")

  gs.names <- names(gs)
  Ng <- length(gs)
  max.size <- max(gs.size.final)
  min.size <- min(gs.size.final)

  # cor.result <- calculatecor(geneMatrix, class.labels, sigma.correction)
  # cor <- cor.result$cor
  #
  # indexinf <- is.finite(cor)
  # cordrop <- length(cor)-length(indexinf)
  # cor <- cor[indexinf]
  # gene.labels <- gene.labels[indexinf]

  # if(reverse.sign == T)
  #   cor <- -cor
  # cor.dec <- cor.result$cor.dec
  # gene.list <- cor.result$gene.list#dec的index
  pos.cor <- cor[cor > 0]
  neg.cor <- cor[cor < 0]

  label.pos.index <- which(cor > 0)
  label.pos <- gene.labels[label.pos.index]

  label.neg.index <- which(cor < 0)
  label.neg <- gene.labels[label.neg.index]

  RES <- matrix(nrow = Ng, ncol = length(cor))
  ES <- vector(length = Ng, mode = "numeric")

  pos.ES <- vector(length = Ng, mode = "numeric")
  pos.p <- vector(length = Ng, mode = "numeric")
  pos.statistic <- vector(length = Ng, mode = "numeric")
  pos.RES <- matrix(nrow = Ng, ncol = length(pos.cor))
  neg.ES <- vector(length = Ng, mode = "numeric")
  neg.p <- vector(length = Ng, mode = "numeric")
  neg.statistic <- vector(length = Ng, mode = "numeric")
  neg.RES <- matrix(nrow = Ng, ncol = length(neg.cor))

  pos.ES.noteffective <- vector(length = Ng, mode = "numeric")
  pos.p.noteffective <- vector(length = Ng, mode = "numeric")
  pos.statistic.noteffective <- vector(length = Ng, mode = "numeric")
  pos.RES.noteffective <- matrix(nrow = Ng, ncol = length(pos.cor))
  neg.ES.noteffective <- vector(length = Ng, mode = "numeric")
  neg.p.noteffective <- vector(length = Ng, mode = "numeric")
  neg.statistic.noteffective <- vector(length = Ng, mode = "numeric")
  neg.RES.noteffective <- matrix(nrow = Ng, ncol = length(neg.cor))
  #NES add
  ES.norm.noteffective <- vector(length = Ng, mode = "numeric")
  ES.norm.n.noteffective <- vector(length = Ng, mode = "numeric")
  ES.norm.p.noteffective <- vector(length = Ng, mode = "numeric")
  ES.norm <- vector(length = Ng, mode = "numeric")
  ES.norm.n <- vector(length = Ng, mode = "numeric")
  ES.norm.p <- vector(length = Ng, mode = "numeric")

  pos.size <- vector(length = Ng, mode = "numeric")
  neg.size <- vector(length = Ng, mode = "numeric")

  for (i in 1:Ng) {
    print(paste("Computing ks test:", i, sep = ""))
    gene.set <- gs[[i]]
    gene.set.index <- match(gene.set, gene.labels)
    gene.set.index <- unique(na.omit(gene.set.index))
    ##double check num
    # if(length(gene.set.index)!=(gs.size.final[i]-cordrop))
    #   warning(paste("gene number in geneset",i, "cor has problem"))
    gene.set.cor <- cor[gene.set.index]  #cor按照gene.label的顺序筛选出基因集对应的cor

    # tag.indicator <- sign(match(gene.list, gene.set.index, nomatch = 0))  # notice that the sign is 0 (no tag) or 1 (tag)
    # no.tag.indicator <- 1 - tag.indicator
    # N <- length(gene.list)
    # Nh <- length(gene.set.index)
    # Nm <- N - Nh
    # if (method == "noweight") {
    #   correl.vector1 <- rep(1, N)
    #   correl.vector2 <- rep(1, N)
    # }else if(method == "oneweight"){
    #   correl.vector1 <- cor.dec
    #   correl.vector2 <- rep(1, N)
    # }else if(method == "twoweight"){
    #   correl.vector1 <- cor.dec
    #   correl.vector2 <- cor.dec
    # }


    # alpha <- Param
    # correl.vector1 <- abs(correl.vector1^alpha)
    # sum.correl.tag1 <- sum(correl.vector1[tag.indicator == 1])
    # norm.tag <- 1/sum.correl.tag1
    # correl.vector2 <- abs(correl.vector2^alpha)
    # sum.correl.tag2 <- sum(correl.vector2[tag.indicator == 0])
    # norm.no.tag <- 1/sum.correl.tag2
    # RES <- cumsum(tag.indicator * correl.vector1 * norm.tag - no.tag.indicator * correl.vector2 * norm.no.tag)
    # max.ES <- max(RES)
    # min.ES <- min(RES)
    # if (max.ES > -min.ES) {
    #   # ES <- max.ES
    #   ES <- signif(max.ES, digits = 5)
    #   arg.ES <- which.max(RES)
    # } else {
    #   # ES <- min.ES
    #   ES <- signif(min.ES, digits = 5)
    #   arg.ES <- which.min(RES)
    # }

    if(sum(gene.set.cor != 0) < gs.size.threshold.min){
      ES[i] <- NA
      RES[i,] <- NA
    }else{
      result <- ks.test.weight.effective(gene.set.cor,cor[-gene.set.index], method = method, Param = Param, alternative = "greater", returncontrol = T, droptie = droptie)

      #NES add
      ES.norm.noteffective[i] <- KS.mean.twosides(length(gene.set.cor)*length(cor[-gene.set.index])/(length(gene.set.cor)+length(cor[-gene.set.index])))
      ES.norm[i] <- result$ES.norm

      ES[i] <- result$ES
      RES[i,] <- result$RES
    }
    #for print report
    pos.corsub <- gene.set.cor[gene.set.cor > 0]
    pos.size[i] <- length(pos.corsub)
    if(length(pos.corsub) < cor.size.threshold){
      pos.statistic[i] <- NA
      pos.p[i] <- NA
      pos.RES[i,] <- NA
      pos.ES[i] <- NA
    }else{
      label.subindex <- which(cor[gene.set.index]>0)
      sublabel <- (gene.labels[gene.set.index])[label.subindex]
      index <- match(sublabel, label.pos)

      pos.result.noteffective<-ks.test.weight(pos.corsub,pos.cor[-index], method = method, Param = Param, alternative = "greater", droptie = droptie)
      pos.statistic.noteffective[i] <- pos.result.noteffective$statistic
      pos.p.noteffective[i] <- pos.result.noteffective$p.value
      pos.RES.noteffective[i,] <- pos.result.noteffective$RES
      pos.ES.noteffective[i] <- pos.result.noteffective$ES
      #NES add
      ES.norm.p.noteffective[i] <- pos.result.noteffective$ES.norm

      pos.result<-ks.test.weight.effective(pos.corsub,pos.cor[-index], method = method, Param = Param, alternative = "greater", droptie = droptie)
      pos.statistic[i] <- pos.result$statistic
      pos.p[i] <- pos.result$p.value
      pos.RES[i,] <- pos.result$RES
      pos.ES[i] <- pos.result$ES
      #NES add
      ES.norm.p[i] <- pos.result$ES.norm

    }
    neg.corsub <- gene.set.cor[gene.set.cor < 0]
    neg.size[i] <- length(neg.corsub)
    if(length(neg.corsub) < cor.size.threshold){
      neg.statistic[i] <- NA
      neg.p[i] <- NA
      neg.RES[i,] <- NA
      neg.ES[i] <- NA
    }else{
      label.subindex <- which(cor[gene.set.index]<0)
      sublabel <- (gene.labels[gene.set.index])[label.subindex]
      index <- match(sublabel, label.neg)

      neg.result.noteffective<-ks.test.weight(neg.corsub,neg.cor[setdiff(1:length(neg.cor),index)], method = method, Param = Param, alternative = "less", droptie = droptie)
      neg.statistic.noteffective[i] <- neg.result.noteffective$statistic
      neg.p.noteffective[i] <- neg.result.noteffective$p.value
      neg.RES.noteffective[i,] <- neg.result.noteffective$RES
      neg.ES.noteffective[i] <- neg.result.noteffective$ES
      #NES add
      ES.norm.n.noteffective[i] <- neg.result.noteffective$ES.norm

      neg.result<-ks.test.weight.effective(neg.corsub,neg.cor[setdiff(1:length(neg.cor),index)], method = method, Param = Param, alternative = "less", droptie = droptie)
      neg.statistic[i] <- neg.result$statistic
      neg.p[i] <- neg.result$p.value
      neg.RES[i,] <- neg.result$RES
      neg.ES[i] <- neg.result$ES
      #NES add
      ES.norm.n[i] <- neg.result$ES.norm

    }
  }

  N <- length(geneMatrix[, 1])
  Ns <- length(geneMatrix[1, ])

  print(c("Number of genes:", N))
  print(c("Number of Gene Sets:", Ng))
  print(c("Number of samples:", Ns))
  print(c("Original number of Gene Sets:", max.Ng))
  print(c("Maximum gene set size:", max.size))
  print(c("Minimum gene set size:", min.size))

  # if(databasefdr==T){
  #
  #   groups <- sub("_.*", "", gs.names)
  #
  #   pos.group.fdr <- split(pos.p, groups)
  #   neg.group.fdr <- split(neg.p, groups)
  #
  #   pos.group.fdr <- lapply(pos.group.fdr, function(x) {
  #     p.adjust(x, method = "fdr")
  #   })
  #
  #   neg.group.fdr <- lapply(neg.group.fdr, function(x) {
  #     p.adjust(x, method = "fdr")
  #   })
  #
  #   pos.group.fdr <- unlist(pos.group.fdr)
  #   neg.group.fdr <- unlist(neg.group.fdr)
  # }


  pos.FDR<-p.adjust(pos.p, method = "fdr")
  report.pos <- data.frame(gs.names, gs.size.final, pos.size ,pos.ES, pos.statistic, pos.p, pos.FDR, ES.norm.p, pos.ES.noteffective, pos.statistic.noteffective, pos.p.noteffective, ES.norm.p.noteffective, ES, ES.norm , ES.norm.noteffective)
  names(report.pos) <- c("GS", "SIZE", "pos.size" , "pos.ES", "pos.statistic" , "p.vals", "FDR", "pos.ES.norm", "pos.ES.noteffective", "pos.statistic.noteffective" , "p.vals.noteffective","pos.ES.norm.noteffective","ES", "ES.norm" , "ES.norm.noteffective")

  neg.FDR<-p.adjust(neg.p, method = "fdr")
  report.neg <- data.frame(gs.names, gs.size.final, neg.size ,neg.ES, neg.statistic, neg.p, neg.FDR, ES.norm.n, neg.ES.noteffective, neg.statistic.noteffective, neg.p.noteffective, ES.norm.n.noteffective, ES, ES.norm , ES.norm.noteffective)
  names(report.neg) <- c("GS", "SIZE", "neg.size" ,"neg.ES", "neg.statistic" , "p.vals","FDR", "neg.ES.norm", "neg.ES.noteffective", "neg.statistic.noteffective" , "p.vals.noteffective", "neg.ES.norm.noteffective","ES", "ES.norm" , "ES.norm.noteffective")


  # report.posindex <- order(pos.p, decreasing = F)
  # report.pos.rank <- report.pos[report.posindex,]
  # report.negindex <- order(neg.p, decreasing = F)
  # report.neg.rank <- report.neg[report.negindex,]

  # p.combine <- ifelse(is.na(pos.p) & is.na(neg.p), NA, ifelse(is.na(pos.p), neg.p, ifelse(is.na(neg.p), pos.p, pmin(pos.p, neg.p, na.rm = TRUE))))
  # report.index <- order(p.combine,decreasing = F)

  sign.p <- ifelse(is.na(pos.p) & is.na(neg.p), NA, ifelse(is.na(pos.p), -1, ifelse(is.na(neg.p), 1, ifelse(pos.p<neg.p, 1, -1))))

  report1 <- report.pos[which(sign.p==1),]
  report2 <- report.neg[which(sign.p==-1),]

  # pos.rank1<-order(as.numeric(report1$p.vals), decreasing = F)
  # pos.rank2<-order(as.numeric(report1$pos.statistic), decreasing = T)
  # pos.rank<-RankAggreg(rbind(pos.rank1, pos.rank2),k = length(pos.rank1), method = "CE")$top.list

  # neg.rank1<-order(as.numeric(report2$p.vals), decreasing = F)
  # neg.rank2<-order(as.numeric(report2$neg.statistic), decreasing = T)
  # neg.rank<-RankAggreg(rbind(neg.rank1, neg.rank2),k = length(neg.rank1), method = "CE")$top.list

  # report.pos.rankaggreg<-report1[pos.rank,]
  # report.neg.rankaggreg<-report2[neg.rank,]

  report1.rank <- report1[c(order(as.numeric(report1$p.vals), decreasing = F)),]
  report2.rank <- report2[c(order(as.numeric(report2$p.vals), decreasing = F)),]

  report.pos <- report.pos[c(order(as.numeric(report.pos$p.vals), decreasing = F)),]
  report.neg <- report.neg[c(order(as.numeric(report.neg$p.vals), decreasing = F)),]

  # return(list(report1 = report1.rank, report2 = report2.rank, ES = ES, RES = RES, report.all.pos = report.pos, report.all.neg = report.neg, report.pos.rankaggreg= report.pos.rankaggreg,report.neg.rankaggreg = report.neg.rankaggreg ))
  return(list(report1 = report1.rank, report2 = report2.rank, ES = ES, RES = RES, report.all.pos = report.pos, report.all.neg = report.neg,cor = cor))
}

