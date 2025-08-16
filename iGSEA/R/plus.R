pluscode.igsea.geneset <-function(datacounts, group, geneset ,wd = getwd() , datasetname, sigma.correction="GeneCluster", method = "twoweight",datatype="norm&log"){
  max(datacounts)
  min(datacounts)
  # datacounts <- dataclean(datacounts,group)
  if(datatype=="norm&log"){
    #判断是否要norm
    head(datacounts)
    datacounts<-norm.rnaseq(datacounts)
    head(datacounts)
  }else if(datatype=="log"){
    datacounts<-log2(datacounts+1)
  }else if(datatype=="norm"){
    datacounts<- t(t(datacounts) / colSums(datacounts) * 1e6)
  }else if(datatype=="no"){

  }else{
    warning("datatype should be norm&log or log or no")
  }

  datacounts<-drop_gene(datacounts)

  ###counts结束
  gene.labels <- rownames(datacounts)
  datacounts <- as.matrix(datacounts)

  #分组的condition结束 两类的结果
  class.v<-numeric()
  for (i in 1:length(group$group)) {
    if(group$group[i]==group$group[1])
      class.v[i]<-0
    else
      class.v[i]<-1
  }

  if(levels(group$group)[1]==group$group[1]){
    reverse.sign <- TRUE
  }else{
    reverse.sign <- FALSE
  }

  geneset <- lapply(geneset, unique)

  igsearesult<-iGSEA(geneMatrix = datacounts, gene.labels = gene.labels, class.labels = class.v, geneset = geneset,
                     method = method , sigma.correction = sigma.correction , reverse.sign = reverse.sign)

  return(list(igsea_pos=igsearesult$report.all.pos,igsea_neg=igsearesult$report.all.neg))
}

pluscode.deseq.igsea.geneset <- function(datacounts, group, geneset, wd = getwd() , datasetname, sigma.correction="GeneCluster", method = "twoweight",datatype="no"){
  max(datacounts)
  min(datacounts)
  # datacounts <- dataclean(datacounts,group)
  if(datatype=="norm&log"){
    #判断是否要norm
    head(datacounts)
    datacounts<-norm.rnaseq(datacounts)
    head(datacounts)
  }else if(datatype=="log"){
    datacounts<-log2(datacounts+1)
  }else if(datatype=="norm"){
    datacounts<- t(t(datacounts) / colSums(datacounts) * 1e6)
  }else if(datatype=="no"){

  }else{
    warning("datatype should be norm&log or log or no")
  }

  datacounts<-drop_gene(datacounts)

  ###counts结束
  gene.labels <- rownames(datacounts)
  datacounts <- as.matrix(datacounts)

  #分组的condition结束 两类的结果
  class.v<-numeric()
  for (i in 1:length(group$group)) {
    if(group$group[i]==group$group[1])
      class.v[i]<-0
    else
      class.v[i]<-1
  }

  if(levels(group$group)[1]==group$group[1]){
    reverse.sign <- TRUE
  }else{
    reverse.sign <- FALSE
  }

  geneset <- lapply(geneset, unique)

  igsearesult<-iGSEA.deseq(geneMatrix = datacounts, gene.labels = gene.labels, class.labels = class.v, geneset = geneset,
                           method = method , sigma.correction = sigma.correction , reverse.sign = reverse.sign, datacounts = datacounts, group = group)

  return(list(igsea_pos=igsearesult$report.all.pos,igsea_neg=igsearesult$report.all.neg))

  # write.xlsx(igsearesult$report.all.pos, file = file.path(wd,paste0(datasetname,"-igsea-h-pos.xlsx")), sheetName = "igsea-h-pos")
  # write.xlsx(igsearesult$report.all.neg, file = file.path(wd,paste0(datasetname,"-igsea-h-neg.xlsx")), sheetName = "igsea-h-neg")

}

pluscode.deseq.stat.igsea.geneset <-function(datacounts, group, geneset, wd = getwd() , datasetname, sigma.correction="GeneCluster", method = "twoweight",datatype="no"){
  max(datacounts)
  min(datacounts)
  # datacounts <- dataclean(datacounts,group)
  if(datatype=="norm&log"){
    #判断是否要norm
    head(datacounts)
    datacounts<-norm.rnaseq(datacounts)
    head(datacounts)
  }else if(datatype=="log"){
    datacounts<-log2(datacounts+1)
  }else if(datatype=="norm"){
    datacounts<- t(t(datacounts) / colSums(datacounts) * 1e6)
  }else if(datatype=="no"){

  }else{
    warning("datatype should be norm&log or log or no")
  }

  datacounts<-drop_gene(datacounts)

  ###counts结束
  gene.labels <- rownames(datacounts)
  datacounts <- as.matrix(datacounts)

  #分组的condition结束 两类的结果
  class.v<-numeric()
  for (i in 1:length(group$group)) {
    if(group$group[i]==group$group[1])
      class.v[i]<-0
    else
      class.v[i]<-1
  }

  if(levels(group$group)[1]==group$group[1]){
    reverse.sign <- TRUE
  }else{
    reverse.sign <- FALSE
  }

  geneset <- lapply(geneset, unique)

  igsearesult<-iGSEA.deseq.stat(geneMatrix = datacounts, gene.labels = gene.labels, class.labels = class.v, geneset = geneset,
                                method = method , sigma.correction = sigma.correction , reverse.sign = reverse.sign, datacounts = datacounts, group = group)

  return(list(igsea_pos=igsearesult$report.all.pos,igsea_neg=igsearesult$report.all.neg))
  # write.xlsx(igsearesult$report.all.pos, file = file.path(wd,paste0(datasetname,"-igsea-h-pos.xlsx")), sheetName = "igsea-h-pos")
  # write.xlsx(igsearesult$report.all.neg, file = file.path(wd,paste0(datasetname,"-igsea-h-neg.xlsx")), sheetName = "igsea-h-neg")

}
# change:Add weighted.score.type
pluscode.gsea.geneset <- function(datacounts, group, geneset, wd = getwd(), datasetname, sigma.correction="GeneCluster",datatype="norm&log", weighted.score.type = 1){

  max(datacounts)
  min(datacounts)

  # datacounts <- dataclean(datacounts,group)

  if(datatype=="norm&log"){
    #判断是否要norm
    head(datacounts)
    datacounts<-norm.rnaseq(datacounts)
    head(datacounts)
  }else if(datatype=="log"){
    datacounts<-log2(datacounts+1)
  }else if(datatype=="norm"){
    datacounts<- t(t(datacounts) / colSums(datacounts) * 1e6)
  }else if(datatype=="no"){

  }else{
    warning("datatype should be norm&log or log or no")
  }

  datacounts<-drop_gene(datacounts)

  ###counts结束
  gene.labels <- rownames(datacounts)
  datacounts <- as.matrix(datacounts)

  #分组的condition结束
  class.v<-numeric()
  for (i in 1:length(group$group)) {
    if(group$group[i]==group$group[1])
      class.v[i]<-0
    else
      class.v[i]<-1
  }
  if(levels(group$group)[1]==group$group[1]){
    reverse.sign <- TRUE
  }else{
    reverse.sign <- FALSE
  }

  # row_sd <- apply(datacounts, 1, sd)
  # drop.g.index <- which(row_sd==0)
  # print(paste("drop", length(drop.g.index) ,"genes where sd = 0"))
  # if(length(drop.g.index)!=0){
  #   datacounts<-datacounts[-drop.g.index,]
  #   gene.labels<-gene.labels[-drop.g.index]
  # }


  rownum<-length(datacounts[,1])
  colnum<-length(datacounts[1,])

  # #change
  # group<-class.v
  #
  #
  # file_gct_line1 <- "#1.2"
  # file_gct_line2 <- paste(c(rownum,colnum),collapse = "\t")
  #
  # file_gct_line3 <- paste(c("NAME","Description",class.v),collapse = "\t")
  #
  # write.table(file_gct_line1, file = "~/Documents/研究生/run fgsea/gsea/gct.txt", append = FALSE , row.names = FALSE, col.names = FALSE,quote = FALSE)
  # write.table(file_gct_line2, file = "~/Documents/研究生/run fgsea/gsea/gct.txt", append = TRUE , row.names = FALSE, col.names = FALSE,quote = FALSE)
  # write.table(file_gct_line3, file = "~/Documents/研究生/run fgsea/gsea/gct.txt", append = TRUE , row.names = FALSE, col.names = FALSE,quote = FALSE)
  # for(i in 1:rownum){
  #   file_gct_line <- paste(c(gene.labels[i],"NA",datacounts[i,]),collapse = "\t")
  #   write.table(file_gct_line, file = "~/Documents/研究生/run fgsea/gsea/gct.txt", append = TRUE , row.names = FALSE, col.names = FALSE,quote = FALSE)
  # }
  #
  #
  # #cls
  # file_cls_line1 <- paste(c(colnum,"2","1"),collapse = " ")
  # write.table(file_cls_line1, file = "~/Documents/研究生/run fgsea/gsea/cls.txt", append = FALSE , row.names = FALSE, col.names = FALSE,quote = FALSE)
  #
  # file_cls_line2 <- paste(c("#","0","1"),collapse = " ")
  # write.table(file_cls_line2, file = "~/Documents/研究生/run fgsea/gsea/cls.txt", append = TRUE , row.names = FALSE, col.names = FALSE,quote = FALSE)
  #
  # file_cls_line3 <- paste(group,collapse = " ")
  # write.table(file_cls_line3, file = "~/Documents/研究生/run fgsea/gsea/cls.txt", append = TRUE , row.names = FALSE, col.names = FALSE,quote = FALSE)

  # group<-class.v


  file_gct_line1 <- "#1.2"
  file_gct_line2 <- paste(c(rownum,colnum),collapse = "\t")

  file_gct_line3 <- paste(c("NAME","Description",class.v),collapse = "\t")

  write.table(file_gct_line1, file = "~/Documents/研究生/run fgsea/gsea/gct.txt", append = FALSE , row.names = FALSE, col.names = FALSE,quote = FALSE)
  write.table(file_gct_line2, file = "~/Documents/研究生/run fgsea/gsea/gct.txt", append = TRUE , row.names = FALSE, col.names = FALSE,quote = FALSE)
  write.table(file_gct_line3, file = "~/Documents/研究生/run fgsea/gsea/gct.txt", append = TRUE , row.names = FALSE, col.names = FALSE,quote = FALSE)
  for(i in 1:rownum){
    file_gct_line <- paste(c(gene.labels[i],"NA",datacounts[i,]),collapse = "\t")
    write.table(file_gct_line, file = "~/Documents/研究生/run fgsea/gsea/gct.txt", append = TRUE , row.names = FALSE, col.names = FALSE,quote = FALSE)
  }


  #cls
  file_cls_line1 <- paste(c(colnum,"2","1"),collapse = " ")
  write.table(file_cls_line1, file = "~/Documents/研究生/run fgsea/gsea/cls.txt", append = FALSE , row.names = FALSE, col.names = FALSE,quote = FALSE)

  file_cls_line2 <- paste(c("#",levels(group$group)),collapse = " ")
  write.table(file_cls_line2, file = "~/Documents/研究生/run fgsea/gsea/cls.txt", append = TRUE , row.names = FALSE, col.names = FALSE,quote = FALSE)

  file_cls_line3 <- paste(as.character(group$group),collapse = " ")
  write.table(file_cls_line3, file = "~/Documents/研究生/run fgsea/gsea/cls.txt", append = TRUE , row.names = FALSE, col.names = FALSE,quote = FALSE)


  # #gmt
  # #hallmark
  # mdb_H <- msigdbr(species = "Homo sapiens", category = "H")
  # geneset<- mdb_H %>% split(x = .$gene_symbol, f = .$gs_name)
  geneset <- lapply(geneset, unique)
  genesetname<-names(geneset)
  genesetnum<-length(genesetname)

  for (i in 1:genesetnum) {
    file_gmt_line <- paste(c(genesetname[i],"Anystring",paste0(geneset[[i]])),collapse = "\t")
    write.table(file_gmt_line, file = "~/Documents/研究生/run fgsea/gsea/gmt.txt", append = i-1 , row.names = FALSE, col.names = FALSE,quote = FALSE)
  }

  GSEAresult<-GSEA(input.ds = "~/Documents/研究生/run fgsea/gsea/gct.txt",
                   input.cls ="~/Documents/研究生/run fgsea/gsea/cls.txt" ,
                   gs.db ="~/Documents/研究生/run fgsea/gsea/gmt.txt",
                   gs.size.threshold.min = 5,gs.size.threshold.max =  1000,
                   nperm = 1000, reverse.sign = reverse.sign,
                   weighted.score.type = weighted.score.type)

  return(list(gsea_pos=GSEAresult$report1,gsea_neg=GSEAresult$report2))

  # write.xlsx(GSEAresult$report1, file = file.path(wd, paste0(datasetname,"-gsea-h-pos.xlsx")), sheetName = "gsea-h-pos")
  # write.xlsx(GSEAresult$report2, file = file.path(wd, paste0(datasetname,"-gsea-h-neg.xlsx")), sheetName = "gsea-h-neg")
}

pluscode.fgsea.geneset<-function(datacounts, group, geneset, wd = getwd() , datasetname ,differtype="yrc",datatype="no"){

  # datacounts <- dataclean(datacounts,group)

  if(datatype=="norm&log"){
    #判断是否要norm
    head(datacounts)
    datacounts<-norm.rnaseq(datacounts)
    head(datacounts)
  }else if(datatype=="log"){
    datacounts<-log2(datacounts+1)
  }else if(datatype=="norm"){
    datacounts<- t(t(datacounts) / colSums(datacounts) * 1e6)
  }else if(datatype=="no"){

  }else{
    warning("datatype should be norm&log or log or no")
  }

  # datacounts=datacounts[rowSums(datacounts>0)>=3,]
  datacounts<-drop_gene(datacounts)

  if(differtype=="yrc"){

    dds <- DESeqDataSetFromMatrix(countData = round(datacounts),
                                  colData = group,
                                  design = ~ group)

    dds <- DESeq(dds)

    resultsNames(dds)
    res <- results(dds)

    geneset<-lapply(geneset, unique)

    #不筛选log2FC
    res_deseq2 <- as.data.frame(res)
    res_deseq2 <- res_deseq2[res_deseq2$baseMean>0,]
    res_deseq2$genes = rownames(res_deseq2)
    cluster.genes<- res_deseq2 %>% arrange(desc(log2FoldChange)) %>% dplyr::select(genes,log2FoldChange)
    ranks<- deframe(cluster.genes)
    # #不筛选stat
    # res_deseq2 <- as.data.frame(res)
    # res_deseq2 <- res_deseq2[res_deseq2$baseMean>0,]
    # res_deseq2$genes = rownames(res_deseq2)
    # cluster.genes<- res_deseq2 %>% arrange(desc(stat)) %>% dplyr::select(genes,stat)
    # ranks<- deframe(cluster.genes)

    # # 基因按log2FC排序
    # res_deseq2 <- as.data.frame(res)%>%
    #   arrange(padj)%>%
    #   dplyr::filter(abs(log2FoldChange) > 0.5, padj < 0.05)
    # res_deseq2$genes = rownames(res_deseq2)
    # cluster.genes<- res_deseq2 %>% arrange(desc(log2FoldChange)) %>% dplyr::select(genes,log2FoldChange)
    # ranks<- deframe(cluster.genes)
    # #基因按stat排序
    # res_deseq2 <- as.data.frame(res)%>%
    #   arrange(padj)%>%
    #   dplyr::filter(abs(stat) > 1.3, padj < 0.05)
    # res_deseq2$genes = rownames(res_deseq2)
    # cluster.genes<- res_deseq2 %>% arrange(desc(stat)) %>% dplyr::select(genes,stat)
    # ranks<- deframe(cluster.genes)

    fgseaRes<- fgsea(geneset, stats = ranks, minSize=5, maxSize=1000, nperm = 1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    # write.xlsx(report1[order(report1$NES,decreasing = T),], file = file.path(wd, paste0(datasetname,"-fgsea-h-pos.xlsx")), sheetName = "fgsea-h-pos")
    # write.xlsx(report2[order(report2$NES,decreasing = F),], file = file.path(wd, paste0(datasetname,"-fgsea-h-neg.xlsx")), sheetName = "fgsea-h-neg")
    return(list(fgsea_pos=report1[order(report1$NES,decreasing = T),], fgsea_neg=report2[order(report2$NES,decreasing = F),]))

  }else if(differtype=="wjx"){

    #limma差异分析
    suppressMessages(library(limma))

    design <- model.matrix(~0+factor(group$group))
    colnames(design)=levels(factor(group$group))
    rownames(design)=colnames(datacounts)
    design

    contrast.matrix<-makeContrasts(contrasts=paste(levels(group$group)[2],"-",levels(group$group)[1]), levels=design)
    contrast.matrix

    ##这个矩阵声明，我们要把progres.组跟stable进行差异分析比较
    ##step1
    fit <- lmFit(datacounts,design)
    ##step2
    fit2 <- contrasts.fit(fit, contrast.matrix) ##这一步很重要，大家可以自行看看效果
    fit2 <- eBayes(fit2)  ## default no trend !!!
    ##eBayes() with trend=TRUE
    ##step3
    tempOutput = topTable(fit2, coef=1, n=Inf)
    nrDEG = na.omit(tempOutput)
    head(nrDEG)
    alldiff <- nrDEG[order(nrDEG$logFC,decreasing = T),]
    id <- alldiff$logFC
    names(id) <- rownames(alldiff)

    ##geneset
    # canonical_pathways <- read.gmt('genesets.v2023.1.Hs.gmt')
    # canonical_pathways$term <- gsub('','',canonical_pathways$term)
    # geneset <- canonical_pathways %>% split(.$term) %>% lapply( "[[", 2)

    #hallmark
    mdb_H <- msigdbr(species = "Homo sapiens", category = "H")
    geneset<- mdb_H %>% split(x = .$gene_symbol, f = .$gs_name)

    fgseaRes <- fgsea(pathways = geneset,stats = id,minSize=5,maxSize=1000,nperm=1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    write.xlsx(report1[order(report1$NES,decreasing = T),], file = file.path(wd, paste0(datasetname,"-fgsea-h-pos.xlsx")), sheetName = "fgsea-h-pos")
    write.xlsx(report2[order(report2$NES,decreasing = F),], file = file.path(wd, paste0(datasetname,"-fgsea-h-neg.xlsx")), sheetName = "fgsea-h-neg")


    #BIOCARTA
    mdb_c2 <- msigdbr(species = "Homo sapiens", category = "C2")
    mdb_kegg = mdb_c2 [grep("^BIOCARTA",mdb_c2 $gs_name),]
    geneset<- mdb_kegg %>% split(x = .$gene_symbol, f = .$gs_name)

    fgseaRes <- fgsea(pathways = geneset,stats = id,minSize=5,maxSize=1000,nperm=1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    write.xlsx(report1[order(report1$NES,decreasing = T),], file = file.path(wd, paste0(datasetname,"-fgsea-biocarta-pos.xlsx")), sheetName = "fgsea-biocarta-pos")
    write.xlsx(report2[order(report2$NES,decreasing = F),], file = file.path(wd, paste0(datasetname,"-fgsea-biocarta-neg.xlsx")), sheetName = "fgsea-biocarta-neg")

    #KEGG
    mdb_c2 <- msigdbr(species = "Homo sapiens", category = "C2")
    mdb_kegg = mdb_c2 [grep("^KEGG",mdb_c2 $gs_name),]
    geneset<- mdb_kegg %>% split(x = .$gene_symbol, f = .$gs_name)

    fgseaRes <- fgsea(pathways = geneset,stats = id,minSize=5,maxSize=1000,nperm=1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    write.xlsx(report1[order(report1$NES,decreasing = T),], file = file.path(wd, paste0(datasetname,"-fgsea-kegg-pos.xlsx")), sheetName = "fgsea-kegg-pos")
    write.xlsx(report2[order(report2$NES,decreasing = F),], file = file.path(wd, paste0(datasetname,"-fgsea-kegg-neg.xlsx")), sheetName = "fgsea-kegg-neg")

    #PID
    mdb_c2 <- msigdbr(species = "Homo sapiens", category = "C2")
    mdb_kegg = mdb_c2 [grep("^PID",mdb_c2 $gs_name),]
    geneset<- mdb_kegg %>% split(x = .$gene_symbol, f = .$gs_name)

    fgseaRes <- fgsea(pathways = geneset,stats = id,minSize=5,maxSize=1000,nperm=1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    write.xlsx(report1[order(report1$NES,decreasing = T),], file = file.path(wd, paste0(datasetname,"-fgsea-pid-pos.xlsx")), sheetName = "fgsea-pid-pos")
    write.xlsx(report2[order(report2$NES,decreasing = F),], file = file.path(wd, paste0(datasetname,"-fgsea-pid-neg.xlsx")), sheetName = "fgsea-pid-neg")

    #WIKIPATHWAYS
    mdb_c2 <- msigdbr(species = "Homo sapiens", category = "C2")
    mdb_kegg = mdb_c2 [grep("^WP",mdb_c2 $gs_name),]
    geneset<- mdb_kegg %>% split(x = .$gene_symbol, f = .$gs_name)

    fgseaRes <- fgsea(pathways = geneset,stats = id,minSize=5,maxSize=1000,nperm=1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    write.xlsx(report1[order(report1$NES,decreasing = T),], file = file.path(wd, paste0(datasetname,"-fgsea-wikipathways-pos.xlsx")), sheetName = "fgsea-wikipathways-pos")
    write.xlsx(report2[order(report2$NES,decreasing = F),], file = file.path(wd, paste0(datasetname,"-fgsea-wikipathways-neg.xlsx")), sheetName = "fgsea-wikipathways-neg")


  }else
    warning("differtype should be yrc or wjx")

}

pluscode.fgseamulti.geneset<-function(datacounts, group, geneset, wd = getwd() , datasetname ,differtype="yrc",datatype="no"){

  # datacounts <- dataclean(datacounts,group)

  if(datatype=="norm&log"){
    #判断是否要norm
    head(datacounts)
    datacounts<-norm.rnaseq(datacounts)
    head(datacounts)
  }else if(datatype=="log"){
    datacounts<-log2(datacounts+1)
  }else if(datatype=="norm"){
    datacounts<- t(t(datacounts) / colSums(datacounts) * 1e6)
  }else if(datatype=="no"){

  }else{
    warning("datatype should be norm&log or log or no")
  }

  # datacounts=datacounts[rowSums(datacounts>0)>=3,]
  datacounts<-drop_gene(datacounts)

  if(differtype=="yrc"){

    dds <- DESeqDataSetFromMatrix(countData = round(datacounts),
                                  colData = group,
                                  design = ~ group)

    dds <- DESeq(dds)

    resultsNames(dds)
    res <- results(dds)

    geneset<-lapply(geneset, unique)

    #不筛选log2FC
    res_deseq2 <- as.data.frame(res)
    res_deseq2 <- res_deseq2[res_deseq2$baseMean>0,]
    res_deseq2$genes = rownames(res_deseq2)
    cluster.genes<- res_deseq2 %>% arrange(desc(log2FoldChange)) %>% dplyr::select(genes,log2FoldChange)
    ranks<- deframe(cluster.genes)
    # #不筛选stat
    # res_deseq2 <- as.data.frame(res)
    # res_deseq2 <- res_deseq2[res_deseq2$baseMean>0,]
    # res_deseq2$genes = rownames(res_deseq2)
    # cluster.genes<- res_deseq2 %>% arrange(desc(stat)) %>% dplyr::select(genes,stat)
    # ranks<- deframe(cluster.genes)

    # # 基因按log2FC排序
    # res_deseq2 <- as.data.frame(res)%>%
    #   arrange(padj)%>%
    #   dplyr::filter(abs(log2FoldChange) > 0.5, padj < 0.05)
    # res_deseq2$genes = rownames(res_deseq2)
    # cluster.genes<- res_deseq2 %>% arrange(desc(log2FoldChange)) %>% dplyr::select(genes,log2FoldChange)
    # ranks<- deframe(cluster.genes)
    # #基因按stat排序
    # res_deseq2 <- as.data.frame(res)%>%
    #   arrange(padj)%>%
    #   dplyr::filter(abs(stat) > 1.3, padj < 0.05)
    # res_deseq2$genes = rownames(res_deseq2)
    # cluster.genes<- res_deseq2 %>% arrange(desc(stat)) %>% dplyr::select(genes,stat)
    # ranks<- deframe(cluster.genes)

    fgseaRes<- fgsea(geneset, stats = ranks, minSize=5, maxSize=1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    # write.xlsx(report1[order(report1$NES,decreasing = T),], file = file.path(wd, paste0(datasetname,"-fgsea-h-pos.xlsx")), sheetName = "fgsea-h-pos")
    # write.xlsx(report2[order(report2$NES,decreasing = F),], file = file.path(wd, paste0(datasetname,"-fgsea-h-neg.xlsx")), sheetName = "fgsea-h-neg")

    return(list(fgseamulti_pos=report1[order(report1$NES,decreasing = T),],fgseamulti_neg=report2[order(report2$NES,decreasing = F),]))



  }else if(differtype=="wjx"){

    #limma差异分析
    suppressMessages(library(limma))

    design <- model.matrix(~0+factor(group$group))
    colnames(design)=levels(factor(group$group))
    rownames(design)=colnames(datacounts)
    design

    contrast.matrix<-makeContrasts(contrasts=paste(levels(group$group)[2],"-",levels(group$group)[1]), levels=design)
    contrast.matrix

    ##这个矩阵声明，我们要把progres.组跟stable进行差异分析比较
    ##step1
    fit <- lmFit(datacounts,design)
    ##step2
    fit2 <- contrasts.fit(fit, contrast.matrix) ##这一步很重要，大家可以自行看看效果
    fit2 <- eBayes(fit2)  ## default no trend !!!
    ##eBayes() with trend=TRUE
    ##step3
    tempOutput = topTable(fit2, coef=1, n=Inf)
    nrDEG = na.omit(tempOutput)
    head(nrDEG)
    alldiff <- nrDEG[order(nrDEG$logFC,decreasing = T),]
    id <- alldiff$logFC
    names(id) <- rownames(alldiff)

    ##geneset
    # canonical_pathways <- read.gmt('genesets.v2023.1.Hs.gmt')
    # canonical_pathways$term <- gsub('','',canonical_pathways$term)
    # geneset <- canonical_pathways %>% split(.$term) %>% lapply( "[[", 2)

    #hallmark
    mdb_H <- msigdbr(species = "Homo sapiens", category = "H")
    geneset<- mdb_H %>% split(x = .$gene_symbol, f = .$gs_name)

    fgseaRes <- fgsea(pathways = geneset,stats = id,minSize=5,maxSize=1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    write.xlsx(report1[order(report1$NES,decreasing = T),], file = file.path(wd, paste0(datasetname,"-fgsea-h-pos.xlsx")), sheetName = "fgsea-h-pos")
    write.xlsx(report2[order(report2$NES,decreasing = F),], file = file.path(wd, paste0(datasetname,"-fgsea-h-neg.xlsx")), sheetName = "fgsea-h-neg")


    #BIOCARTA
    mdb_c2 <- msigdbr(species = "Homo sapiens", category = "C2")
    mdb_kegg = mdb_c2 [grep("^BIOCARTA",mdb_c2 $gs_name),]
    geneset<- mdb_kegg %>% split(x = .$gene_symbol, f = .$gs_name)

    fgseaRes <- fgsea(pathways = geneset,stats = id,minSize=5,maxSize=1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    write.xlsx(report1[order(report1$NES,decreasing = T),], file = file.path(wd, paste0(datasetname,"-fgsea-biocarta-pos.xlsx")), sheetName = "fgsea-biocarta-pos")
    write.xlsx(report2[order(report2$NES,decreasing = F),], file = file.path(wd, paste0(datasetname,"-fgsea-biocarta-neg.xlsx")), sheetName = "fgsea-biocarta-neg")

    #KEGG
    mdb_c2 <- msigdbr(species = "Homo sapiens", category = "C2")
    mdb_kegg = mdb_c2 [grep("^KEGG",mdb_c2 $gs_name),]
    geneset<- mdb_kegg %>% split(x = .$gene_symbol, f = .$gs_name)

    fgseaRes <- fgsea(pathways = geneset,stats = id,minSize=5,maxSize=1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    write.xlsx(report1[order(report1$NES,decreasing = T),], file = file.path(wd, paste0(datasetname,"-fgsea-kegg-pos.xlsx")), sheetName = "fgsea-kegg-pos")
    write.xlsx(report2[order(report2$NES,decreasing = F),], file = file.path(wd, paste0(datasetname,"-fgsea-kegg-neg.xlsx")), sheetName = "fgsea-kegg-neg")

    #PID
    mdb_c2 <- msigdbr(species = "Homo sapiens", category = "C2")
    mdb_kegg = mdb_c2 [grep("^PID",mdb_c2 $gs_name),]
    geneset<- mdb_kegg %>% split(x = .$gene_symbol, f = .$gs_name)

    fgseaRes <- fgsea(pathways = geneset,stats = id,minSize=5,maxSize=1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    write.xlsx(report1[order(report1$NES,decreasing = T),], file = file.path(wd, paste0(datasetname,"-fgsea-pid-pos.xlsx")), sheetName = "fgsea-pid-pos")
    write.xlsx(report2[order(report2$NES,decreasing = F),], file = file.path(wd, paste0(datasetname,"-fgsea-pid-neg.xlsx")), sheetName = "fgsea-pid-neg")

    #WIKIPATHWAYS
    mdb_c2 <- msigdbr(species = "Homo sapiens", category = "C2")
    mdb_kegg = mdb_c2 [grep("^WP",mdb_c2 $gs_name),]
    geneset<- mdb_kegg %>% split(x = .$gene_symbol, f = .$gs_name)

    fgseaRes <- fgsea(pathways = geneset,stats = id,minSize=5,maxSize=1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    write.xlsx(report1[order(report1$NES,decreasing = T),], file = file.path(wd, paste0(datasetname,"-fgsea-wikipathways-pos.xlsx")), sheetName = "fgsea-wikipathways-pos")
    write.xlsx(report2[order(report2$NES,decreasing = F),], file = file.path(wd, paste0(datasetname,"-fgsea-wikipathways-neg.xlsx")), sheetName = "fgsea-wikipathways-neg")


  }else
    warning("differtype should be yrc or wjx")

}
pluscode.fgsea.stat.geneset<-function(datacounts, group, geneset, wd = getwd() , datasetname ,differtype="yrc",datatype="no"){

  # datacounts <- dataclean(datacounts,group)

  if(datatype=="norm&log"){
    #判断是否要norm
    head(datacounts)
    datacounts<-norm.rnaseq(datacounts)
    head(datacounts)
  }else if(datatype=="log"){
    datacounts<-log2(datacounts+1)
  }else if(datatype=="norm"){
    datacounts<- t(t(datacounts) / colSums(datacounts) * 1e6)
  }else if(datatype=="no"){

  }else{
    warning("datatype should be norm&log or log or no")
  }

  # datacounts=datacounts[rowSums(datacounts>0)>=3,]
  datacounts<-drop_gene(datacounts)

  if(differtype=="yrc"){

    dds <- DESeqDataSetFromMatrix(countData = round(datacounts),
                                  colData = group,
                                  design = ~ group)

    dds <- DESeq(dds)

    resultsNames(dds)
    res <- results(dds)

    geneset<-lapply(geneset, unique)

    # #不筛选log2FC
    # res_deseq2 <- as.data.frame(res)
    # res_deseq2 <- res_deseq2[res_deseq2$baseMean>0,]
    # res_deseq2$genes = rownames(res_deseq2)
    # cluster.genes<- res_deseq2 %>% arrange(desc(log2FoldChange)) %>% dplyr::select(genes,log2FoldChange)
    # ranks<- deframe(cluster.genes)
    #不筛选stat
    res_deseq2 <- as.data.frame(res)
    res_deseq2 <- res_deseq2[res_deseq2$baseMean>0,]
    res_deseq2$genes = rownames(res_deseq2)
    cluster.genes<- res_deseq2 %>% arrange(desc(stat)) %>% dplyr::select(genes,stat)
    ranks<- deframe(cluster.genes)

    # # 基因按log2FC排序
    # res_deseq2 <- as.data.frame(res)%>%
    #   arrange(padj)%>%
    #   dplyr::filter(abs(log2FoldChange) > 0.5, padj < 0.05)
    # res_deseq2$genes = rownames(res_deseq2)
    # cluster.genes<- res_deseq2 %>% arrange(desc(log2FoldChange)) %>% dplyr::select(genes,log2FoldChange)
    # ranks<- deframe(cluster.genes)
    # #基因按stat排序
    # res_deseq2 <- as.data.frame(res)%>%
    #   arrange(padj)%>%
    #   dplyr::filter(abs(stat) > 1.3, padj < 0.05)
    # res_deseq2$genes = rownames(res_deseq2)
    # cluster.genes<- res_deseq2 %>% arrange(desc(stat)) %>% dplyr::select(genes,stat)
    # ranks<- deframe(cluster.genes)

    fgseaRes<- fgsea(geneset, stats = ranks, minSize=5, maxSize=1000, nperm = 1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    # write.xlsx(report1[order(report1$NES,decreasing = T),], file = file.path(wd, paste0(datasetname,"-fgsea-h-pos.xlsx")), sheetName = "fgsea-h-pos")
    # write.xlsx(report2[order(report2$NES,decreasing = F),], file = file.path(wd, paste0(datasetname,"-fgsea-h-neg.xlsx")), sheetName = "fgsea-h-neg")

    return(list(fgsea_pos=report1[order(report1$NES,decreasing = T),], fgsea_neg=report2[order(report2$NES,decreasing = F),]))



  }else if(differtype=="wjx"){

    #limma差异分析
    suppressMessages(library(limma))

    design <- model.matrix(~0+factor(group$group))
    colnames(design)=levels(factor(group$group))
    rownames(design)=colnames(datacounts)
    design

    contrast.matrix<-makeContrasts(contrasts=paste(levels(group$group)[2],"-",levels(group$group)[1]), levels=design)
    contrast.matrix

    ##这个矩阵声明，我们要把progres.组跟stable进行差异分析比较
    ##step1
    fit <- lmFit(datacounts,design)
    ##step2
    fit2 <- contrasts.fit(fit, contrast.matrix) ##这一步很重要，大家可以自行看看效果
    fit2 <- eBayes(fit2)  ## default no trend !!!
    ##eBayes() with trend=TRUE
    ##step3
    tempOutput = topTable(fit2, coef=1, n=Inf)
    nrDEG = na.omit(tempOutput)
    head(nrDEG)
    alldiff <- nrDEG[order(nrDEG$logFC,decreasing = T),]
    id <- alldiff$logFC
    names(id) <- rownames(alldiff)

    ##geneset
    # canonical_pathways <- read.gmt('genesets.v2023.1.Hs.gmt')
    # canonical_pathways$term <- gsub('','',canonical_pathways$term)
    # geneset <- canonical_pathways %>% split(.$term) %>% lapply( "[[", 2)

    #hallmark
    mdb_H <- msigdbr(species = "Homo sapiens", category = "H")
    geneset<- mdb_H %>% split(x = .$gene_symbol, f = .$gs_name)

    fgseaRes <- fgsea(pathways = geneset,stats = id,minSize=5,maxSize=1000,nperm=1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    write.xlsx(report1[order(report1$NES,decreasing = T),], file = file.path(wd, paste0(datasetname,"-fgsea-h-pos.xlsx")), sheetName = "fgsea-h-pos")
    write.xlsx(report2[order(report2$NES,decreasing = F),], file = file.path(wd, paste0(datasetname,"-fgsea-h-neg.xlsx")), sheetName = "fgsea-h-neg")


    #BIOCARTA
    mdb_c2 <- msigdbr(species = "Homo sapiens", category = "C2")
    mdb_kegg = mdb_c2 [grep("^BIOCARTA",mdb_c2 $gs_name),]
    geneset<- mdb_kegg %>% split(x = .$gene_symbol, f = .$gs_name)

    fgseaRes <- fgsea(pathways = geneset,stats = id,minSize=5,maxSize=1000,nperm=1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    write.xlsx(report1[order(report1$NES,decreasing = T),], file = file.path(wd, paste0(datasetname,"-fgsea-biocarta-pos.xlsx")), sheetName = "fgsea-biocarta-pos")
    write.xlsx(report2[order(report2$NES,decreasing = F),], file = file.path(wd, paste0(datasetname,"-fgsea-biocarta-neg.xlsx")), sheetName = "fgsea-biocarta-neg")

    #KEGG
    mdb_c2 <- msigdbr(species = "Homo sapiens", category = "C2")
    mdb_kegg = mdb_c2 [grep("^KEGG",mdb_c2 $gs_name),]
    geneset<- mdb_kegg %>% split(x = .$gene_symbol, f = .$gs_name)

    fgseaRes <- fgsea(pathways = geneset,stats = id,minSize=5,maxSize=1000,nperm=1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    write.xlsx(report1[order(report1$NES,decreasing = T),], file = file.path(wd, paste0(datasetname,"-fgsea-kegg-pos.xlsx")), sheetName = "fgsea-kegg-pos")
    write.xlsx(report2[order(report2$NES,decreasing = F),], file = file.path(wd, paste0(datasetname,"-fgsea-kegg-neg.xlsx")), sheetName = "fgsea-kegg-neg")

    #PID
    mdb_c2 <- msigdbr(species = "Homo sapiens", category = "C2")
    mdb_kegg = mdb_c2 [grep("^PID",mdb_c2 $gs_name),]
    geneset<- mdb_kegg %>% split(x = .$gene_symbol, f = .$gs_name)

    fgseaRes <- fgsea(pathways = geneset,stats = id,minSize=5,maxSize=1000,nperm=1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    write.xlsx(report1[order(report1$NES,decreasing = T),], file = file.path(wd, paste0(datasetname,"-fgsea-pid-pos.xlsx")), sheetName = "fgsea-pid-pos")
    write.xlsx(report2[order(report2$NES,decreasing = F),], file = file.path(wd, paste0(datasetname,"-fgsea-pid-neg.xlsx")), sheetName = "fgsea-pid-neg")

    #WIKIPATHWAYS
    mdb_c2 <- msigdbr(species = "Homo sapiens", category = "C2")
    mdb_kegg = mdb_c2 [grep("^WP",mdb_c2 $gs_name),]
    geneset<- mdb_kegg %>% split(x = .$gene_symbol, f = .$gs_name)

    fgseaRes <- fgsea(pathways = geneset,stats = id,minSize=5,maxSize=1000,nperm=1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    write.xlsx(report1[order(report1$NES,decreasing = T),], file = file.path(wd, paste0(datasetname,"-fgsea-wikipathways-pos.xlsx")), sheetName = "fgsea-wikipathways-pos")
    write.xlsx(report2[order(report2$NES,decreasing = F),], file = file.path(wd, paste0(datasetname,"-fgsea-wikipathways-neg.xlsx")), sheetName = "fgsea-wikipathways-neg")


  }else
    warning("differtype should be yrc or wjx")

}

pluscode.fgseamulti.stat.geneset<-function(datacounts, group, geneset, wd = getwd() , datasetname ,differtype="yrc",datatype="no"){

  # datacounts <- dataclean(datacounts,group)

  if(datatype=="norm&log"){
    #判断是否要norm
    head(datacounts)
    datacounts<-norm.rnaseq(datacounts)
    head(datacounts)
  }else if(datatype=="log"){
    datacounts<-log2(datacounts+1)
  }else if(datatype=="norm"){
    datacounts<- t(t(datacounts) / colSums(datacounts) * 1e6)
  }else if(datatype=="no"){

  }else{
    warning("datatype should be norm&log or log or no")
  }

  # datacounts=datacounts[rowSums(datacounts>0)>=3,]
  datacounts<-drop_gene(datacounts)

  if(differtype=="yrc"){

    dds <- DESeqDataSetFromMatrix(countData = round(datacounts),
                                  colData = group,
                                  design = ~ group)

    dds <- DESeq(dds)

    resultsNames(dds)
    res <- results(dds)

    geneset<-lapply(geneset, unique)

    # #不筛选log2FC
    # res_deseq2 <- as.data.frame(res)
    # res_deseq2 <- res_deseq2[res_deseq2$baseMean>0,]
    # res_deseq2$genes = rownames(res_deseq2)
    # cluster.genes<- res_deseq2 %>% arrange(desc(log2FoldChange)) %>% dplyr::select(genes,log2FoldChange)
    # ranks<- deframe(cluster.genes)
    #不筛选stat
    res_deseq2 <- as.data.frame(res)
    res_deseq2 <- res_deseq2[res_deseq2$baseMean>0,]
    res_deseq2$genes = rownames(res_deseq2)
    cluster.genes<- res_deseq2 %>% arrange(desc(stat)) %>% dplyr::select(genes,stat)
    ranks<- deframe(cluster.genes)

    # # 基因按log2FC排序
    # res_deseq2 <- as.data.frame(res)%>%
    #   arrange(padj)%>%
    #   dplyr::filter(abs(log2FoldChange) > 0.5, padj < 0.05)
    # res_deseq2$genes = rownames(res_deseq2)
    # cluster.genes<- res_deseq2 %>% arrange(desc(log2FoldChange)) %>% dplyr::select(genes,log2FoldChange)
    # ranks<- deframe(cluster.genes)
    # #基因按stat排序
    # res_deseq2 <- as.data.frame(res)%>%
    #   arrange(padj)%>%
    #   dplyr::filter(abs(stat) > 1.3, padj < 0.05)
    # res_deseq2$genes = rownames(res_deseq2)
    # cluster.genes<- res_deseq2 %>% arrange(desc(stat)) %>% dplyr::select(genes,stat)
    # ranks<- deframe(cluster.genes)

    fgseaRes<- fgsea(geneset, stats = ranks, minSize=5, maxSize=1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    # write.xlsx(report1[order(report1$NES,decreasing = T),], file = file.path(wd, paste0(datasetname,"-fgsea-h-pos.xlsx")), sheetName = "fgsea-h-pos")
    # write.xlsx(report2[order(report2$NES,decreasing = F),], file = file.path(wd, paste0(datasetname,"-fgsea-h-neg.xlsx")), sheetName = "fgsea-h-neg")
    return(list(fgseamulti_pos=report1[order(report1$NES,decreasing = T),],fgseamulti_neg=report2[order(report2$NES,decreasing = F),]))

  }else if(differtype=="wjx"){

    #limma差异分析
    suppressMessages(library(limma))

    design <- model.matrix(~0+factor(group$group))
    colnames(design)=levels(factor(group$group))
    rownames(design)=colnames(datacounts)
    design

    contrast.matrix<-makeContrasts(contrasts=paste(levels(group$group)[2],"-",levels(group$group)[1]), levels=design)
    contrast.matrix

    ##这个矩阵声明，我们要把progres.组跟stable进行差异分析比较
    ##step1
    fit <- lmFit(datacounts,design)
    ##step2
    fit2 <- contrasts.fit(fit, contrast.matrix) ##这一步很重要，大家可以自行看看效果
    fit2 <- eBayes(fit2)  ## default no trend !!!
    ##eBayes() with trend=TRUE
    ##step3
    tempOutput = topTable(fit2, coef=1, n=Inf)
    nrDEG = na.omit(tempOutput)
    head(nrDEG)
    alldiff <- nrDEG[order(nrDEG$logFC,decreasing = T),]
    id <- alldiff$logFC
    names(id) <- rownames(alldiff)

    ##geneset
    # canonical_pathways <- read.gmt('genesets.v2023.1.Hs.gmt')
    # canonical_pathways$term <- gsub('','',canonical_pathways$term)
    # geneset <- canonical_pathways %>% split(.$term) %>% lapply( "[[", 2)

    #hallmark
    mdb_H <- msigdbr(species = "Homo sapiens", category = "H")
    geneset<- mdb_H %>% split(x = .$gene_symbol, f = .$gs_name)

    fgseaRes <- fgsea(pathways = geneset,stats = id,minSize=5,maxSize=1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    write.xlsx(report1[order(report1$NES,decreasing = T),], file = file.path(wd, paste0(datasetname,"-fgsea-h-pos.xlsx")), sheetName = "fgsea-h-pos")
    write.xlsx(report2[order(report2$NES,decreasing = F),], file = file.path(wd, paste0(datasetname,"-fgsea-h-neg.xlsx")), sheetName = "fgsea-h-neg")


    #BIOCARTA
    mdb_c2 <- msigdbr(species = "Homo sapiens", category = "C2")
    mdb_kegg = mdb_c2 [grep("^BIOCARTA",mdb_c2 $gs_name),]
    geneset<- mdb_kegg %>% split(x = .$gene_symbol, f = .$gs_name)

    fgseaRes <- fgsea(pathways = geneset,stats = id,minSize=5,maxSize=1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    write.xlsx(report1[order(report1$NES,decreasing = T),], file = file.path(wd, paste0(datasetname,"-fgsea-biocarta-pos.xlsx")), sheetName = "fgsea-biocarta-pos")
    write.xlsx(report2[order(report2$NES,decreasing = F),], file = file.path(wd, paste0(datasetname,"-fgsea-biocarta-neg.xlsx")), sheetName = "fgsea-biocarta-neg")

    #KEGG
    mdb_c2 <- msigdbr(species = "Homo sapiens", category = "C2")
    mdb_kegg = mdb_c2 [grep("^KEGG",mdb_c2 $gs_name),]
    geneset<- mdb_kegg %>% split(x = .$gene_symbol, f = .$gs_name)

    fgseaRes <- fgsea(pathways = geneset,stats = id,minSize=5,maxSize=1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    write.xlsx(report1[order(report1$NES,decreasing = T),], file = file.path(wd, paste0(datasetname,"-fgsea-kegg-pos.xlsx")), sheetName = "fgsea-kegg-pos")
    write.xlsx(report2[order(report2$NES,decreasing = F),], file = file.path(wd, paste0(datasetname,"-fgsea-kegg-neg.xlsx")), sheetName = "fgsea-kegg-neg")

    #PID
    mdb_c2 <- msigdbr(species = "Homo sapiens", category = "C2")
    mdb_kegg = mdb_c2 [grep("^PID",mdb_c2 $gs_name),]
    geneset<- mdb_kegg %>% split(x = .$gene_symbol, f = .$gs_name)

    fgseaRes <- fgsea(pathways = geneset,stats = id,minSize=5,maxSize=1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    write.xlsx(report1[order(report1$NES,decreasing = T),], file = file.path(wd, paste0(datasetname,"-fgsea-pid-pos.xlsx")), sheetName = "fgsea-pid-pos")
    write.xlsx(report2[order(report2$NES,decreasing = F),], file = file.path(wd, paste0(datasetname,"-fgsea-pid-neg.xlsx")), sheetName = "fgsea-pid-neg")

    #WIKIPATHWAYS
    mdb_c2 <- msigdbr(species = "Homo sapiens", category = "C2")
    mdb_kegg = mdb_c2 [grep("^WP",mdb_c2 $gs_name),]
    geneset<- mdb_kegg %>% split(x = .$gene_symbol, f = .$gs_name)

    fgseaRes <- fgsea(pathways = geneset,stats = id,minSize=5,maxSize=1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    write.xlsx(report1[order(report1$NES,decreasing = T),], file = file.path(wd, paste0(datasetname,"-fgsea-wikipathways-pos.xlsx")), sheetName = "fgsea-wikipathways-pos")
    write.xlsx(report2[order(report2$NES,decreasing = F),], file = file.path(wd, paste0(datasetname,"-fgsea-wikipathways-neg.xlsx")), sheetName = "fgsea-wikipathways-neg")


  }else
    warning("differtype should be yrc or wjx")

}

##wjx
# gene.labels <- rownames(exp)
# A <- as.matrix(exp)
#
# #判断是否要norm
# head(A)
# A<-log2(A+1)
# head(A)
# #分组的condition结束
# class.v<-numeric()
# for (i in 1:length(group$group)) {
#   if(group$group[i]==group$group[1])
#     class.v[i]<-0
#   else
#     class.v[i]<-1
# }
#
# #hallmark
# mdb_H <- msigdbr(species = "Homo sapiens", category = "H")
# geneset<- mdb_H %>% split(x = .$gene_symbol, f = .$gs_name)
#
# igsearesult<-iGSEA(geneMatrix = A, gene.labels = gene.labels, class.labels = class.v, geneset = geneset,
#                    method = "twoweight",sigma.correction ="No")
#
# write.xlsx(igsearesult$report1, file = file.path(wd, "GSE120106-2-igsea-h-pos.xlsx"), sheetName = "igsea-h-pos")
# write.xlsx(igsearesult$report2, file = file.path(wd, "GSE120106-2-igsea-h-neg.xlsx"), sheetName = "igsea-h-neg")
#
# #BIOCARTA
# mdb_c2 <- msigdbr(species = "Homo sapiens", category = "C2")
# mdb_kegg = mdb_c2 [grep("^BIOCARTA",mdb_c2 $gs_name),]
# geneset<- mdb_kegg %>% split(x = .$gene_symbol, f = .$gs_name)
#
# igsearesult<-iGSEA(geneMatrix = A, gene.labels = gene.labels, class.labels = class.v, geneset = geneset,
#                    method = "twoweight",sigma.correction ="No")
#
# write.xlsx(igsearesult$report1, file = file.path(wd, "GSE120106-2-igsea-biocarta-pos.xlsx"), sheetName = "igsea-biocarta-neg")
# write.xlsx(igsearesult$report2, file = file.path(wd, "GSE120106-2-igsea-biocarta-neg.xlsx"), sheetName = "igsea-biocarta-neg")
#
# #KEGG
# mdb_c2 <- msigdbr(species = "Homo sapiens", category = "C2")
# mdb_kegg = mdb_c2 [grep("^KEGG",mdb_c2 $gs_name),]
# geneset<- mdb_kegg %>% split(x = .$gene_symbol, f = .$gs_name)
#
# igsearesult<-iGSEA(geneMatrix = A, gene.labels = gene.labels, class.labels = class.v, geneset = geneset,
#                    method = "twoweight",sigma.correction ="No")
#
# write.xlsx(igsearesult$report1, file = file.path(wd, "GSE120106-2-igsea-kegg-pos.xlsx"), sheetName = "igsea-kegg-pos")
# write.xlsx(igsearesult$report2, file = file.path(wd, "GSE120106-2-igsea-kegg-neg.xlsx"), sheetName = "igsea-kegg-neg")
#
# #PID
# mdb_c2 <- msigdbr(species = "Homo sapiens", category = "C2")
# mdb_kegg = mdb_c2 [grep("^PID",mdb_c2 $gs_name),]
# geneset<- mdb_kegg %>% split(x = .$gene_symbol, f = .$gs_name)
#
# igsearesult<-iGSEA(geneMatrix = A, gene.labels = gene.labels, class.labels = class.v, geneset = geneset,
#                    method = "twoweight",sigma.correction ="No")
#
# write.xlsx(igsearesult$report1, file = file.path(wd, "GSE120106-2-igsea-pid-pos.xlsx"), sheetName = "igsea-pid-pos")
# write.xlsx(igsearesult$report2, file = file.path(wd, "GSE120106-2-igsea-pid-neg.xlsx"), sheetName = "igsea-pid-neg")
#
# #WIKIPATHWAYS
# mdb_c2 <- msigdbr(species = "Homo sapiens", category = "C2")
# mdb_kegg = mdb_c2 [grep("^WP",mdb_c2 $gs_name),]
# geneset<- mdb_kegg %>% split(x = .$gene_symbol, f = .$gs_name)
#
# igsearesult<-iGSEA(geneMatrix = A, gene.labels = gene.labels, class.labels = class.v, geneset = geneset,
#                    method = "twoweight",sigma.correction ="No")
#
# write.xlsx(igsearesult$report1, file = file.path(wd, "GSE120106-2-igsea-wikipathways-pos.xlsx"), sheetName = "igsea-wikipathways-pos")
# write.xlsx(igsearesult$report2, file = file.path(wd, "GSE120106-2-igsea-wikipathways-neg.xlsx"), sheetName = "igsea-wikipathways-neg")





# conditionsmerge <- conditions
# conditionsmerge$samplename <- rownames(conditions)
# A <- data.frame(samplename=colnames(counts))
# decide <- merge(A, conditionsmerge, by="samplename")
# grouped_rows <- split(rownames(decide), f=decide$group)
# group1<-print(grouped_rows[[1]])
# group2<-print(grouped_rows[[2]])
# sd1 <- apply(counts[,as.numeric(group1)],1,sd)
# sd2 <- apply(counts[,as.numeric(group2)],1,sd)
# which(sd1==0)
# which(sd2==0)
# deletecounts<-counts[union(which(sd1==0),which(sd2==0)),]
# counts <- counts[-union(which(sd1==0),which(sd2==0)),]

pluscode.cor.fgsea.geneset<-function(datacounts, group, geneset, wd = getwd() , datasetname ,differtype="yrc",datatype="norm",sigma.correction="GeneCluster"){

  # datacounts <- dataclean(datacounts,group)

  if(datatype=="norm&log"){
    #判断是否要norm
    head(datacounts)
    datacounts<-norm.rnaseq(datacounts)
    head(datacounts)
  }else if(datatype=="log"){
    datacounts<-log2(datacounts+1)
  }else if(datatype=="norm"){
    datacounts<- t(t(datacounts) / colSums(datacounts) * 1e6)
  }else if(datatype=="no"){

  }else{
    warning("datatype should be norm&log or log or no")
  }

  # datacounts=datacounts[rowSums(datacounts>0)>=3,]
  datacounts<-drop_gene(datacounts)

  if(differtype=="yrc"){

    # dds <- DESeqDataSetFromMatrix(countData = round(datacounts),
    #                               colData = group,
    #                               design = ~ group)
    #
    # dds <- DESeq(dds)
    #
    # resultsNames(dds)
    # res <- results(dds)
    #
    # #不筛选log2FC
    # res_deseq2 <- as.data.frame(res)
    # res_deseq2 <- res_deseq2[res_deseq2$baseMean>0,]
    # res_deseq2$genes = rownames(res_deseq2)
    # cluster.genes<- res_deseq2 %>% arrange(desc(log2FoldChange)) %>% dplyr::select(genes,log2FoldChange)
    # ranks<- deframe(cluster.genes)
    # # #不筛选stat
    # # res_deseq2 <- as.data.frame(res)
    # # res_deseq2 <- res_deseq2[res_deseq2$baseMean>0,]
    # # res_deseq2$genes = rownames(res_deseq2)
    # # cluster.genes<- res_deseq2 %>% arrange(desc(stat)) %>% dplyr::select(genes,stat)
    # # ranks<- deframe(cluster.genes)
    #
    # # # 基因按log2FC排序
    # # res_deseq2 <- as.data.frame(res)%>%
    # #   arrange(padj)%>%
    # #   dplyr::filter(abs(log2FoldChange) > 0.5, padj < 0.05)
    # # res_deseq2$genes = rownames(res_deseq2)
    # # cluster.genes<- res_deseq2 %>% arrange(desc(log2FoldChange)) %>% dplyr::select(genes,log2FoldChange)
    # # ranks<- deframe(cluster.genes)
    # # #基因按stat排序
    # # res_deseq2 <- as.data.frame(res)%>%
    # #   arrange(padj)%>%
    # #   dplyr::filter(abs(stat) > 1.3, padj < 0.05)
    # # res_deseq2$genes = rownames(res_deseq2)
    # # cluster.genes<- res_deseq2 %>% arrange(desc(stat)) %>% dplyr::select(genes,stat)
    # # ranks<- deframe(cluster.genes)

    ###counts结束
    gene.labels <- rownames(datacounts)
    datacounts <- as.matrix(datacounts)

    #分组的condition结束 两类的结果
    class.v<-numeric()
    for (i in 1:length(group$group)) {
      if(group$group[i]==group$group[1])
        class.v[i]<-0
      else
        class.v[i]<-1
    }

    if(levels(group$group)[1]==group$group[1]){
      reverse.sign <- TRUE
    }else{
      reverse.sign <- FALSE
    }

    class.labels <- class.v
    geneMatrix <- datacounts
    cols <- length(geneMatrix[1, ])
    rows <- length(geneMatrix[, 1])

    col.index <- order(class.labels, decreasing = F)
    class.labels <- class.labels[col.index]
    for (j in 1:rows) {
      geneMatrix[j, ] <- geneMatrix[j, col.index]
    }

    cor.result <- calculatecor(geneMatrix, class.labels, sigma.correction)
    cor <- cor.result$cor

    indexinf <- is.finite(cor)
    cordrop <- length(cor)-length(indexinf)
    cor <- cor[indexinf]
    gene.labels <- gene.labels[indexinf]

    if(reverse.sign == T)
      cor <- -cor
    ranks <- cor

    geneset<-lapply(geneset, unique)

    fgseaRes<- fgsea(geneset, stats = ranks, minSize=5, maxSize=1000, nperm = 1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    return(return(list(fgsea_pos=report1[order(report1$NES,decreasing = T),],fgsea_neg=report2[order(report2$NES,decreasing = F),])))
    # write.xlsx(report1[order(report1$NES,decreasing = T),], file = file.path(wd, paste0(datasetname,"-fgsea-h-pos.xlsx")), sheetName = "fgsea-h-pos")
    # write.xlsx(report2[order(report2$NES,decreasing = F),], file = file.path(wd, paste0(datasetname,"-fgsea-h-neg.xlsx")), sheetName = "fgsea-h-neg")


  }else if(differtype=="wjx"){

    #limma差异分析
    suppressMessages(library(limma))

    design <- model.matrix(~0+factor(group$group))
    colnames(design)=levels(factor(group$group))
    rownames(design)=colnames(datacounts)
    design

    contrast.matrix<-makeContrasts(contrasts=paste(levels(group$group)[2],"-",levels(group$group)[1]), levels=design)
    contrast.matrix

    ##这个矩阵声明，我们要把progres.组跟stable进行差异分析比较
    ##step1
    fit <- lmFit(datacounts,design)
    ##step2
    fit2 <- contrasts.fit(fit, contrast.matrix) ##这一步很重要，大家可以自行看看效果
    fit2 <- eBayes(fit2)  ## default no trend !!!
    ##eBayes() with trend=TRUE
    ##step3
    tempOutput = topTable(fit2, coef=1, n=Inf)
    nrDEG = na.omit(tempOutput)
    head(nrDEG)
    alldiff <- nrDEG[order(nrDEG$logFC,decreasing = T),]
    id <- alldiff$logFC
    names(id) <- rownames(alldiff)

    ##geneset
    # canonical_pathways <- read.gmt('genesets.v2023.1.Hs.gmt')
    # canonical_pathways$term <- gsub('','',canonical_pathways$term)
    # geneset <- canonical_pathways %>% split(.$term) %>% lapply( "[[", 2)

    #hallmark
    mdb_H <- msigdbr(species = "Homo sapiens", category = "H")
    geneset<- mdb_H %>% split(x = .$gene_symbol, f = .$gs_name)

    fgseaRes <- fgsea(pathways = geneset,stats = id,minSize=5,maxSize=1000,nperm=1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    write.xlsx(report1[order(report1$NES,decreasing = T),], file = file.path(wd, paste0(datasetname,"-fgsea-h-pos.xlsx")), sheetName = "fgsea-h-pos")
    write.xlsx(report2[order(report2$NES,decreasing = F),], file = file.path(wd, paste0(datasetname,"-fgsea-h-neg.xlsx")), sheetName = "fgsea-h-neg")


    #BIOCARTA
    mdb_c2 <- msigdbr(species = "Homo sapiens", category = "C2")
    mdb_kegg = mdb_c2 [grep("^BIOCARTA",mdb_c2 $gs_name),]
    geneset<- mdb_kegg %>% split(x = .$gene_symbol, f = .$gs_name)

    fgseaRes <- fgsea(pathways = geneset,stats = id,minSize=5,maxSize=1000,nperm=1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    write.xlsx(report1[order(report1$NES,decreasing = T),], file = file.path(wd, paste0(datasetname,"-fgsea-biocarta-pos.xlsx")), sheetName = "fgsea-biocarta-pos")
    write.xlsx(report2[order(report2$NES,decreasing = F),], file = file.path(wd, paste0(datasetname,"-fgsea-biocarta-neg.xlsx")), sheetName = "fgsea-biocarta-neg")

    #KEGG
    mdb_c2 <- msigdbr(species = "Homo sapiens", category = "C2")
    mdb_kegg = mdb_c2 [grep("^KEGG",mdb_c2 $gs_name),]
    geneset<- mdb_kegg %>% split(x = .$gene_symbol, f = .$gs_name)

    fgseaRes <- fgsea(pathways = geneset,stats = id,minSize=5,maxSize=1000,nperm=1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    write.xlsx(report1[order(report1$NES,decreasing = T),], file = file.path(wd, paste0(datasetname,"-fgsea-kegg-pos.xlsx")), sheetName = "fgsea-kegg-pos")
    write.xlsx(report2[order(report2$NES,decreasing = F),], file = file.path(wd, paste0(datasetname,"-fgsea-kegg-neg.xlsx")), sheetName = "fgsea-kegg-neg")

    #PID
    mdb_c2 <- msigdbr(species = "Homo sapiens", category = "C2")
    mdb_kegg = mdb_c2 [grep("^PID",mdb_c2 $gs_name),]
    geneset<- mdb_kegg %>% split(x = .$gene_symbol, f = .$gs_name)

    fgseaRes <- fgsea(pathways = geneset,stats = id,minSize=5,maxSize=1000,nperm=1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    write.xlsx(report1[order(report1$NES,decreasing = T),], file = file.path(wd, paste0(datasetname,"-fgsea-pid-pos.xlsx")), sheetName = "fgsea-pid-pos")
    write.xlsx(report2[order(report2$NES,decreasing = F),], file = file.path(wd, paste0(datasetname,"-fgsea-pid-neg.xlsx")), sheetName = "fgsea-pid-neg")

    #WIKIPATHWAYS
    mdb_c2 <- msigdbr(species = "Homo sapiens", category = "C2")
    mdb_kegg = mdb_c2 [grep("^WP",mdb_c2 $gs_name),]
    geneset<- mdb_kegg %>% split(x = .$gene_symbol, f = .$gs_name)

    fgseaRes <- fgsea(pathways = geneset,stats = id,minSize=5,maxSize=1000,nperm=1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    write.xlsx(report1[order(report1$NES,decreasing = T),], file = file.path(wd, paste0(datasetname,"-fgsea-wikipathways-pos.xlsx")), sheetName = "fgsea-wikipathways-pos")
    write.xlsx(report2[order(report2$NES,decreasing = F),], file = file.path(wd, paste0(datasetname,"-fgsea-wikipathways-neg.xlsx")), sheetName = "fgsea-wikipathways-neg")


  }else
    warning("differtype should be yrc or wjx")

}

pluscode.cor.fgseamulti.geneset<-function(datacounts, group, geneset, wd = getwd() , datasetname ,differtype="yrc",datatype="norm",sigma.correction="GeneCluster"){

  # datacounts <- dataclean(datacounts,group)

  if(datatype=="norm&log"){
    #判断是否要norm
    head(datacounts)
    datacounts<-norm.rnaseq(datacounts)
    head(datacounts)
  }else if(datatype=="log"){
    datacounts<-log2(datacounts+1)
  }else if(datatype=="norm"){
    datacounts<- t(t(datacounts) / colSums(datacounts) * 1e6)
  }else if(datatype=="no"){

  }else{
    warning("datatype should be norm&log or log or no")
  }

  # datacounts=datacounts[rowSums(datacounts>0)>=3,]
  datacounts<-drop_gene(datacounts)

  if(differtype=="yrc"){

    # dds <- DESeqDataSetFromMatrix(countData = round(datacounts),
    #                               colData = group,
    #                               design = ~ group)
    #
    # dds <- DESeq(dds)
    #
    # resultsNames(dds)
    # res <- results(dds)
    #
    # #不筛选log2FC
    # res_deseq2 <- as.data.frame(res)
    # res_deseq2 <- res_deseq2[res_deseq2$baseMean>0,]
    # res_deseq2$genes = rownames(res_deseq2)
    # cluster.genes<- res_deseq2 %>% arrange(desc(log2FoldChange)) %>% dplyr::select(genes,log2FoldChange)
    # ranks<- deframe(cluster.genes)
    # # #不筛选stat
    # # res_deseq2 <- as.data.frame(res)
    # # res_deseq2 <- res_deseq2[res_deseq2$baseMean>0,]
    # # res_deseq2$genes = rownames(res_deseq2)
    # # cluster.genes<- res_deseq2 %>% arrange(desc(stat)) %>% dplyr::select(genes,stat)
    # # ranks<- deframe(cluster.genes)
    #
    # # # 基因按log2FC排序
    # # res_deseq2 <- as.data.frame(res)%>%
    # #   arrange(padj)%>%
    # #   dplyr::filter(abs(log2FoldChange) > 0.5, padj < 0.05)
    # # res_deseq2$genes = rownames(res_deseq2)
    # # cluster.genes<- res_deseq2 %>% arrange(desc(log2FoldChange)) %>% dplyr::select(genes,log2FoldChange)
    # # ranks<- deframe(cluster.genes)
    # # #基因按stat排序
    # # res_deseq2 <- as.data.frame(res)%>%
    # #   arrange(padj)%>%
    # #   dplyr::filter(abs(stat) > 1.3, padj < 0.05)
    # # res_deseq2$genes = rownames(res_deseq2)
    # # cluster.genes<- res_deseq2 %>% arrange(desc(stat)) %>% dplyr::select(genes,stat)
    # # ranks<- deframe(cluster.genes)

    ###counts结束
    gene.labels <- rownames(datacounts)
    datacounts <- as.matrix(datacounts)

    #分组的condition结束 两类的结果
    class.v<-numeric()
    for (i in 1:length(group$group)) {
      if(group$group[i]==group$group[1])
        class.v[i]<-0
      else
        class.v[i]<-1
    }

    if(levels(group$group)[1]==group$group[1]){
      reverse.sign <- TRUE
    }else{
      reverse.sign <- FALSE
    }

    class.labels <- class.v
    geneMatrix <- datacounts
    cols <- length(geneMatrix[1, ])
    rows <- length(geneMatrix[, 1])

    col.index <- order(class.labels, decreasing = F)
    class.labels <- class.labels[col.index]
    for (j in 1:rows) {
      geneMatrix[j, ] <- geneMatrix[j, col.index]
    }

    cor.result <- calculatecor(geneMatrix, class.labels, sigma.correction)
    cor <- cor.result$cor

    indexinf <- is.finite(cor)
    cordrop <- length(cor)-length(indexinf)
    cor <- cor[indexinf]
    gene.labels <- gene.labels[indexinf]

    if(reverse.sign == T)
      cor <- -cor
    ranks <- cor

    geneset<-lapply(geneset, unique)

    fgseaRes<- fgsea(geneset, stats = ranks, minSize=5, maxSize=1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    return(list(fgseamulti_pos=report1[order(report1$NES,decreasing = T),],fgseamulti_neg=report2[order(report2$NES,decreasing = F),]))

  }else if(differtype=="wjx"){

    #limma差异分析
    suppressMessages(library(limma))

    design <- model.matrix(~0+factor(group$group))
    colnames(design)=levels(factor(group$group))
    rownames(design)=colnames(datacounts)
    design

    contrast.matrix<-makeContrasts(contrasts=paste(levels(group$group)[2],"-",levels(group$group)[1]), levels=design)
    contrast.matrix

    ##这个矩阵声明，我们要把progres.组跟stable进行差异分析比较
    ##step1
    fit <- lmFit(datacounts,design)
    ##step2
    fit2 <- contrasts.fit(fit, contrast.matrix) ##这一步很重要，大家可以自行看看效果
    fit2 <- eBayes(fit2)  ## default no trend !!!
    ##eBayes() with trend=TRUE
    ##step3
    tempOutput = topTable(fit2, coef=1, n=Inf)
    nrDEG = na.omit(tempOutput)
    head(nrDEG)
    alldiff <- nrDEG[order(nrDEG$logFC,decreasing = T),]
    id <- alldiff$logFC
    names(id) <- rownames(alldiff)

    ##geneset
    # canonical_pathways <- read.gmt('genesets.v2023.1.Hs.gmt')
    # canonical_pathways$term <- gsub('','',canonical_pathways$term)
    # geneset <- canonical_pathways %>% split(.$term) %>% lapply( "[[", 2)

    #hallmark
    mdb_H <- msigdbr(species = "Homo sapiens", category = "H")
    geneset<- mdb_H %>% split(x = .$gene_symbol, f = .$gs_name)

    fgseaRes <- fgsea(pathways = geneset,stats = id,minSize=5,maxSize=1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    write.xlsx(report1[order(report1$NES,decreasing = T),], file = file.path(wd, paste0(datasetname,"-fgsea-h-pos.xlsx")), sheetName = "fgsea-h-pos")
    write.xlsx(report2[order(report2$NES,decreasing = F),], file = file.path(wd, paste0(datasetname,"-fgsea-h-neg.xlsx")), sheetName = "fgsea-h-neg")


    #BIOCARTA
    mdb_c2 <- msigdbr(species = "Homo sapiens", category = "C2")
    mdb_kegg = mdb_c2 [grep("^BIOCARTA",mdb_c2 $gs_name),]
    geneset<- mdb_kegg %>% split(x = .$gene_symbol, f = .$gs_name)

    fgseaRes <- fgsea(pathways = geneset,stats = id,minSize=5,maxSize=1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    write.xlsx(report1[order(report1$NES,decreasing = T),], file = file.path(wd, paste0(datasetname,"-fgsea-biocarta-pos.xlsx")), sheetName = "fgsea-biocarta-pos")
    write.xlsx(report2[order(report2$NES,decreasing = F),], file = file.path(wd, paste0(datasetname,"-fgsea-biocarta-neg.xlsx")), sheetName = "fgsea-biocarta-neg")

    #KEGG
    mdb_c2 <- msigdbr(species = "Homo sapiens", category = "C2")
    mdb_kegg = mdb_c2 [grep("^KEGG",mdb_c2 $gs_name),]
    geneset<- mdb_kegg %>% split(x = .$gene_symbol, f = .$gs_name)

    fgseaRes <- fgsea(pathways = geneset,stats = id,minSize=5,maxSize=1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    write.xlsx(report1[order(report1$NES,decreasing = T),], file = file.path(wd, paste0(datasetname,"-fgsea-kegg-pos.xlsx")), sheetName = "fgsea-kegg-pos")
    write.xlsx(report2[order(report2$NES,decreasing = F),], file = file.path(wd, paste0(datasetname,"-fgsea-kegg-neg.xlsx")), sheetName = "fgsea-kegg-neg")

    #PID
    mdb_c2 <- msigdbr(species = "Homo sapiens", category = "C2")
    mdb_kegg = mdb_c2 [grep("^PID",mdb_c2 $gs_name),]
    geneset<- mdb_kegg %>% split(x = .$gene_symbol, f = .$gs_name)

    fgseaRes <- fgsea(pathways = geneset,stats = id,minSize=5,maxSize=1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    write.xlsx(report1[order(report1$NES,decreasing = T),], file = file.path(wd, paste0(datasetname,"-fgsea-pid-pos.xlsx")), sheetName = "fgsea-pid-pos")
    write.xlsx(report2[order(report2$NES,decreasing = F),], file = file.path(wd, paste0(datasetname,"-fgsea-pid-neg.xlsx")), sheetName = "fgsea-pid-neg")

    #WIKIPATHWAYS
    mdb_c2 <- msigdbr(species = "Homo sapiens", category = "C2")
    mdb_kegg = mdb_c2 [grep("^WP",mdb_c2 $gs_name),]
    geneset<- mdb_kegg %>% split(x = .$gene_symbol, f = .$gs_name)

    fgseaRes <- fgsea(pathways = geneset,stats = id,minSize=5,maxSize=1000)
    report1<-fgseaRes[fgseaRes$ES>0]
    report2<-fgseaRes[fgseaRes$ES<0]
    write.xlsx(report1[order(report1$NES,decreasing = T),], file = file.path(wd, paste0(datasetname,"-fgsea-wikipathways-pos.xlsx")), sheetName = "fgsea-wikipathways-pos")
    write.xlsx(report2[order(report2$NES,decreasing = F),], file = file.path(wd, paste0(datasetname,"-fgsea-wikipathways-neg.xlsx")), sheetName = "fgsea-wikipathways-neg")


  }else
    warning("differtype should be yrc or wjx")

}

pluscode.gsva.geneset1<-function(datacounts, geneset, group, wd, datasetname){

  datacounts<-drop_gene(datacounts)

  datacounts <- as.matrix(datacounts)
  gsva_Param<-gsvaParam(datacounts,geneset,minSize=5, maxSize=1000, kcdf="Poisson")
  gsva_mat <- gsva(gsva_Param)
  gsva_mat<-data.frame(gsva_mat)

  return(list(gsva_mat=gsva_mat))

}

pluscode.gsva.geneset2<-function(datacounts, geneset, group, wd, datasetname){

  datacounts<-drop_gene(datacounts)

  datacounts <- as.matrix(datacounts)
  zscore_Param<-zscoreParam(datacounts,geneset,minSize=5, maxSize=1000)
  zscoreParam_mat <- gsva(zscore_Param)
  zscoreParam_mat<-data.frame(zscoreParam_mat)

  return(list(zscoreParam_mat=zscoreParam_mat))

}

pluscode.gsva.geneset3<-function(datacounts, geneset, group, wd, datasetname){

  datacounts<-drop_gene(datacounts)

  datacounts <- as.matrix(datacounts)
  plage_Param<-plageParam(datacounts,geneset,minSize=5, maxSize=1000)
  plageParam_mat <- gsva(plage_Param)
  plageParam_mat<-data.frame(plageParam_mat)

  return(list(plageParam_mat=plageParam_mat))

}


pluscode.gsva.geneset4<-function(datacounts, geneset, group, wd, datasetname){

  datacounts<-drop_gene(datacounts)

  datacounts <- as.matrix(datacounts)
  ssgsea_Param<-ssgseaParam(datacounts,geneset,minSize=5, maxSize=1000)
  ssgseaParam_mat <- gsva(ssgsea_Param)
  ssgseaParam_mat<-data.frame(ssgseaParam_mat)

  return(list(ssgseaParam_mat=ssgseaParam_mat))

}

pluscode.gsva.norm.geneset1<-function(datacounts, geneset, group, wd, datasetname){

  datacounts<- t(t(datacounts) / colSums(datacounts) * 1e6)
  datacounts<-drop_gene(datacounts)

  datacounts <- as.matrix(datacounts)
  gsva_Param<-gsvaParam(datacounts,geneset,minSize=5, maxSize=1000, kcdf="Poisson")
  gsva_mat <- gsva(gsva_Param)
  gsva_mat<-data.frame(gsva_mat)


  return(list(gsva_mat=gsva_mat))
}

pluscode.gsva.norm.geneset2<-function(datacounts, geneset, group, wd, datasetname){

  datacounts<- t(t(datacounts) / colSums(datacounts) * 1e6)
  datacounts<-drop_gene(datacounts)

  datacounts <- as.matrix(datacounts)
  zscore_Param<-zscoreParam(datacounts,geneset,minSize=5, maxSize=1000)
  zscoreParam_mat <- gsva(zscore_Param)
  zscoreParam_mat<-data.frame(zscoreParam_mat)

  return(list(zscoreParam_mat=zscoreParam_mat))
}

pluscode.gsva.norm.geneset3<-function(datacounts, geneset, group, wd, datasetname){

  datacounts<- t(t(datacounts) / colSums(datacounts) * 1e6)
  datacounts<-drop_gene(datacounts)

  datacounts <- as.matrix(datacounts)
  plage_Param<-plageParam(datacounts,geneset,minSize=5, maxSize=1000)
  plageParam_mat <- gsva(plage_Param)
  plageParam_mat<-data.frame(plageParam_mat)

  return(list(plageParam_mat=plageParam_mat))
}

pluscode.gsva.norm.geneset4<-function(datacounts, geneset, group, wd, datasetname){

  datacounts<- t(t(datacounts) / colSums(datacounts) * 1e6)
  datacounts<-drop_gene(datacounts)

  datacounts <- as.matrix(datacounts)
  ssgsea_Param<-ssgseaParam(datacounts,geneset,minSize=5, maxSize=1000)
  ssgseaParam_mat <- gsva(ssgsea_Param)
  ssgseaParam_mat<-data.frame(ssgseaParam_mat)

  return(list(ssgseaParam_mat=ssgseaParam_mat))
}

pluscode.gsva.nopoisson.norm.geneset<-function(datacounts,geneset, group, wd, datasetname){

  datacounts<- t(t(datacounts) / colSums(datacounts) * 1e6)
  datacounts<-drop_gene(datacounts)

  datacounts <- as.matrix(datacounts)
  gsva_Param<-gsvaParam(datacounts,geneset,minSize=5, maxSize=1000, kcdf="Gaussian")
  gsva_mat <- gsva(gsva_Param)
  gsva_mat<-data.frame(gsva_mat)


  return(list(gsva_mat=gsva_mat))

}


