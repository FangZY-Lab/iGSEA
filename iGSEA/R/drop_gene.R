drop_gene<-function(datacounts){
  gene.labels <- rownames(datacounts)
  row_sd <- apply(datacounts, 1, sd)
  drop.g.index <- which(row_sd==0)
  print(paste("drop", length(drop.g.index) ,"genes where sd = 0"))
  if(length(drop.g.index)!=0){
    datacounts<-datacounts[-drop.g.index,]
    gene.labels<-gene.labels[-drop.g.index]
  }
  return(datacounts)
}
