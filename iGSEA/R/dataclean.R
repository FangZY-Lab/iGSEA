dataclean<-function(datacounts, group){
  samplenum <- length(group$group)

  datacounts=datacounts[rowSums(datacounts>1)>=floor(samplenum/2),]

  conditionsmerge <- group
  conditionsmerge$samplenum <- 1:samplenum
  grouped_rows <- split(conditionsmerge, f=conditionsmerge$group)
  group1<-print(grouped_rows[[1]]$samplenum)
  group2<-print(grouped_rows[[2]]$samplenum)
  sd1 <- apply(datacounts[,as.numeric(group1)],1,sd)
  sd2 <- apply(datacounts[,as.numeric(group2)],1,sd)
  if(length(union(which(sd1==0),which(sd2==0)))==0){

  }else{
    datacounts <- datacounts[-union(which(sd1==0),which(sd2==0)),]
  }

  return(datacounts)
}
