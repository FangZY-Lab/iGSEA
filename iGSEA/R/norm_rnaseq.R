norm.rnaseq = function(x) {
  if (max(x) < 50)
    warning('seem already norm?') # 发出警告，如果数据最大值小于50

  # 归一化和log2变换
  log2_normalized <- log2(t(t(x) / colSums(x) * 1e6) + 1)

  return(log2_normalized)
}
