#指定输入文件存放路径（绝对路径）
wd="~/iCamp/Rhi/Input/"
#指定输入的文件名，共需要4个文件，分别为物种丰度表、系统发育树、样本分组信息表和环境因子表，
#如无环境因子去掉最后一行代码。
com.file="~/iCamp/Rhi/Input/Rhi_ASV(zhengshu).txt"
tree.file="~/iCamp/Rhi/Input/rhi_tree.unrooted.nwk"
treat.file="~/iCamp/Rhi/Input/group.txt"
env.file="~/iCamp/Rhi/Input/env.txt"
save.wd="~/iCamp/Rhi/OutPut/"
if(!dir.exists(save.wd)){dir.create(save.wd)}
#需要设置4个参数，分别为项目名称、随机次数、运行线程数和内存。
prefix="Rhi_1"
rand.time=100
nworker=8
memory.G=50
library(iCAMP)
library(ape)
setwd(wd)
comm=t(read.table(com.file, header = TRUE, sep = "\t", row.names = 1,
                  as.is = TRUE, stringsAsFactors = FALSE, comment.char = "",
                  check.names = FALSE))
tree=read.tree(file = tree.file)
treat=read.table(treat.file, header = TRUE, sep = "\t", row.names = 1,
                 as.is = TRUE, stringsAsFactors = FALSE, comment.char = "",
                 check.names = FALSE)

env=read.table(env.file, header = TRUE, sep = "\t", row.names = 1,
               as.is = TRUE, stringsAsFactors = FALSE, comment.char = "",
               check.names = FALSE)
#匹配物种丰度表和样本分组表，匹配不上的样本会被自动去除。
sampid.check=match.name(rn.list=list(comm=comm,treat=treat,env=env))
treat=sampid.check$treat
comm=sampid.check$comm
comm=comm[,colSums(comm)>0,drop=FALSE]
env=sampid.check$env
#匹配物种丰度表和系统发育树，匹配不上的物种会被自动去除。
spid.check=match.name(cn.list=list(comm=comm),tree.list=list(tree=tree))
clas = spid.check$clas
comm=spid.check$comm
tree=spid.check$tree
#计算系统发育距离矩阵，注意iCAMP允许用户使用已有的系统发育距离矩阵，
#也就是说不需要进行重复的计算。
#这一步会产生4个结果文件，分别为path.rda、pd.bin、pd.desc和pd.taxon.name.csv，
#这些都是整个计算得到的中间文件，对于不了解算法的朋友没什么用。
setwd(save.wd)
if(!file.exists("pd.desc")) {
  pd.big=iCAMP::pdist.big(tree = tree, wd=save.wd, nworker = nworker, memory.G = memory.G)
}else{
  pd.big=list()
  pd.big$tip.label=read.csv(paste0(save.wd,"/pd.taxon.name.csv"),row.names = 1,stringsAsFactors = FALSE)[,1]
  pd.big$pd.wd=save.wd
  pd.big$pd.file="pd.desc"
  pd.big$pd.name.file="pd.taxon.name.csv"}
#确定bin内最小物种数目
#首先计算物种间的生态位差异。
setwd(save.wd)
niche.dif=iCAMP::dniche(env = env,comm = comm,method = "niche.value",
                        nworker = nworker,out.dist=FALSE,bigmemo=TRUE,
                        nd.wd=save.wd)
#之后评估within-bin系统发育信号。
ds = 0.2
bin.size.limit = 24###########确定为24
if(!ape::is.rooted(tree))
{tree.rt = iCAMP::midpoint.root.big(tree = tree, 
                                    pd.desc = pd.big$pd.file, 
                                    pd.spname = pd.big$tip.label, 
                                    pd.wd = pd.big$pd.wd, 
                                    nworker = nworker)
tree = tree.rt$tree
}
phylobin = taxa.binphy.big(tree = tree, 
                           pd.desc = pd.big$pd.file, 
                           pd.spname = pd.big$tip.label, 
                           pd.wd = pd.big$pd.wd, 
                           ds = ds, 
                           bin.size.limit = bin.size.limit, 
                           nworker = nworker)
#之后测试within-bin系统发育信号。
sp.bin=phylobin$sp.bin[,3,drop=FALSE]
sp.ra=colMeans(comm/rowSums(comm))
abcut=3#移除丰度小于等于3的物种
commc=comm[,colSums(comm)>=abcut,drop=FALSE]
dim(commc)
spname.use=colnames(commc)
binps=iCAMP::ps.bin(sp.bin = sp.bin,sp.ra = sp.ra,spname.use = spname.use,
                    pd.desc = pd.big$pd.file, pd.spname = pd.big$tip.label, pd.wd = pd.big$pd.wd,
                    nd.list = niche.dif$nd,nd.spname = niche.dif$names,ndbig.wd = niche.dif$nd.wd,
                    cor.method = "pearson",r.cut = 0.1, p.cut = 0.05, min.spn = 5)
if (file.exists(paste0(prefix, ".PhyloSignalSummary.csv"))) {
  appendy <- TRUE
  col.namesy <- FALSE
} else {
  appendy <- FALSE
  col.namesy <- TRUE
}

write.table(data.frame(ds=ds,n.min=bin.size.limit,binps$Index),file = paste0(prefix,".PhyloSignalSummary.csv"),
            append = appendy, quote=FALSE, sep=",", row.names = FALSE,col.names = col.namesy)
if(file.exists(paste0(prefix,".PhyloSignalDetail.csv"))){appendy2=TRUE;col.namesy2=FALSE}else{appendy2=FALSE;col.namesy2=TRUE}
write.table(data.frame(ds=ds,n.min=bin.size.limit,binID=rownames(binps$detail),binps$detail),file = paste0(prefix,".PhyloSignalDetail.csv"),
            append = appendy2, quote = FALSE, sep = ",", row.names = FALSE, col.names = col.namesy2)
#############################利用FOR循环计算不同size值的RAsig##########################
# 设置bin.size.limit的不同值，结果定为24
ds = 0.2
bin.size.limits = c(12,24, 36, 48)
# 循环遍历不同的bin.size.limit
for (bin.size.limit in bin.size.limits) {
  
  # 如果树是未根的，则根植树
  if (!ape::is.rooted(tree)) {
    tree.rt = iCAMP::midpoint.root.big(tree = tree, 
                                       pd.desc = pd.big$pd.file, 
                                       pd.spname = pd.big$tip.label, 
                                       pd.wd = pd.big$pd.wd, 
                                       nworker = nworker)
    tree = tree.rt$tree
  }
  
  # 计算物种分组（Phylobin）
  phylobin = taxa.binphy.big(tree = tree, 
                             pd.desc = pd.big$pd.file, 
                             pd.spname = pd.big$tip.label, 
                             pd.wd = pd.big$pd.wd, 
                             ds = ds, 
                             bin.size.limit = bin.size.limit, 
                             nworker = nworker)
  
  # 测试within-bin系统发育信号
  sp.bin = phylobin$sp.bin[, 3, drop = FALSE]
  sp.ra = colMeans(comm / rowSums(comm))
  abcut = 3  # 移除丰度小于等于3的物种
  commc = comm[, colSums(comm) >= abcut, drop = FALSE]
  dim(commc)
  spname.use = colnames(commc)
  
  # 计算binps
  binps = iCAMP::ps.bin(sp.bin = sp.bin, sp.ra = sp.ra, spname.use = spname.use,
                        pd.desc = pd.big$pd.file, pd.spname = pd.big$tip.label, pd.wd = pd.big$pd.wd,
                        nd.list = niche.dif$nd, nd.spname = niche.dif$names, ndbig.wd = niche.dif$nd.wd,
                        cor.method = "pearson", r.cut = 0.1, p.cut = 0.05, min.spn = 5)
  
  # 根据是否已经存在文件来决定是否附加内容
  if (file.exists(paste0(prefix, bin.size.limit, ".PhyloSignalSummary.csv"))) {
    appendy <- TRUE
    col.namesy <- FALSE
  } else {
    appendy <- FALSE
    col.namesy <- TRUE
  }
  
  # 写入PhyloSignalSummary文件
  write.table(data.frame(ds = ds, n.min = bin.size.limit, binps$Index), 
              file = paste0(prefix, bin.size.limit, ".PhyloSignalSummary.csv"),
              append = appendy, quote = FALSE, sep = ",", row.names = FALSE, col.names = col.namesy)
  
  # 处理详细信号数据
  if (file.exists(paste0(prefix, bin.size.limit, ".PhyloSignalDetail.csv"))) {
    appendy2 <- TRUE
    col.namesy2 <- FALSE
  } else {
    appendy2 <- FALSE
    col.namesy2 <- TRUE
  }
  
  # 写入PhyloSignalDetail文件
  write.table(data.frame(ds = ds, n.min = bin.size.limit, binID = rownames(binps$detail), binps$detail), 
              file = paste0(prefix, bin.size.limit, ".PhyloSignalDetail.csv"),
              append = appendy2, quote = FALSE, sep = ",", row.names = FALSE, col.names = col.namesy2)
}
########################size测试for循环结束##########################################################
# 9 # iCAMP分析# 9.1 # 不去除小分类单元
# 通常使用 # 将 sig.index 设置为 Confidence，
#而不是 SES.RC (betaNRI/NTI + RCbray)
bin.size.limit =24
sig.index = "Confidence" # 参考 icamp.big 帮助文档中的其他选项。
icres = iCAMP::icamp.big(comm = comm, 
                         pd.desc = pd.big$pd.file, 
                         pd.spname = pd.big$tip.label, 
                         pd.wd = pd.big$pd.wd, 
                         rand = rand.time, 
                         tree = tree, 
                         prefix = prefix, 
                         ds = 0.2, 
                         pd.cut = NA, 
                         sp.check = TRUE, 
                         phylo.rand.scale = "within.bin", 
                         taxa.rand.scale = "across.all", 
                         phylo.metric = "bMPD", 
                         sig.index = sig.index, 
                         bin.size.limit = bin.size.limit, 
                         nworker = nworker, 
                         rtree.save = FALSE, 
                         detail.save = TRUE, 
                         qp.save = FALSE, 
                         detail.null = FALSE, 
                         ignore.zero = TRUE, 
                         output.wd = save.wd, 
                         correct.special = TRUE, 
                         unit.sum = rowSums(comm), 
                         special.method = "depend", 
                         ses.cut = 1.96, 
                         rc.cut = 0.95, 
                         conf.cut = 0.975, 
                         omit.option = "no", 
                         meta.ab = NULL)# 这个函数有很多参数，请查阅 "icamp.big" 的帮助文档以了解更多信息。
# 输出文件：# Test.iCAMP.detail.rda：以 R 数据格式保存的 "icres" 对象。
#它是一个列表对象。#第一个元素 bNRIiRCa 是每对比较（每次替代）的组装过程相对重要性的结果。
#第二个元素 "detail" 包括每个分类单元的分类信息（名为 taxabin）、
#每个分类单元中的系统发育和分类度量结果（名为 bNRIi、RCa 等）、
#每个分类单元的相对丰度（bin.weight）、
#每个社区之间每个过程的相对重要性（processes）、
#输入设置（setting）和输入社区数据矩阵（comm）。
#有关详细信息，请参阅函数 icamp.big 的帮助文档








# 10 # iCAMP bin 水平统计
icbin=iCAMP::icamp.bins(icamp.detail = icres$detail,
                        treat = treat, 
                        clas=clas,
                        silent=FALSE, 
                        boot = TRUE, 
                        rand.time = rand.time,
                        between.group = TRUE)
save(icbin,file = paste0(prefix,".iCAMP.Summary.rda")) # 仅用于归档结果。rda 文件会自动压缩，方便加载到 R 中。
write.csv(icbin$Pt,
          file = paste0(prefix,".ProcessImportance_EachGroup.csv"),
          row.names = FALSE)
write.csv(icbin$Ptk,
          file = paste0(prefix,".ProcessImportance_EachBin_EachGroup.csv"),
          row.names = FALSE)
write.csv(icbin$Ptuv,
          file = paste0(prefix,".ProcessImportance_EachTurnover.csv"),
          row.names = FALSE)
write.csv(icbin$BPtk,
          file = paste0(prefix,".BinContributeToProcess_EachGroup.csv"),
          row.names = FALSE)
write.csv(data.frame(ID=rownames(icbin$Class.Bin),icbin$Class.Bin,stringsAsFactors = FALSE),
          file = paste0(prefix,".Taxon_Bin.csv"),
          row.names = FALSE)
write.csv(icbin$Bin.TopClass,
          file = paste0(prefix,".Bin_TopTaxon.csv"),
          row.names = FALSE)
#！输出文件Test.iCAMP.Summary.rda: "icbin" 保存为 R 数据格式。有关对象中每个元素的描述，请参阅 icamp.bins 函数的帮助文档。
#Test.ProcessImportance_EachGroup.csv:各过程在样本组间的轮替中所占的相对重要性。
#Test.ProcessImportance_EachBin_EachGroup.csv:各过程在样本组中每个 bin 的轮替中所占的相对重要性。
#Test.ProcessImportance_EachTurnover.csv:各过程在社区（样本）对之间的轮替中所占的相对重要性。
#Test.BinContributeToProcess_EachGroup.csv:每个 bin 对每个过程的贡献，衡量每个 bin 对样本组中每个过程相对重要性的贡献。
#Test.Taxon_Bin.csv: 显示每个分类单元的 bin ID 和分类信息的矩阵。
#Test.Bin_TopTaxon.csv: 显示 bin 相对丰度的矩阵；每个 bin 中的 top 分类单元 ID、百分比和分类；每个系统发育水平上最丰富的名称。
# 11 # Bootstrapping 测试# 请指定处理信息表中的哪一列。
i=1
treat.use=treat[,i,drop=FALSE]
icamp.result=icres$CbMPDiCBraya
icboot=iCAMP::icamp.boot(icamp.result = icamp.result,
                         treat = treat.use,
                         rand.time = rand.time, 
                         compare = TRUE,
                         silent = FALSE,
                         between.group = TRUE,
                         ST.estimation = TRUE)
save(icboot,file=paste0(prefix,".iCAMP.Boot.",colnames(treat)[i],".rda"))
write.csv(icboot$summary,file = paste0(prefix,".iCAMP.BootSummary.",colnames(treat)[i],".csv"),row.names = FALSE)
write.csv(icboot$compare,file = paste0(prefix,".iCAMP.Compare.",colnames(treat)[i],".csv"),row.names = FALSE)
#！输出文件：Test.iCAMP.Boot.Management.rda:"icboot" 保存为 R 数据格式。有关对象中每个元素的描述，请参阅 icamp.boot 函数的帮助文档。
#Test.BootSummary.Management.csv: 汇总启动测试结果的表格。有关输出元素 "summary" 的描述，请参阅 icamp.boot 函数的帮助文档。
#Test.Compare.Management.csv: 汇总每两个组之间比较指数、效应量和显著性的表格。有关输出元素"compare" 的描述，请参阅 icamp.boot 函数的帮助文档。
df_tax<-icres$detail$taxabin$sp.bin
bin_number<-unique(df_tax$bin.id.new)
write.csv(icres$detail$taxabin$sp.bin,file = paste0(prefix,".iCamp.Bin.taxon",".csv"))
