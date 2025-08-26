#下载的是基因表达矩阵，行为基因，列为样本，内容为基因表达量，训练集TCGA的表达格式有count值，也有FPKM，count值是原始的表达计数，就是测序片段在某个基因上比对的个数，也就是基因的原始表达量，FPKM是基于count数和基因长度进行转换的，也是常用的表达格式，可转换为TPM进行分析。验证集为GEO数据，芯片数据，表达量为信号强度，处理方式已在方法部分描述。整理后的文件已在附件提供


# 1. 使用R语言数据整理FPKM数据
library(rjson)
library(limma)

metafile="metadata.cart.2024-06-14.json" #下载的metadata文件的名称
gdcfliename="gdc_download_20240614_153234.284470" #cart文件的名称
path1="gdc_download_20240614_153234.284470\\" #cart文件名+“\\”
outfilename="TCGA-STAD_FPKM.txt" #输出表达矩阵文件的名称

json = jsonlite::fromJSON(metafile)
id = json$associated_entities[[1]][,1]
sample_id = sapply(json$associated_entities,function(x){x[,1]})
file_sample = data.frame(sample_id,file_name=json$file_name)  
count_file <- list.files(gdcfliename,pattern = '*gene_counts.tsv',recursive = TRUE)
count_file_name <- strsplit(count_file,split='/')
count_file_name <- sapply(count_file_name,function(x){x[2]})
matrix = data.frame(matrix(nrow=60660,ncol=0))
for (i in 1:length(count_file_name)){
  path = paste0(path1,count_file[i])
  data<- read.delim(path,fill = TRUE,header = FALSE,row.names = 1)
  colnames(data)<-data[2,]
  data <-data[-c(1:6),]
  data <- data[7] 
  colnames(data) <- file_sample$sample_id[which(file_sample$file_name==count_file_name[i])]
  matrix <- cbind(matrix,data)
}
sample1 = paste0(path1,count_file[1])
names=read.delim(sample1,fill = TRUE,header = FALSE,row.names = 1)
colnames(names)<-names[2,]
names <-names[-c(1:6),]
names = names[,1:2]
same=intersect(rownames(matrix),rownames(names))
matrix=matrix[same,]
names=names[same,]
matrix$symbol=names[,1]
matrix=matrix[,c(ncol(matrix),1:(ncol(matrix)-1))]
write.table(matrix,file=outfilename,row.names = F,quote = F,sep = "\t")


### 临床数据
library(dplyr)
library(data.table)
clin_data <- fread("clinical.cart.2024-06-14\\clinical.tsv",data.table = F)

use_clin <- clin_data %>% 
  dplyr::select(case_submitter_id,vital_status,days_to_death,days_to_last_follow_up) %>%
  dplyr::filter(!duplicated(case_submitter_id)) ## 去除重复

# 数据合并
sur_data <- use_clin %>% 
  dplyr::mutate(OS.time = case_when(vital_status == "Alive" ~ days_to_last_follow_up,
                                    vital_status == "Dead" ~ days_to_death)) %>%
  dplyr::mutate(OS = case_when(vital_status == "Alive" ~ 0,
                               vital_status == "Dead" ~ 1))
# 保留我们筛选的列
sur_data1 <- sur_data %>% select(case_submitter_id,OS,OS.time) %>% na.omit()
dim(sur_data)
dim(sur_data1)
write.table(sur_data1,file="TCGA_surv.txt",row.names = F,quote = F,sep = "\t")


#-2.差异分析——使用limma

library(limma)
library(edgeR)#DGElist、calcNormFactors依赖edgeR包

#BiocManager::install("edgeR")

##创建分组情况
#counts=read.table("TCGA-STAD_FPKM.txt", header=T, sep="\t", check.names=F)
counts <- read.csv("TCGA-STAD_FPKM_uniq.csv", header = TRUE, row.names = 1)#读取Counts表达矩阵

counts[1:3,1:3]

group <- factor(ifelse(substr(colnames(counts), 14, 15) == "01", "Tumor", "Normal"),
                levels = c("Normal", "Tumor"))

design <- model.matrix(~0+group)
rownames(design) = colnames(counts)
colnames(design) <- levels(group)

# ##使用edgeR中的calcNormFactors函数和limma中voom函数对矩阵进行标准化
DGElist <- DGEList(counts = counts, group = group)
## 使用cpm值对低表达量的基因进行过滤
keep_gene <- rowSums(cpm(DGElist) > 1) >= 2 ## 过滤
DGElist <- DGElist[keep_gene, , keep.lib.sizes = FALSE]

DGElist <- calcNormFactors(DGElist)

v <- voom(DGElist, design, plot = TRUE)
fit1 <- lmFit(v, design)
cont.matrix <- makeContrasts("Tumor-Normal", levels = colnames(design))#注意更改Tumor-Normal
fit2 <- contrasts.fit(fit1, cont.matrix)
fit2 <- eBayes(fit2)

DEG.limma <- topTable(fit2, coef = "Tumor-Normal", n = Inf)#注意更改Tumor-Normal
DEG.limma <- na.omit(DEG.limma)#最终差异分析结果

nrow(DEG.limma)
#save(DEG.limma, file = "DEG.limma.rda")#DEG.limma即为limma差异分析的最终数据，含有全部基因

#差异基因筛选，自定义log2FC和P.Val:筛选显著性差异的基因
res_limma <- as.data.frame(DEG.limma) %>%
  arrange(adj.P.Val) %>%
  dplyr::filter(abs(logFC) > 1, P.Value < 0.05) #可以自己修改阈值
nrow(res_limma)#差异显著基因的数量
head(res_limma)#查看结果

#保存csv自定义差异显著的基因
write.csv(res_limma, file = "..\\..\\01. limma\\DEG_2\\sig_limma.csv", row.names = TRUE)
write.csv(DEG.limma, file = "..\\..\\01. limma\\diff_limma.csv", row.names = TRUE)
#-------------------------------------------------------------------------------

### 4. gene_pick
geneFile="sample.txt"      

expFile="expr.txt"
rt=read.table(expFile, header=T, sep="\t", check.names=F)
rt=as.matrix(rt)
rownames(rt)=rt[,1]
exp=rt[,2:ncol(rt)]
dimnames=list(rownames(exp),colnames(exp))
data=matrix(as.numeric(as.matrix(exp)),nrow=nrow(exp),dimnames=dimnames)
data=avereps(data)
data=data[rowMeans(data)>0,]


gene=read.table(geneFile, header=F, check.names=F, sep="\t")
sameGene=intersect(as.vector(gene[,1]), rownames(data))
geneExp=data[sameGene,]


out=rbind(ID=colnames(geneExp),geneExp)
write.table(out,file="TCGA_STAD_TME.txt",sep="\t",quote=F,col.names=F)

library(limma)           
pairFile="TCGA_cor1584_expr.txt"   
cliFile="Training_surv.txt"           
  


rt=read.table(pairFile, header=T, sep="\t", check.names=F)
rt=as.matrix(rt)
rownames(rt)=rt[,1]
exp=rt[,2:ncol(rt)]
dimnames=list(rownames(exp), colnames(exp))
data=matrix(as.numeric(as.matrix(exp)), nrow=nrow(exp), dimnames=dimnames)
data=avereps(data)


group=sapply(strsplit(colnames(data),"\\-"),"[",4)
group=sapply(strsplit(group,""),"[",1)
group=gsub("2","1",group)
data=data[,group==0]
colnames(data)=gsub("(.*?)\\-(.*?)\\-(.*?)\\-(.*?)\\-.*", "\\1\\-\\2\\-\\3", colnames(data))
data=t(data)
data=avereps(data)


cli=read.table(cliFile,sep="\t",check.names=F,header=T,row.names=1)     #??ȡ?ٴ??ļ?


sameSample=intersect(row.names(data),row.names(cli))
data=data[sameSample,]
cli=cli[sameSample,]
out=cbind(cli,data)
out=cbind(id=row.names(out),out)
write.table(out,file="TCGA_pairTime.txt",sep="\t",row.names=F,quote=F)




#5.  相关性计算
library(limma)
corFilter=0.3
pvalueFilter=0.001


rt = read.table("TCGA_m6A_12_expr.txt", header=T, sep="\t", check.names=F)
rt=as.matrix(rt)
rownames(rt)=rt[,1]
exp=rt[,2:ncol(rt)]
dimnames=list(rownames(exp),colnames(exp))
data=matrix(as.numeric(as.matrix(exp)),nrow=nrow(exp),dimnames=dimnames)
data=avereps(data)
#data=data[rowMeans(data)>0.5,]


group=sapply(strsplit(colnames(data),"\\-"),"[",4)
group=sapply(strsplit(group,""), "[", 1)
group=gsub("2","1",group)
lncRNA=data[,group==0]
dim(lncRNA)

rt = read.table("TCGA_mp_2972_expr.txt", header=T, sep="\t", check.names=F)
rt=as.matrix(rt)
rownames(rt)=rt[,1]
exp=rt[,2:ncol(rt)]
dimnames=list(rownames(exp),colnames(exp))
immuneGene=matrix(as.numeric(as.matrix(exp)),nrow=nrow(exp),dimnames=dimnames)
immuneGene=avereps(immuneGene)
#immuneGene=immuneGene[rowMeans(immuneGene)>0.5,]

group=sapply(strsplit(colnames(immuneGene),"\\-"),"[",4)
group=sapply(strsplit(group,""),"[",1)
group=gsub("2","1",group)
immuneGene=immuneGene[,group==0]
dim(immuneGene)

outTab=data.frame()
for(i in row.names(lncRNA)){
  if(sd(lncRNA[i,])>0.5){
    for(j in row.names(immuneGene)){
      x=as.numeric(lncRNA[i,])
      y=as.numeric(immuneGene[j,])
      corT=cor.test(x,y)
      cor=corT$estimate
      pvalue=corT$p.value
      if((cor>corFilter) & (pvalue<pvalueFilter)){
        outTab=rbind(outTab,cbind(immuneGene=j,lncRNA=i,cor,pvalue,Regulation="postive"))
      }
      if((cor< -corFilter) & (pvalue<pvalueFilter)){
        outTab=rbind(outTab,cbind(immuneGene=j,lncRNA=i,cor,pvalue,Regulation="negative"))
      }
    }
  }
}

write.table(file="corResult_0.3.txt",outTab,sep="\t",quote=F,row.names=F)

# 6. uniCox
library(survival)    
pFilter=0.05

rt=read.table("TCGA_pairTime.txt", header=T, sep="\t", check.names=F, row.names=1)  
#rt$OS.time=rt$OS.time/365    

outTab=data.frame()
sigGenes=c("OS.time","OS")
for(gene in colnames(rt[,3:ncol(rt)])){
  cox=coxph(Surv(OS.time, OS) ~ rt[,gene], data = rt)
  coxSummary = summary(cox)
  coxP=coxSummary$coefficients[,"Pr(>|z|)"]
  
  if(coxP<pFilter){
    sigGenes=c(sigGenes,gene)
    outTab=rbind(outTab,
                 cbind(gene=gene,
                       HR=coxSummary$conf.int[,"exp(coef)"],
                       HR.95L=coxSummary$conf.int[,"lower .95"],
                       HR.95H=coxSummary$conf.int[,"upper .95"],
                       pvalue=coxP) )
  }
}

write.table(outTab,file="uniCox.txt",sep="\t",row.names=F,quote=F)
surSigExp=rt[,sigGenes]
surSigExp=cbind(id=row.names(surSigExp),surSigExp)
write.table(surSigExp,file="uniSigExp.xls",sep="\t",row.names=F,quote=F)

bioForest=function(coxFile=null, forestFile=null){
  #??ȡ?????ļ?
  rt <- read.table(coxFile,header=T,sep="\t",check.names=F,row.names=1)
  gene <- rownames(rt)
  hr <- sprintf("%.3f",rt$"HR")
  hrLow  <- sprintf("%.3f",rt$"HR.95L")
  hrLow[hrLow<0.001]=0.001
  hrHigh <- sprintf("%.3f",rt$"HR.95H")
  Hazard.ratio <- paste0(hr,"(",hrLow,"-",hrHigh,")")
  pVal <- ifelse(rt$pvalue<0.001, "<0.001", sprintf("%.3f", rt$pvalue))
  

  height=(nrow(rt)/15)+12
  pdf(file=forestFile, width=8, height=height)
  n <- nrow(rt)
  nRow <- n+1
  ylim <- c(1,nRow)
  layout(matrix(c(1,2),nc=2),width=c(3,2.5))
  

  xlim = c(0,3)
  par(mar=c(4,2.5,2,1))
  plot(1,xlim=xlim,ylim=ylim,type="n",axes=F,xlab="",ylab="")
  text.cex=0.8
  text(0,n:1,gene,adj=0,cex=text.cex)
  text(1.5-0.5*0.2,n:1,pVal,adj=1,cex=text.cex);text(1.5-0.5*0.2,n+1,'pvalue',cex=text.cex,adj=1)
  text(3,n:1,Hazard.ratio,adj=1,cex=text.cex);text(3,n+1,'Hazard ratio',cex=text.cex,adj=1,)
  

  par(mar=c(4,1,2,1),mgp=c(2,0.5,0))
  LOGindex=2 
  hrLow = log(as.numeric(hrLow),LOGindex)
  hrHigh = log(as.numeric(hrHigh),LOGindex)
  hr = log(as.numeric(hr),LOGindex)
  xlim = c(floor(min(hrLow,hrHigh)),ceiling(max(hrLow,hrHigh)))
  plot(1,xlim=xlim,ylim=ylim,type="n",axes=F,ylab="",xaxs="i",xlab="Hazard ratio")
  arrows(as.numeric(hrLow),n:1,as.numeric(hrHigh),n:1,angle=90,code=3,length=0.05,col="black",lwd=2.5)
  abline(v=log(1,LOGindex),col="black",lty=2,lwd=2)
  boxcolor = ifelse(as.numeric(hr) > log(1,LOGindex), "IndianRed1", "CornflowerBlue")
  points(as.numeric(hr), n:1, pch = 15, col = boxcolor, cex=1.3)
  a1 = axis(1,labels=F,tick=F)
  axis(1,a1,LOGindex^a1)
  dev.off()
}

bioForest(coxFile="uniCox.txt", forestFile="uniCox_forest.pdf")

###7.  整合机器学习开发与验证胃癌互串相关基因签名

work.path <- "."; setwd(work.path) 

# ????????·??
code.path <- file.path(work.path, "Codes") # ???Žű?
data.path <- file.path(work.path, "InputData") # ???????????ݣ????û??޸ģ?
res.path <- file.path(work.path, "Results") # ????????????
fig.path <- file.path(work.path, "Figures") # ????????ͼƬ

# ?粻??????Щ·???򴴽?·??
if (!dir.exists(data.path)) dir.create(data.path)
if (!dir.exists(res.path)) dir.create(res.path)
if (!dir.exists(fig.path)) dir.create(fig.path)
if (!dir.exists(code.path)) dir.create(code.path)

# BiocManager::install("mixOmics")
# BiocManager::install("survcomp")
# devtools::install_github("binderh/CoxBoost")
# install.packages("randomForestSRC")
# install.packages("snowfall")

# ??????Ҫʹ?õ?R??
library(openxlsx)
library(seqinr)
library(plyr)
library(survival)
library(randomForestSRC)
library(glmnet)
library(plsRcox)
library(superpc)
library(gbm)
library(mixOmics)
library(survcomp)
library(CoxBoost)
library(survivalsvm)
library(BART)
library(snowfall)
library(ComplexHeatmap)
library(RColorBrewer)

# ????ģ??ѵ  ?Լ?ģ???    Ľű?
source(file.path(code.path, "ML.R"))


FinalModel <- c("panML", "multiCox")[2]

## Training Cohort ---------------------------------------------------------
# ѵ  ????????????Ϊ???򣨸???Ȥ?Ļ??򼯣?????Ϊ?????ı??????󣨻??????????Լ???????ͬ???ͣ???????????һ???????ԣ????⽨ģ???̱??   
Train_expr <- read.table(file.path(data.path, "Training_expr.txt"), header = T, sep = "\t", row.names = 1,check.names = F,stringsAsFactors = F)

# ѵ  ??????????????Ϊ????????Ϊ??????Ϣ?????ݿ?????ȷ??????ʱ????????0??
Train_surv <- read.table(file.path(data.path, "Training_surv.txt"), header = T, sep = "\t", row.names = 1,check.names = F,stringsAsFactors = F)
comsam <- intersect(rownames(Train_surv), colnames(Train_expr))
Train_expr <- Train_expr[,comsam]; Train_surv <- Train_surv[comsam,,drop = F]

## Validation Cohort -------------------------------------------------------
# ???Լ???????????Ϊ???򣨸???Ȥ?Ļ??򼯣?????Ϊ?????ı??????󣨻???????ѵ  ????????ͬ???ͣ?
Test_expr <- read.table(file.path(data.path, "Test_final_GEO4.txt"), header = T, sep = "\t", row.names = 1,check.names = F,stringsAsFactors = F)

# ???Լ?????????????Ϊ????????Ϊ??????Ϣ?????ݿ?????ȷ??????ʱ????????0??
Test_surv <- read.table(file.path(data.path, "Testing_surv.txt"), header = T, sep = "\t", row.names = 1,check.names = F,stringsAsFactors = F)
comsam <- intersect(rownames(Test_surv), colnames(Test_expr))
Test_expr <- Test_expr[,comsam]; Test_surv <- Test_surv[comsam,,drop = F]

# ??ȡ??ͬ????
comgene <- intersect(rownames(Train_expr),rownames(Test_expr))
Train_expr <- t(Train_expr[comgene,]) # ????ģ?͵ı???????Ϊ????????Ϊ????
Test_expr <- t(Test_expr[comgene,]) # ????ģ?͵ı???????Ϊ????????Ϊ????

# ?????ж????ݷֱ????б?׼????????????????centerFlags??scaleFlags??
## data: ??Ҫ?????????ݣ???Ϊ????????Ϊ?????? 
## cohort?????????????У?Ϊ??  ????????ֵʱĬ??ȫ????????  ??ͬһ????
## centerFlag/scaleFlags???Ƿ񽫻?????ֵ/??׼????׼??Ϊ1??
##        Ĭ?ϲ???ΪNULL????ʾ?????б?׼????
##        ΪT/Fʱ????ʾ?????ж??ж?????/?????б?׼??
##        ??????T/F???ɵ???  ʱ????˳???Զ??н??д??   ??  ????Ӧ????????һ??
##        ??centerFlags = c(F, F, F, T, T)????ʾ?Ե?4??5?????н??б?׼??????ʱflag˳??Ӧ????????˳??һ??
##        ??centerFlags = c("A" = F, "C" = T, "B" = F)????ʾ?Զ???C???б?׼??????ʱ??Ҫ??flag˳????dataһ??
Train_set = scaleData(data = Train_expr, centerFlags = T, scaleFlags = T) 
names(x = split(as.data.frame(Test_expr), f = Test_surv$Cohort)) # ע?????Լ???׼??˳??????һ??
Test_set = scaleData(data = Test_expr, cohort = Test_surv$Cohort, centerFlags = T, scaleFlags = T)
# summary(apply(Train_set, 2, var))
# summary(apply(Test_set, 2, var))
# lapply(split(as.data.frame(Test_set), Test_surv$Cohort), function(x) summary(apply(x, 2, var))) # ????scale????

# Model training and validation -------------------------------------------

## method list --------------------------------------------------------
# ?˴???¼??Ҫ???е?ģ?ͣ???ʽΪ???㷨1????[?㷨????]+?㷨2????[?㷨????]
# Ŀǰ????StepCox??RunEnet֧???????㷨????
methods <- read.xlsx(file.path(code.path, "41467_2022_28421_MOESM4_ESM.xlsx"), startRow = 2)$Model
methods <- gsub("-| ", "", methods)

## Train the model --------------------------------------------------------
min.selected.var <- 5 # ɸѡ??  ??Ŀ????С??ֵ
timeVar = "OS.time"; statusVar = "OS" # ??????Ҫ???ǵĽ????¼?????????????Train_surv?Լ?Test_surv??

## Pre-training 
Variable = colnames(Train_expr)
preTrain.method =  strsplit(methods, "\\+")
preTrain.method = lapply(preTrain.method, function(x) rev(x)[-1])
preTrain.method = unique(unlist(preTrain.method))
preTrain.method

set.seed(seed = 123) # ???ý?ģ???ӣ?ʹ?ý??????ظ?
preTrain.var <- list()
for (method in preTrain.method){
  preTrain.var[[method]] = RunML(method = method, # ????ѧϰ????
                                 Train_expr = Train_set, # ѵ  ????Ǳ??Ԥ????ֵ?ı?  
                                 Train_surv = Train_surv, # ѵ  ??????????
                                 mode = "Variable",       # ????ģʽ??Variable(ɸѡ??  )??Model(??ȡģ??)
                                 classVar = classVar) # ????ѵ  ????????  ????????????Train_surv??
}
preTrain.var[["simple"]] <- colnames(Train_expr)

model <- list() # ??ʼ??ģ?ͽ????б?
set.seed(seed = 123) # ???ý?ģ???ӣ?ʹ?ý??????ظ?
for (method in methods){ # ѭ??ÿһ?ַ???????
  # method <- "CoxBoost+plsRcox" # [????]?????????   ????ֱ????ͷ???У??ɸ?method??ֵΪ??ǰ???????㷨  debug
  cat(match(method, methods), ":", method, "\n") # ??????ǰ????
  method_name = method # ?????㷨????
  method <- strsplit(method, "\\+")[[1]] # ???????㷨????
  
  if (length(method) == 1) method <- c("simple", method)
  
  selected.var = preTrain.var[[method[1]]]
  # ????ɸѡ???ı?  С????ֵ???????㷨?????????壬?ÿգ???????????RSFɸѡ??  ????????????ML?ű??г??Ե??Σ?
  if (length(selected.var) <= min.selected.var) {
    model[[method_name]] <- NULL
  } else {
    model[[method_name]] <- RunML(method = method[2], # ???ڹ???????ģ?͵Ļ???ѧϰ????
                                  Train_expr = Train_expr[, selected.var], # ѵ  ????Ǳ??Ԥ????ֵ?ı?  
                                  Train_surv = Train_surv, # ѵ  ??????????
                                  mode = "Model",       # ????ģʽ??Variable(ɸѡ??  )??Model(??ȡģ??)
                                  classVar = classVar)  # ????ѵ  ????????  ????????????Train_surv??
  }
  
  # ????????ɸѡ???ı?  С????ֵ???????㷨????Ҳ?????壬?ÿ?
  if(length(ExtractVar(model[[method_name]])) <= min.selected.var) {
    model[[method_name]] <- NULL
  }
}
saveRDS(model, file.path(res.path, "model.rds")) # ????????ģ??????

# ??Ҫ??????ģ??Ϊ????  coxʱ????ģ?ͽ??и???
if (FinalModel == "multiCox"){
  coxmodel <- lapply(model, function(fit){ # ???ݸ??㷨???ջ??õı?  ??????????  coxģ?ͣ??Ӷ???cox?ع?ϵ???????????????㵥???????յ÷?
    tmp <- coxph(formula = Surv(Train_surv[[timeVar]], Train_surv[[statusVar]]) ~ .,
                 data = as.data.frame(Train_set[, ExtractVar(fit)]))
    tmp$subFeature <- ExtractVar(fit) # 2.1?汾???£???ȡ??Bģ???  ɽ?ά?????µ????ձ?  
    return(tmp)
  })
}
saveRDS(coxmodel, file.path(res.path, "coxmodel.rds")) # ?????????Զ???  cox??????ɸѡ??  ??ģ??

## Evaluate the model -----------------------------------------------------

# ??ȡ?ѱ?????ģ???б   ????????Ҫ??????
model <- readRDS(file.path(res.path, "model.rds")) # ??ϣ??ʹ?ø???ģ?͵????????Ϻ????????÷֣??????д???
# model <- readRDS(file.path(res.path, "coxmodel.rds")) # ??ϣ??ʹ?ö???  coxģ?ͼ????÷֣??????д???

methodsValid <- names(model) # ȡ????Ч??ģ?ͣ???  ??ĿС????ֵ??ģ????Ϊ??Ч??

# ???ݸ???????  ?????????????  ?
RS_list <- list()
for (method in methodsValid){
  RS_list[[method]] <- CalRiskScore(fit = model[[method]], 
                                    new_data = rbind.data.frame(Train_set,Test_set), # 4.0????
                                    type = "lp") # ͬԭ?ģ?ʹ??linear Predictor?????÷?

}
RS_mat <- as.data.frame(t(do.call(rbind, RS_list)))
write.table(RS_mat, file.path(res.path, "RS_mat.txt"),sep = "\t", row.names = T, col.names = NA, quote = F) # ?????????  ??ļ?

# ??ȡ??ɸѡ?ı?  ???б???ʽ??
fea_list <- list()
for (method in methodsValid) {
  fea_list[[method]] <- ExtractVar(model[[method]]) # 2.1?汾???£???ȡ??Bģ???  ɽ?ά?????µ????ձ?  
}

# ??ȡ??ɸѡ?ı?  ?????ݿ???ʽ??
fea_df <- lapply(model, function(fit){ data.frame(ExtractVar(fit)) }) # 2.1?汾???£???ȡ??Bģ???  ɽ?ά?????µ????ձ?  
fea_df <- do.call(rbind, fea_df)
fea_df$algorithm <- gsub("(.+)\\.(.+$)", "\\1", rownames(fea_df))
colnames(fea_df)[1] <- "features"  # ???ݿ???  ?У??????㷨?Լ??㷨??ɸѡ???ı?  
write.table(fea_df, file.path(res.path, "fea_df.txt"),sep = "\t", row.names = F, col.names = T, quote = F)

# ?Ը?ģ?ͼ???C-index
Cindexlist <- list()
for (method in methodsValid){
  Cindexlist[[method]] <- RunEval(fit = model[[method]], # Ԥ??ģ??
                                  Test_expr = Test_set, # ???Լ?Ԥ????  ??Ӧ??????ѵ  ???????еı?  ???????ᱨ??
                                  Test_surv = Test_surv, # ѵ  ?????????ݣ?Ӧ??????ѵ  ???????еı?  ???????ᱨ??
                                  Train_expr = Train_set, # ????Ҫͬʱ?  ?ѵ  ??????????ѵ  ???????ף???????NULL
                                  Train_surv = Train_surv, # ????Ҫͬʱ?  ?ѵ  ??????????ѵ  ?????????ݣ???????NULL
                                  Train_name = "TCGA", # ????Ҫͬʱ?  ?ѵ  ?????ɸ???ѵ  ???ı?ǩ?????򰴡?Training??????
                                  #Train_expr = NULL,
                                  #Train_surv = NULL, 
                                  cohortVar = "Cohort", # ??Ҫ??????ָ?????еı?  ?????б?????????ָ??[Ĭ??Ϊ??Cohort??]???????ᱨ??
                                  timeVar = timeVar, # ?????    ?????ʱ?䣬??????????Test_surv?У???????OS.time
                                  statusVar = statusVar) # ?????    ?????״̬????????????Test_surv?У???????OS
}
Cindex_mat <- do.call(rbind, Cindexlist)
write.table(Cindex_mat, file.path(res.path, "cindex_mat.txt"),sep = "\t", row.names = T, col.names = T, quote = F)

# Plot --------------------------------------------------------------------

Cindex_mat <- read.table(file.path(res.path, "cindex_mat.txt"),sep = "\t", row.names = 1, header = T,check.names = F,stringsAsFactors = F)
avg_Cindex <- sort(apply(Cindex_mat, 1, mean), decreasing = T) # ????ÿ???㷨?????ж?????ƽ??C-index????????????
Cindex_mat <- Cindex_mat[names(avg_Cindex), ] # ??C-index????????
avg_Cindex <- as.numeric(format(avg_Cindex, digits = 3, nsmall = 3)) # ??????λС??
fea_sel <- fea_list[[rownames(Cindex_mat)[1]]] # ????ģ?ͣ??????Լ?[????ѵ  ??+???Լ?]Cָ????ֵ????????ɸѡ??????

CohortCol <- brewer.pal(n = ncol(Cindex_mat), name = "Paired") # ???û?ͼʱ?Ķ?????ɫ
names(CohortCol) <- colnames(Cindex_mat)

# ???ü??׻?ͼ????
cellwidth = 1; cellheight = 0.5
hm <- SimpleHeatmap(Cindex_mat = Cindex_mat, # ??????
                    avg_Cindex = avg_Cindex, # ??????״ͼ
                    CohortCol = CohortCol, # ?б?ǩ??ɫ
                    barCol = "steelblue", # ?Ҳ???״ͼ??ɫ
                    col = c("#1CB8B2", "#FFFFFF", "#EEB849"), # ??ͼ??ɫ
                    cellwidth = cellwidth, cellheight = cellheight, # ??ͼÿ??ɫ???ĳߴ?
                    cluster_columns = F, cluster_rows = F) # ?Ƿ??????н??о???

pdf(file.path(fig.path, "heatmap of cindex.pdf"), width = cellwidth * ncol(Cindex_mat) + 6, height = cellheight * nrow(Cindex_mat) * 0.45)
draw(hm, heatmap_legend_side = "right", annotation_legend_side = "right") # ??ͼע?;??????Ҳ?
invisible(dev.off())


library(survival)
library(survminer)

bioSurvival=function(inputFile=null, outFile=null){
  #??ȡ?????ļ?
  rt=read.table(inputFile, header=T, sep="\t", check.names=F)
  #rt$OS.time=rt$OS.time/12
  #?Ƚϸߵͷ????????????죬?õ???????pֵ
  diff=survdiff(Surv(OS.time, OS) ~Risk,data = rt)
  pValue=1-pchisq(diff$chisq,df=1)
  pValue=signif(pValue,4)
  pValue=format(pValue, scientific = TRUE)
  fit <- survfit(Surv(OS.time, OS) ~ Risk, data = rt)
  
  #????????????
  surPlot=ggsurvplot(fit, 
                     data=rt,
                     conf.int=TRUE,
                     pval=paste0("p=",pValue),
                     pval.size=5,
                     legend.title="Risk",
                     legend.labs=c("High risk", "Low risk"),
                     xlab="Time(years)",
                     break.time.by = 2,
                     #palette=c("#e41a1c","#2b8cbe"),
                     palette=c("#C45214","#2F6DAA"),
                     risk.table=F,
                     risk.table.title="",
                     risk.table.height=.25)
  pdf(file=outFile,onefile = FALSE,width = 5,height =4.5)
  print(surPlot)
  dev.off()
}

#???ú?????????????????
bioSurvival(inputFile="TCGA_riskScore.txt", outFile="TCGA.survival2.pdf")
bioSurvival(inputFile="GSE62254_riskScore.txt", outFile="GSE62254.survival.pdf")
bioSurvival(inputFile="GSE15459_riskScore.txt", outFile="GSE15459.survival2.pdf")

#### ROC
library(survivalROC)       #???ð?

rt=read.table("GSE15459_riskScore.txt", header=T, sep="\t", check.names=F, row.names=1)    #??ȡcox?ع??????ļ?

#ROC???߻???
predictTime=1       #1????ROC????
roc=survivalROC(Stime=rt$OS.time, status=rt$OS, marker=rt$riskScore, predict.time =predictTime, method="KM")
pdf(file="ROC.pdf", width=5.5, height=5.5)
plot(roc$FP, roc$TP, type="l", xlim=c(0,1), ylim=c(0,1),col="black", 
     xlab="False positive rate", ylab="True positive rate",
     lwd = 2, cex.main=1.2, cex.lab=1.2, cex.axis=1.2, font=1.2)
polygon(x=c(0,roc$FP,1,0),y=c(0,roc$TP,1,0),col="#24B35D",border=NA)
text(0.85, 0.1, paste0("AUC=",sprintf("%.3f",roc$AUC)), cex=1.2)
segments(0,0,1,1,lty=2)
dev.off()

#??ȡ????cutoff
predictTime=1       #1????ROC????
roc=survivalROC(Stime=rt$futime, status=rt$fustat, marker=rt$riskScore, predict.time =predictTime, method="KM")
sum=roc$TP-roc$FP
cutOp=roc$cut.values[which.max(sum)]
cutTP=roc$TP[which.max(sum)]
cutFP=roc$FP[which.max(sum)]
pdf(file="ROC.cutoff.pdf",width=5.5,height=5.5)
plot(roc$FP, roc$TP, type="l", xlim=c(0,1), ylim=c(0,1),col="black", 
     xlab="False positive rate", ylab="True positive rate",
     lwd = 2, cex.main=1.2, cex.lab=1.2, cex.axis=1.2, font=1.2)
polygon(x=c(0,roc$FP,1,0),y=c(0,roc$TP,1,0),col="#24B35D",border=NA)
segments(0,0,1,1,lty=2)
points(cutFP,cutTP, pch=20, col="red",cex=1.5)
text(cutFP+0.15,cutTP-0.05,paste0("Cutoff:",sprintf("%0.3f",cutOp)))
text(0.85, 0.1, paste0("AUC=",sprintf("%.3f",roc$AUC)), cex=1.2)
dev.off()

#?????????ļ?
risk=as.vector(ifelse(rt$riskScore>cutOp,"high","low"))
outTab=cbind(rt, risk)
write.table(cbind(id=rownames(outTab),outTab),file="risk.txt",sep="\t",quote=F,row.names=F)



### ROC_final
rt=read.table("GSE62254_riskScore.txt", header=T, sep="\t", check.names=F, row.names=1)    #??ȡcox?ع??????ļ?
rt$OS.time=rt$OS.time/12
######????ʱ????ROC????######
#rocCol=c("red", "green", "blue")
rocCol=c('#BD3C29','#0172B6',"orange")
aucText=c()
pdf(file="GSE62254_ROC3.pdf",width=5,height=5)
#????1????ROC????
predictTime=3
par(oma=c(0.5,1,0,1),font.lab=1.5,font.axis=1.5)
roc=survivalROC(Stime=rt$OS.time, status=rt$OS, marker=rt$riskScore, predict.time=predictTime, method="KM")
plot(roc$FP, roc$TP, type="l", xlim=c(0,1), ylim=c(0,1),col=rocCol[1], 
     xlab="False positive rate", ylab="True positive rate",
     lwd = 2, cex.main=1.3, cex.lab=1.2, cex.axis=1.2, font=1.2)
aucText=c(aucText,paste0("3 year"," (AUC=",sprintf("%.3f",roc$AUC),")"))
abline(0,1)
#????2????ROC????
predictTime=5
roc=survivalROC(Stime=rt$OS.time, status=rt$OS, marker=rt$riskScore, predict.time =predictTime, method="KM")
lines(roc$FP, roc$TP, type="l", xlim=c(0,1), ylim=c(0,1),col=rocCol[2],lwd = 2)
aucText=c(aucText,paste0("5 year"," (AUC=",sprintf("%.3f",roc$AUC),")"))
#????3????ROC????
predictTime=8
roc=survivalROC(Stime=rt$OS.time, status=rt$OS, marker=rt$riskScore, predict.time =predictTime, method="KM")
lines(roc$FP, roc$TP, type="l", xlim=c(0,1), ylim=c(0,1),col=rocCol[3],lwd = 2)
aucText=c(aucText,paste0("8 year"," (AUC=",sprintf("%.3f",roc$AUC),")"))
#????ͼ??
legend("bottomright", aucText,lwd=2,bty="n",col=rocCol)
dev.off()


library(rms)

pbc=read.table("TCGA_input_final.txt",sep="\t",header=T,row.names=1,check.names=F)
dd <- datadist(pbc)
head(pbc)
options(datadist="dd")
options(na.action="na.delete")
summary(pbc$OS.time)
coxpbc <- cph(formula = Surv(OS.time,OS) ~  riskScore ,data=pbc,x=T,y=T,surv = T,na.action=na.delete)
print(coxpbc)

### C-index
library(survcomp)
#BiocManager::install("survcomp")
cindex = concordance.index(predict(coxpbc), surv.time = pbc$OS.time, surv.event = pbc$OS, method = "noether")
coxpbc1 <- cph(formula = Surv(OS.time,OS) ~  riskScore ,data=pbc,x=T,y=T,surv = T,na.action=na.delete)
cindex1 = concordance.index(predict(coxpbc1), surv.time = pbc$OS.time, surv.event = pbc$OS, method = "noether")
cindex1$c.index
cindex1$lower
cindex1$upper

## 6. 风险评分特征的预后价值
library(survival)
############????ɭ??ͼ????############
bioForest=function(coxFile=null, forestFile=null, forestCol=null){
  #??ȡ?????ļ?
  rt <- read.table(coxFile,header=T,sep="\t",row.names=1,check.names=F)
  gene <- rownames(rt)
  hr <- sprintf("%.3f",rt$"HR")
  hrLow  <- sprintf("%.3f",rt$"HR.95L")
  hrLow[hrLow<0.001]=0.001
  hrHigh <- sprintf("%.3f",rt$"HR.95H")
  Hazard.ratio <- paste0(hr,"(",hrLow,"-",hrHigh,")")
  pVal <- ifelse(rt$pvalue<0.001, "<0.001", sprintf("%.3f", rt$pvalue))
  
  #????ͼ??
  pdf(file=forestFile, width=9, height=4)
  n <- nrow(rt)
  nRow <- n+1
  ylim <- c(1,nRow)
  layout(matrix(c(1,2),nc=2),width=c(3,2.5))
  
  #????ɭ??ͼ???ߵ??ٴ???Ϣ
  xlim = c(0,3)
  par(mar=c(4,2.5,2,1))
  plot(1,xlim=xlim,ylim=ylim,type="n",axes=F,xlab="",ylab="")
  text.cex=0.8
  text(0,n:1,gene,adj=0,cex=text.cex)
  text(1.5-0.5*0.2,n:1,pVal,adj=1,cex=text.cex);text(1.5-0.5*0.2,n+1,'pvalue',cex=text.cex,adj=1)
  text(3,n:1,Hazard.ratio,adj=1,cex=text.cex);text(3,n+1,'Hazard ratio',cex=text.cex,adj=1,)
  
  #????ɭ??ͼ
  par(mar=c(4,1,2,1),mgp=c(2,0.5,0))
  LOGindex=2 
  hrLow = log(as.numeric(hrLow),LOGindex)
  hrHigh = log(as.numeric(hrHigh),LOGindex)
  hr = log(as.numeric(hr),LOGindex)
  xlim = c(floor(min(hrLow,hrHigh)),ceiling(max(hrLow,hrHigh)))
  plot(1,xlim=xlim,ylim=ylim,type="n",axes=F,ylab="",xaxs="i",xlab="Hazard ratio")
  arrows(as.numeric(hrLow),n:1,as.numeric(hrHigh),n:1,angle=90,code=3,length=0.05,col="darkblue",lwd=2.5)
  abline(v=log(1,LOGindex),col="black",lty=2,lwd=2)
  boxcolor = ifelse(as.numeric(hr) > log(1,LOGindex), forestCol, forestCol)
  points(as.numeric(hr), n:1, pch = 15, col = boxcolor, cex=2)
  a1 = axis(1,labels=F,tick=F)
  axis(1,a1,LOGindex^a1)
  dev.off()
}
############????ɭ??ͼ????############

#??????  Ԥ??????????
indep=function(riskFile=null,cliFile=null,uniOutFile=null,multiOutFile=null,uniForest=null,multiForest=null){
  risk=read.table(riskFile, header=T, sep="\t", check.names=F, row.names=1)    #??ȡ?????ļ?
  cli=read.table(cliFile, header=T, sep="\t", check.names=F, row.names=1)      #??ȡ?ٴ??ļ?
  
  #???ݺϲ?
  sameSample=intersect(row.names(cli),row.names(risk))
  risk=risk[sameSample,]
  cli=cli[sameSample,]
  rt=cbind(OS.time=risk[,1], OS=risk[,2], cli, riskScore=risk[,(ncol(risk)-1)])
  
  #?????ض?  Ԥ??????
  uniTab=data.frame()
  for(i in colnames(rt[,3:ncol(rt)])){
    cox <- coxph(Surv(OS.time, OS) ~ rt[,i], data = rt)
    coxSummary = summary(cox)
    uniTab=rbind(uniTab,
                 cbind(id=i,
                       HR=coxSummary$conf.int[,"exp(coef)"],
                       HR.95L=coxSummary$conf.int[,"lower .95"],
                       HR.95H=coxSummary$conf.int[,"upper .95"],
                       pvalue=coxSummary$coefficients[,"Pr(>|z|)"])
    )
  }
  write.table(uniTab,file=uniOutFile,sep="\t",row.names=F,quote=F)
  bioForest(coxFile=uniOutFile, forestFile=uniForest, forestCol="CornflowerBlue")
  #?????ض?  Ԥ??????
  uniTab=uniTab[as.numeric(uniTab[,"pvalue"])<0.05,]
  rt1=rt[,c("OS.time", "OS", as.vector(uniTab[,"id"]))]
  multiCox=coxph(Surv(OS.time, OS) ~ ., data = rt1)
  multiCoxSum=summary(multiCox)
  multiTab=data.frame()
  multiTab=cbind(
    HR=multiCoxSum$conf.int[,"exp(coef)"],
    HR.95L=multiCoxSum$conf.int[,"lower .95"],
    HR.95H=multiCoxSum$conf.int[,"upper .95"],
    pvalue=multiCoxSum$coefficients[,"Pr(>|z|)"])
  multiTab=cbind(id=row.names(multiTab),multiTab)
  write.table(multiTab,file=multiOutFile,sep="\t",row.names=F,quote=F)
  bioForest(coxFile=multiOutFile, forestFile=multiForest, forestCol="IndianRed1")
}

#???ú????????ж?  Ԥ??????
indep(riskFile="TCGA_riskScore.txt",
      cliFile="input.txt",
      uniOutFile="uniCox.txt",
      multiOutFile="multiCox.txt",
      uniForest="uniForest.pdf",
      multiForest="multiForest.pdf")

####7. 列线图
library(survival)
library(survminer)
library(timeROC)
library(glmnet)
library(rms)

pbc=read.table("input.txt",sep="\t",header=T,row.names=1,check.names=F)
dd <- datadist(pbc)
head(pbc)
options(datadist="dd")
options(na.action="na.delete")
summary(pbc$OS.time)
coxpbc <- cph(formula = Surv(OS.time,OS) ~  Age + riskScore + ajcc_pathologic_stage,data=pbc,x=T,y=T,surv = T,na.action=na.delete)
print(coxpbc)

#install.packages("nomogramFormula")
library(nomogramFormula)
result <- formula_rd(nomogram = x)
pbc$point <- points_cal(formula=result$formula, rd=pbc)
pre<-pbc$point

library(survcomp)
#BiocManager::install("survcomp")
cindex = concordance.index(predict(coxpbc), surv.time = pbc$OS.time, surv.event = pbc$OS, method = "noether")
coxpbc1 <- cph(formula = Surv(OS.time,OS) ~  Age + riskScore + ajcc_pathologic_stage,data=pbc,x=T,y=T,surv = T,na.action=na.delete)
cindex1 = concordance.index(predict(coxpbc1), surv.time = pbc$OS.time, surv.event = pbc$OS, method = "noether")
cindex1$c.index
cindex1$lower
cindex1$upper

surv <- Survival(coxpbc) 
surv1 <- function(x) surv(1,x)
surv2 <- function(x) surv(3,x)
surv3 <- function(x) surv(5,x)


x <- nomogram(coxpbc,fun = list(surv1,surv2,surv3),lp=T,
              funlabel = c('1-year survival Probability','3-year survival Probability','5-year survival Probability'),
              maxscale = 100,fun.at = c(0.95,0.9,0.8,0.7,0.6,0.5,0.4,0.3,0.2,0.1))

pdf("nomogram_classical.pdf",width = 15,height = 10)
plot(x, lplabel="Linear Predictor",
     xfrac=.35,varname.label=TRUE, varname.label.sep="=", ia.space=.2, 
     tck=NA, tcl=-0.20, lmgp=0.3,
     points.label='Points', total.points.label='Total Points',
     total.sep.page=FALSE, 
     cap.labels=FALSE,cex.var = 1.6,cex.axis = 1.05,lwd=5,
     label.every = 1,col.grid = gray(c(0.8, 0.95)))
dev.off()

write.table(pbc,file="pbc.txt",sep="\t",row.names=T,quote=F)



##5??????????
f5<-cph(formula = Surv(OS.time, OS) ~  Age + riskScore + ajcc_pathologic_stage,data=pbc,x=T,y=T,surv = T,na.action=na.delete,time.inc = 5)
cal5<-calibrate(f5, cmethod="KM", method="boot",u=5,m=100,B=1000)
pdf("calibration_5y.pdf",width = 5,height = 5)
plot(cal5,
     lwd = 2,#error bar?Ĵ?ϸ
     lty = 1,#error bar?????ͣ???????0-6
     errbar.col = c("#2166AC"),#error bar????ɫ
     xlim = c(0,1),ylim= c(0,1),
     xlab = "Nomogram-prediced OS (%)",ylab = "Observed OS (%)",
     cex.lab=1.2, cex.axis=1, cex.main=1.2, cex.sub=0.6) #?ֵĴ?С
lines(cal5[,c('mean.predicted',"KM")], 
      type = 'b', #  ?ߵ????ͣ???????"p","b","o"
      lwd = 2, #  ?ߵĴ?ϸ
      pch = 16, #??????״????????0-20
      col = c("#2166AC")) #  ?ߵ???ɫ
mtext("")
box(lwd = 1) #?߿???ϸ
abline(0,1,lty = 3, #?Խ???Ϊ????
       lwd = 2, #?Խ??ߵĴ?ϸ
       col = c("#224444")#?Խ??ߵ???ɫ
) 
dev.off()

f3<-cph(formula = Surv(OS.time, OS) ~ Age + riskScore + ajcc_pathologic_stage ,data=pbc,x=T,y=T,surv = T,na.action=na.delete,time.inc = 3)
cal3<-calibrate(f3, cmethod="KM", method="boot",u=3,m=100,B=1000)
pdf("calibration_3y.pdf",width = 5,height = 5)
plot(cal3,
     lwd = 2,#error bar?Ĵ?ϸ
     lty = 1,#error bar?????ͣ???????0-6
     errbar.col = c("#2166AC"),#error bar????ɫ
     xlim = c(0,1),ylim= c(0,1),
     xlab = "Nomogram-prediced OS (%)",ylab = "Observed OS (%)",
     cex.lab=1.2, cex.axis=1, cex.main=1.2, cex.sub=0.6) #?ֵĴ?С
lines(cal3[,c('mean.predicted',"KM")], 
      type = 'b', #  ?ߵ????ͣ???????"p","b","o"
      lwd = 2, #  ?ߵĴ?ϸ
      pch = 16, #??????״????????0-20
      col = c("#2166AC")) #  ?ߵ???ɫ
mtext("")
box(lwd = 1) #?߿???ϸ
abline(0,1,lty = 3, #?Խ???Ϊ????
       lwd = 2, #?Խ??ߵĴ?ϸ
       col = c("#224444")#?Խ??ߵ???ɫ
) 
dev.off()




##1??????????
f1<-cph(formula = Surv(OS.time, OS) ~ Age + riskScore + ajcc_pathologic_stage ,data=pbc,x=T,y=T,surv = T,na.action=na.delete,time.inc = 1)
cal1<-calibrate(f1, cmethod="KM", method="boot",u=1,m=100,B=1000)
pdf("calibration_1y.pdf",width = 5,height = 5)
plot(cal1,
     lwd = 2,#error bar?Ĵ?ϸ
     lty = 1,#error bar?????ͣ???????0-6
     errbar.col = c("#2166AC"),#error bar????ɫ
     xlim = c(0,1),ylim= c(0,1),
     xlab = "Nomogram-prediced OS (%)",ylab = "Observed OS (%)",
     cex.lab=1.2, cex.axis=1, cex.main=1.2, cex.sub=0.6) #?ֵĴ?С
lines(cal1[,c('mean.predicted',"KM")], 
      type = 'b', #  ?ߵ????ͣ???????"p","b","o"
      lwd = 2, #  ?ߵĴ?ϸ
      pch = 16, #??????״????????0-20
      col = c("#2166AC")) #  ?ߵ???ɫ
mtext("")
box(lwd = 1) #?߿???ϸ
abline(0,1,lty = 3, #?Խ???Ϊ????
       lwd = 2, #?Խ??ߵĴ?ϸ
       col = c("#224444")#?Խ??ߵ???ɫ
) 
dev.off()

###同时展示3条
pdf("calibration_compare.pdf",width = 5,height = 5)
plot(cal1,lwd = 2,lty = 0,errbar.col = c("#2166AC"),
     bty = "l", #只画左边和下边框
     xlim = c(0,1),ylim= c(0,1),
     xlab = "Nomogram-prediced OS (%)",ylab = "Observed OS (%)",
     col = c("#2166AC"),
     cex.lab=1.2,cex.axis=1, cex.main=1.2, cex.sub=0.6)
lines(cal1[,c('mean.predicted',"KM")],
      type = 'b', lwd = 1, col = c("#2166AC"), pch = 16)

plot(cal3,lwd = 2,lty = 0,errbar.col = c("PaleGreen3"),
     xlim = c(0,1),ylim= c(0,1),col = c("PaleGreen3"),add = T)
lines(cal3[,c('mean.predicted',"KM")],
      type = 'b', lwd = 1, col = c("PaleGreen3"), pch = 16)
mtext("")

plot(cal5,lwd = 2,lty = 0,errbar.col = c("#B2182B"),
     xlim = c(0,1),ylim= c(0,1),col = c("#B2182B"),add = T)
lines(cal5[,c('mean.predicted',"KM")],
      type = 'b', lwd = 1, col = c("#B2182B"), pch = 16)

abline(0,1, lwd = 2, lty = 3, col = c("#224444"))

legend("topleft", #图例的位置
       legend = c("1-year","3-year","5-year"), #图例文字
       col =c("#2166AC","PaleGreen3","#B2182B"), #图例线的颜色，与文字对应
       lwd = 2,#图例中线的粗细
       cex = 1.2,#图例字体大小
       bty = "n")#不显示图例边框
dev.off()

###DCA
#install.packages('ggDCA')

#install.packages("devtools")
#2.从github安装ggDCA
#devtools::install_github('yikeshu0611/ggDCA')
#options(unzip ='internal')
#remotes::install_github('yikeshu0611/ggDCA')
library(caret)
library(ggDCA)
train_id=createDataPartition(y = LIRI$status,p = 0.7,list = FALSE)
train_data=LIRI[train_id,]
test_data=LIRI[-train_id,]
m1 <- cph(Surv(time,status)~ANLN,train_data)
m2 <- cph(Surv(time,status)~CENPA+GPR182+BCO2,train_data)
m3 <- cph(Surv(time,status)~ANLN+CENPA+GPR182+BCO2,train_data)
times=round(quantile(LIRI$time,c(0.25,0.5,0.75)),2)
d_train <- dca(m1,
               times=times)
ggplot(d_train)


riskScore <- cph(Surv(OS.time,OS)~riskScore,pbc)
Age <- cph(Surv(OS.time,OS)~ riskScore ,pbc) 
ajcc_pathologic_stage <- cph(Surv(OS.time,OS)~ajcc_pathologic_stage,pbc)
#m2 <- cph(Surv(OS.time,OS)~riskScore + Age,pbc) 
#m3 <- cph(Surv(OS.time,OS)~riskScore +Age +Pathologic_T,pbc) 
#m4 <- cph(Surv(OS.time,OS)~riskScore+age +pathologic_M+pathologic_N,pbc) 
#m5 <- cph(Surv(OS.time,OS)~riskScore+age +pathologic_M+pathologic_N+pathologic_T,pbc)

d_train <- dca(riskScore,Age,ajcc_pathologic_stage,
               times=c(1,3,5))
ggplot(d_train)


###8. TME
library(RColorBrewer)
library(circlize)
library(gplots)
library(viridis)
library(oompaBase)
library(ComplexHeatmap)
library(pheatmap)

standarize.fun <- function(indata=NULL, halfwidth=NULL, centerFlag=T, scaleFlag=T) {  
  outdata=t(scale(t(indata), center=centerFlag, scale=scaleFlag))
  if (!is.null(halfwidth)) {
    outdata[outdata>halfwidth]=halfwidth
    outdata[outdata<(-halfwidth)]= -halfwidth
  }
  return(outdata)
}

# 加载热图数据
hmdat <- read.csv("easy_input.csv",row.names = 1,check.names = F,stringsAsFactors = F,header = T)
# 或许你的数据行列与此相反，就这样转置一下
#hmdat <- t(hmdat)

# 加载分组
risk <- read.csv("easy_input_group.csv",row.names = 1,check.names = F,stringsAsFactors = F,header = T)
rownames(risk) <- paste0(rownames(risk),"-01")
dim(hmdat)
dim(risk)

# 从easy_input_type.csv读取分类信息
type <- read.csv("easy_input_type.csv", row.names = 1)
head(type)
# 取出共有样本更新数据
comsam <- intersect(rownames(risk),rownames(hmdat))
hmdat <- hmdat[comsam,]
risk <- risk[comsam,,drop = F]
dim(hmdat)

# 拆分不同算法结果，获得类的名字
#immMethod <- sapply(strsplit(colnames(hmdat),"_",fixed = T),"[",2) #用easy_input.csv列名里的算法信息
immMethod <- type$Methods # 用easy_input_type.csv的算法那一列

# 用pheatmap画图
library(pheatmap)

# 定义颜色
methods.col <- brewer.pal(n = length(unique(immMethod)),name = "Paired")

# 创建注释
# 列注释，位于热图顶端
annCol <- data.frame(RiskScore = scale(risk$riskScore),
                     RiskType = risk$risk,
                     # 以上是risk score和risk type两种注释，可以按照这样的格式继续添加更多种类的注释信息，记得在下面的annColors里设置颜色
                     row.names = rownames(risk),
                     stringsAsFactors = F)

# 行注释，位于热图左侧
annRow <- data.frame(Methods = factor(immMethod,levels = unique(immMethod)),
                     row.names = colnames(hmdat),
                     stringsAsFactors = F)

# 为各注释信息设置颜色
annColors <- list(Methods = c("TIMER" = methods.col[1], #行注释的颜色
                              "CIBERSORT" = methods.col[2],
                              "CIBERSORT-ABS" = methods.col[3],
                              "QUANTISEQ" = methods.col[4],
                              "MCPCOUNTER" = methods.col[5],
                              "XCELL" = methods.col[6],
                              "EPIC" = methods.col[7]),
                  # 下面是列注释的颜色，可依此设置更多注释的颜色
                  "RiskScore" = greenred(64), 
                  "RiskType" = c("High risk" = "#C45214","Low risk" = "#2F6DAA"))

# 数据标准化
indata <- t(hmdat)
indata <- indata[,colSums(indata) > 0] # 确保没有富集全为0的细胞
plotdata <- standarize.fun(indata,halfwidth = 2)

# 样本按risk score排序
samorder <- rownames(risk[order(risk$riskScore),])

# pheatmap绘图
pheatmap::pheatmap(mat = as.matrix(plotdata[,samorder]), # 标准化后的数值矩阵
                   border_color = NA, # 无边框色
                   color = bluered(64), # 热图颜色为红蓝
                   cluster_rows = F, # 行不聚类
                   cluster_cols = F, # 列不聚类
                   show_rownames = T, # 显示行名
                   show_colnames = F, # 不显示列名
                   annotation_col = annCol[samorder,,drop = F], # 列注释
                   annotation_row = annRow, # 行注释
                   annotation_colors = annColors, # 注释颜色
                   gaps_col = table(annCol$RiskType)[2], # 列分割
                   gaps_row = cumsum(table(annRow$Methods)), # 行分割
                   cellwidth = 1, # 元素宽度
                   cellheight = 9, # 元素高度
                   filename = "immune heatmap by pheatmap.pdf")



# 最新版ComplexHeatmap好像有一些bug，使用里面的pheatmap函数会报错
# 因此我们从脚本直接加载pheatmap函数
source("pheatmap_translate.R") # 位于当前文件夹，出自ComplexHeatmap_2.7.9.tar.gz

ht_opt$message = FALSE

# 创建注释
annCol <- data.frame(RiskScore = scale(risk$riskScore),
                     RiskType = risk$risk,
                     row.names = rownames(risk),
                     stringsAsFactors = F)
annRow <- data.frame(row.names = colnames(hmdat),
                     Methods = factor(immMethod,levels = unique(immMethod)),
                     stringsAsFactors = F)

annColors <- list("RiskScore" = greenred(64),
                  "RiskType" = c("High risk" = "#C45214","Low risk" = "#2F6DAA"))

# 数据标准化
indata <- t(hmdat)
indata <- indata[,colSums(indata) > 0] # 确保没有富集全为0的细胞
plotdata <- standarize.fun(indata,halfwidth = 2)

# 样本按risk score排序
samorder <- rownames(risk[order(risk$riskScore),])

# 拆分各算法的结果
plotdata1 <- plotdata[rownames(annRow[which(annRow$Methods == "TIMER"),,drop = F]),]
plotdata2 <- plotdata[rownames(annRow[which(annRow$Methods == "CIBERSORT"),,drop = F]),]
plotdata3 <- plotdata[rownames(annRow[which(annRow$Methods == "CIBERSORT-ABS"),,drop = F]),]
plotdata4 <- plotdata[rownames(annRow[which(annRow$Methods == "QUANTISEQ"),,drop = F]),]
plotdata5 <- plotdata[rownames(annRow[which(annRow$Methods == "MCPCOUNTER"),,drop = F]),]
plotdata6 <- plotdata[rownames(annRow[which(annRow$Methods == "XCELL"),,drop = F]),]
plotdata7 <- plotdata[rownames(annRow[which(annRow$Methods == "EPIC"),,drop = F]),]

# 分别画7次热图（参数基本同pheatmap里的pheatmap）
hm1 <- pheatmap(mat = as.matrix(plotdata1[,samorder]),
                border_color = NA,
                #color = bluered(64), 
                cluster_rows = F,
                cluster_cols = F,
                show_rownames = T,
                show_colnames = F,
                annotation_col = annCol[samorder,,drop = F],
                annotation_colors = annColors,
                cellwidth = 0.8,
                cellheight = 10,
                gaps_col = table(annCol$RiskType)[2],
                name = "TIMER") # 为子热图的图例命名

hm2 <- pheatmap(mat = as.matrix(plotdata2[,samorder]),
                border_color = NA,
                # color = greenred(64), 
                col = colorpanel(64,low="#EEC900",mid = "white", high="#0000FF"), main = "greenyellowred",
                cluster_rows = F,
                cluster_cols = F,
                show_rownames = T,
                show_colnames = F,
                cellwidth = 0.8,
                cellheight = 10,
                gaps_col = table(annCol$RiskType)[2],
                name = "CIBERSORT")

hm3 <- pheatmap(mat = as.matrix(plotdata3[,samorder]),
                border_color = NA,
                color = blueyellow(64), 
                cluster_rows = F,
                cluster_cols = F,
                show_rownames = T,
                show_colnames = F,
                cellwidth = 0.8,
                cellheight = 10,
                gaps_col = table(annCol$RiskType)[2],
                name = "CIBERSORT-ABS")

hm4 <- pheatmap(mat = as.matrix(plotdata4[,samorder]),
                border_color = NA,
                color = bluered(64), 
                cluster_rows = F,
                cluster_cols = F,
                show_rownames = T,
                show_colnames = F,
                cellwidth = 0.8,
                cellheight = 10,
                gaps_col = table(annCol$RiskType)[2],
                name = "QUANTISEQ")

hm5 <- pheatmap(mat = as.matrix(plotdata5[,samorder]),
                border_color = NA,
                color = inferno(64), 
                cluster_rows = F,
                cluster_cols = F,
                show_rownames = T,
                show_colnames = F,
                cellwidth = 0.8,
                cellheight = 10,
                gaps_col = table(annCol$RiskType)[2],
                name = "MCPCOUNTER")

hm6 <- pheatmap(mat = as.matrix(plotdata6[,samorder]),
                border_color = NA,
                color = viridis(64), 
                cluster_rows = F,
                cluster_cols = F,
                show_rownames = T,
                show_colnames = F,
                cellwidth = 0.8,
                cellheight = 10,
                gaps_col = table(annCol$RiskType)[2],
                name = "XCELL")

hm7 <- pheatmap(mat = as.matrix(plotdata7[,samorder]),
                border_color = NA,
                color = magma(64), 
                cluster_rows = F,
                cluster_cols = F,
                show_rownames = T,
                show_colnames = F,
                cellwidth = 0.8,
                cellheight = 10,
                gaps_col = table(annCol$RiskType)[2],
                name = "EPIC")

pdf("immune heatmap by ComplexHeatmap2.pdf", width = 10,height = 15) # 保存前请注意RGUI里不能有任何显示的图像，否则不会pdf打不开
draw(hm1 %v% hm2 %v% hm3 %v% hm4 %v% hm5 %v% hm6 %v% hm7, # 垂直连接子热图
     heatmap_legend_side = "bottom", # 热图注释放底部
     annotation_legend_side = "bottom") # 顶部注释放底部
invisible(dev.off())



pdf("immune heatmap by ComplexHeatmap4.pdf", width = 10,height = 20) # 保存前请注意RGUI里不能有任何显示的图像，否则不会pdf打不开
draw(hm1 %v% hm2 %v% hm3 %v% hm4 %v% hm5 %v% hm6 %v% hm7, # 垂直连接子热图
     heatmap_legend_side = "right", # 热图注释放底部
     annotation_legend_side = "right") # 顶部注释放底部
invisible(dev.off())


##### TME_cor

library(limma)
library(scales)
library(ggplot2)
library(ggtext)
riskFile="risk.txt"     
immFile="easy_input2.csv"     

risk=read.table(riskFile, header=T, sep="\t", check.names=F, row.names=1)


immune=read.csv(immFile, header=T, sep=",", check.names=F, row.names=1)
immune=as.matrix(immune)

rownames(immune)=gsub("(.*?)\\-(.*?)\\-(.*)", "\\1\\-\\2\\-\\3", rownames(immune))
immune=avereps(immune)


sameSample=intersect(row.names(risk), row.names(immune))
risk=risk[sameSample, "riskScore"]
immune=immune[sameSample,]

x=as.numeric(risk)
outTab=data.frame()
for(i in colnames(immune)){
  y=as.numeric(immune[,i])
  corT=cor.test(x, y, method="spearman")
  cor=corT$estimate
  pvalue=corT$p.value
  if(pvalue<0.05){
    outTab=rbind(outTab,cbind(immune=i, cor, pvalue))
  }
}
#?????????Խ???
write.table(file="corResult_RS.txt", outTab, sep="\t", quote=F, row.names=F)

#????????ͼ
corResult=read.table("corResult_RS.txt", head=T, sep="\t")
corResult$Software=sapply(strsplit(corResult[,1],"_"), '[', 2)
corResult$Software=factor(corResult$Software,level=as.character(unique(corResult$Software[rev(order(as.character(corResult$Software)))])))
b=corResult[order(corResult$Software),]
b$immune=factor(b$immune,levels=rev(as.character(b$immune)))
colslabels=rep(hue_pal()(length(levels(b$Software))),table(b$Software))     #??????ɫ
pdf(file="cor.pdf", width=9, height=10)       #????ͼƬ
ggplot(data=b, aes(x=cor, y=immune, color=Software))+
  labs(x="Correlation coefficient",y="Immune cell")+
  geom_point(size=4.1)+
  theme(panel.background=element_rect(fill="white",size=1,color="black"),
        panel.grid=element_line(color="grey75",size=0.5),
        axis.ticks = element_line(size=0.5),
        axis.text.y = ggtext::element_markdown(colour=rev(colslabels)))
dev.off()

### 9. IPS
library(IOBR)
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")

depens<-c('tibble', 'survival', 'survminer', 'limma', "DESeq2","devtools", 'limSolve', 'GSVA', 'e1071', 'preprocessCore', 
          "devtools", "tidyHeatmap", "caret", "glmnet", "ppcor",  "timeROC", "pracma", "factoextra", 
          "FactoMineR", "WGCNA", "patchwork", 'ggplot2', "biomaRt", 'ggpubr', 'ComplexHeatmap')
for(i in 1:length(depens)){
  depen<-depens[i]
  if (!requireNamespace(depen, quietly = TRUE))  BiocManager::install(depen,update = FALSE)
}

if (!requireNamespace("IOBR", quietly = TRUE))
  devtools::install_github("IOBR/IOBR")
library(clusterProfiler)


dat <- read.table("TCGA-STAD_FPKM_uniq.txt",sep = "\t",row.names = 1,header = T,stringsAsFactors = F,check.names = F)
dat[1:4,1:4]
tme_deconvolution_methods
im_ips <- deconvo_tme(eset = dat,
                      method = "ips",
                      plot = F
)


write.table(im_ips,file="TCGA_IPS_Out.txt",sep="\t",quote=F,col.names=T,row.names = F)


library(ggplot2)
library(ggpubr)
rt <- read.table("TCR.txt",sep = "\t",row.names = 1,header = T,stringsAsFactors = F,check.names = F)


library(ggpubr) #加载包
pdf("TCR Richness.pdf",width = 5,height = 5) 
ggboxplot(rt, 
          x="group", 
          y="TCR Richness",
          xlab = "",
          ylab = "TCR Richness",
          color = "group",
          order=c("High risk","Low risk"),#使箱线图按照一定顺序排列
          bxp.errorbar=T,
          bxp.errorbar.width = 0.1,
          palette = "lancet", 
          add = "jitter", 
          lwd=0.7, 
          fatten=2,
)+
  scale_color_manual(values = c("#C45214", "#2F6DAA"))+
  geom_signif(comparisons = list(c("High risk","Low risk")),# 设置需要比较的组
              map_signif_level = T, 
              test = "wilcox.test", 
              y_position = c(1446),
              tip_length = c(c(0,0)),
              size=0.8,color="black")+
  theme(legend.position = "top",
        axis.title.x =element_text(size=14),
        axis.title.y=element_text(size=14),
        axis.text.x=element_text(size=14),
        axis.text.y=element_text(size=14),
        plot.margin=unit(c(2,2,2,2),'cm'))  
dev.off()  #绘图

### CYT

dat <- read.table("TCGA-STAD_FPKM_uniq.txt",sep = "\t",row.names = 1,header = T,stringsAsFactors = F,check.names = F)
dat[1:3, 1:3]
#load("示例数据.rdata")  #加载示例数据：行为基因列为样本的表达矩阵（tpm格式）
df <- dat[c("GZMA","PRF1"),] #提取每个样本中GZMA和PRF1的表达值
df <- as.data.frame(t(df)) #转置为数据框
#install.packages("psych") #安装计算几何平均数所需的包
library(psych) #加载包
for (i in 1:nrow(df)) {
  df$CYT[i] <- geometric.mean(c(df[i,"GZMA"]+0.01,df[i,"PRF1"]+0.01))
}  #计算每个样本的CYT

write.table(df,file="CYT.txt",sep="\t",quote=F,row.names = T)


####TIDE
#表达矩阵
setwd("..\\..\\21. TIDE")
dat <- read.table("TCGA_COADREAD.expr.txt",sep = "\t",row.names = 1,header = T,stringsAsFactors = F,check.names = F)
dat[1:3, 1:3]


#分组信息
ann <- read.table("risk.txt",sep = "\t",row.names = 1,header = T,stringsAsFactors = F,check.names = F)
head(ann)

table(ann$risk)
TIDE <- dat
# 这里为了得到比较好的结果，采用two direction median centered
TIDE <- sweep(TIDE,2, apply(TIDE,2,median,na.rm=T))
TIDE <- sweep(TIDE,1, apply(TIDE,1,median,na.rm=T))
write.table(TIDE,"TIDE_input.self_subtract",sep = "\t",row.names = T,col.names = NA,quote = F)

#------------------------------------#
# 请参照文件夹中的TIDE使用教程.docx完成该部分#
#------------------------------------#

# 参照文件夹中TIDE使用教程得到输出文件TIDE_output.csv
TIDE.res <- read.csv("TCGA_STAD_TIDE_fianl.csv",header = T,row.names = 1,check.names = F,stringsAsFactors = F)
ann$TIDE <- TIDE.res[rownames(ann),"Responder"]

print(table(ann$TIDE,ann$risk))


suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(survival)
  library(survminer)
  library(ggpubr)
  library(patchwork)
  library(viridis)
  library(ComplexHeatmap)
})
#tide <- read.table("tide.res.txt",header = T,row.names = 1)
tide <- read.csv("TCGA_STAD_TIDE_fianl.csv",header = T,check.names = F,stringsAsFactors = F)
ann$TIDE <- TIDE.res[rownames(ann),"Responder"]
#tide <- tide[rownames(tcga.cli),] %>% cbind(data.frame(binRS=tcga.cli$binRS)) %>% rownames_to_column("Samples")


ctable <- table(tide$Responder,tide$Risk)
p.value <- fisher.test(ctable)$p.value
p.value
p1 <- tide %>% 
  ggbarplot(x="Patient",y="TIDE",fill="Responder",color = "transparent",
            title = sprintf("Immune checkpoint inhibitors\np.fisher = %.3f",p.value)) + 
  theme(axis.title.x = element_blank(),
        axis.text.x  = element_blank(),
        axis.ticks.x = element_blank(),
        axis.line.x = element_blank(),
        legend.title = element_blank(),
        legend.position = c(0.2, 0.1),
        plot.title = element_text(hjust = 0.5, face = "bold")
  ) + 
  scale_fill_manual(labels=c("Non-responder","Responder"),values=c("#2b8cbe","#e41a1c"))

p2 <- ctable %>% t %>% {round(100 * ./rowSums(.),2)} %>% as.data.frame() %>% 
  ggbarplot(x="Var1",y="Freq",fill="Var2",
            label = T,lab.pos="in",lab.col = "white",width = .4)  + 
  theme(legend.position = "none") +  
  labs(x="",y="Percent weight")

p <- p1 + p2 + plot_layout(ncol = 2, widths = c(2, 1))
ggsave("Fig.7E.pdf",p,width = 12,height = 5)

### 
BiocManager::install("EnhancedVolcano")
library(EnhancedVolcano)

library(ggrepel)
dat <- read.table("diff_all.txt",sep = "\t",row.names = 1,header = T,stringsAsFactors = F,check.names = F)
dat[1:3, 1:6]
EnhancedVolcano(dat,
                #lab = rownames(res1),
                x = 'logFC',
                y = 'p.value',
                xlim = c(-5, 8))

EnhancedVolcano(dat,
                x = 'logFC',
                y = 'p.value', 
                title = 'N061011 versus N61311',
                pCutoff = 10e-70, 
                FCcutoff = 0.5,
                pointSize = 3.0,
                labSize = 6.0)


library(data.table) ##数据读取使用的包
library(dplyr) ##数据处理使用的包
setwd("..\\1. 高低风险组差异基因分析")
BRCA_Match_DEG <- fread("DEG_all.xls",data.table = F)
##给差异基因打标签，logFC > 2且 FDR < 0.05认为是上调基因，logFC < -2且 FDR < 0.05认为是下调基因，其它为非差异基因
##这个筛选差异化基因的条件根据自己的情况来定，如果数据量较少可以放宽阈值。
BRCA_Match_DEG$log10FDR <- -log10(BRCA_Match_DEG$FDR)
colnames(BRCA_Match_DEG)[1] <- "gene_name"
BRCA_Match_DEG <- BRCA_Match_DEG %>% 
  mutate(DEG = case_when(logFC > 1 & FDR < 0.05 ~ "up",
                         abs(logFC) < 1 | FDR > 0.05 ~ "no",
                         logFC < -1 & FDR < 0.05 ~ "down"))

##加载绘图需要的R包
#install.packages("ggprism")
library(ggplot2) ##绘图使用
library(ggprism) ##设置主题私用
library(ggrepel) ##给火山图加标签使用
ggplot(BRCA_Match_DEG, aes(x =logFC, y=log10FDR, colour=DEG)) +
  geom_point(alpha=0.85, size=1.5) +
  scale_color_manual(values=c('steelblue','gray','brown')) +
  xlim(c(-2.5, 3.5)) +  ##调整x轴的取值范围，可以根据max(abs(BRCA_Match_DEG$logFC))，获得差异基因最大值是多少，再进行取舍
  geom_vline(xintercept=c(-1,1),lty=4,col="black",lwd=0.8)+
  geom_hline(yintercept = -log10(0.05), lty=4,col="black",lwd=0.8) + 
  labs(x="logFC", y="-log10Pvalue") +
  ggtitle("DEG") + 
  theme(plot.title = element_text(hjust = 0.5),legend.position="right",legend.title = element_blank())+
  theme_prism(border = T)



library(readxl)
DEG <- as.data.frame(read_excel("input.xlsx",sheet =1))
rownames(DEG) <- DEG[,1]
DEG <- DEG[,-1]
head(DEG)

#阈值确定：
Pvalue = 0.05
#FC_Up = 0.5
#FC_Down = -0.5

# 确定上下调表达基因
DEG$Group = as.factor(ifelse(DEG$P.Value < Pvalue ,
                             ifelse(DEG$logFC>0.5,"Up",
                                    ifelse(DEG$logFC<-0.5,"Down","None")),'None'))
table(DEG$Group)
#  Down Stable   Up 
#   228  14476  348 
DEG$Group <- factor(DEG$Group, levels = c("Up","None","Down"))

library(ggplot2)
mytheme <- theme_bw() + 
  theme(legend.key = element_rect(fill = 'transparent'), 
        legend.background = element_rect(fill = 'transparent'), 
        #legend.position = c(0.15, 0.9),
        legend.position = c(0.15, 0.9),
        legend.title = element_blank(),
        legend.text = element_text(size = 20,margin = margin(t = 6)), 
        axis.text.x = element_text(hjust = 0.5,size = 18), 
        axis.text.y = element_text(size = 18), 
        axis.title.x = element_text(size = 20), 
        axis.title.y = element_text(size = 20), 
        axis.line = element_line(size = 1),
        plot.title = element_text(size = 24, hjust = 0.5))
volcano = ggplot(DEG, aes(x=logFC, y=-log10(P.Value),color = Group)) +
  geom_point(alpha = 0.75, size = 4) +
  labs(x = "fold change", 
       y = bquote(~-Log[10]~italic("P-value")), 
       title = "Tumor-VS-Normal") +
  #scale_colour_manual( values = c('red','gray','blue') )+
  scale_colour_manual(name = "", values = alpha(c("#EB4232","#d8d8d8","#2DB2EB"), 0.7)) + 
  scale_x_continuous(limits = c(-1, 6),breaks = seq(-1, 6, by = 1)) + 
  scale_y_continuous(expand = expansion(add = c(0, 0)),limits = c(0, 6),breaks = seq(0, 6, by = 3)) + 
  geom_hline(yintercept = c(-log10(P.Value)),size = 0.7,color = "black",lty = "dashed") + 
  geom_vline(xintercept = c(FC_Down, FC_Up),size = 0.7,color = "black",lty = "dashed") + 
  mytheme


pdf("10.CRS_After_CRS1-vs-CRS2_volcano.pdf", width = 8, height = 7)
volcano
dev.off()


library(ggplot2)
library(RColorBrewer)
library(ggrepel)
library(RUnit)
library(ggforce)
library(tidyverse)
library(ggpubr)
library(ggprism)
library(paletteer)
df <- read.csv("input.csv",header = T,row.names = 1)
head(df)

##'@判断基因up or down

df$Group <- factor(ifelse(df$P.Value < 0.05 & abs(df$logFC) >= 0.2,
                          ifelse(df$logFC >= 0.2, 'Up','Down'),'NotSig'))
df[1:10,1:8]

table(df$Group)
df$gene <- row.names(df)
##'@主题
mytheme <- theme(panel.background = element_rect(fill = NA),
                 plot.margin = margin(t=10,r=10,b=5,l=5,unit = "mm"),
                 # axis.ticks.y = element_blank(),
                 axis.ticks.x = element_line(colour = "grey40",size = 0.5),
                 axis.line = element_line(colour = "grey40",size = 0.5),
                 axis.text.x = element_text(size = 10),
                 axis.title.x = element_text(size = 12),
                 panel.grid.major.y = element_line(colour = NA,size = 0.5),
                 panel.grid.major.x = element_blank())
####'@绘制基础图形
ggplot(df, aes(x = logFC, y = -log10(P.Value), colour = Group))+
  geom_point(size =4, shape = 20, stroke = 0.5)+
  #控制最人气泡和最小气泡，调节气泡相对大小
  scale_size(limits = c(2,16))+
  labs(x = "fold change", 
       y = bquote(~-Log[10]~italic("P-value")), 
       title = "Tumor-VS-Normal") +
  ##设置颜色
  #scale_fill_manual(values = c("#fe0000","#13fc00","#bdbdbd"))+
  scale_color_manual(values=c('steelblue','gray','brown'))+
  ylab('-log10 (Pvalue)')+
  xlab('log2 (FoldChange)')+
  theme_classic(
    base_line_size = 0.8  ## 设置坐标轴的粗细
  )+
  ## 设置图例大小
  guides(fill = guide_legend(override.aes = list(size = 8)))+
  ## 增加横竖线条
  geom_vline(xintercept = c(-0.2,0.2),lty = 2, col = "black", lwd = 0.5)+
  geom_hline(yintercept = -log10(0.05), lty = 2, col = "black", lwd = 0.5)


###Venn
install.packages("VennDiagram")
library(VennDiagram)               #引用包
outFile="intersectGenes.txt"       #输出交集基因文件
outPic="venn.pdf"                  #输出图片文件

files=dir()                        #获取目录下所有文件
files=grep("txt$",files,value=T)   #提取TXT结尾的文件
geneList=list()

#读取所有txt文件中的基因信息，保存到GENELIST
for(i in 1:length(files)){
  inputFile=files[i]
  if(inputFile==outFile){next}
  rt=read.table(inputFile,header=F)        #读取
  geneNames=as.vector(rt[,1])              #提取基因名
  geneNames=gsub("^ | $","",geneNames)     #去掉基因首尾的空格
  uniqGene=unique(geneNames)               #基因取unique
  header=unlist(strsplit(inputFile,"\\.|\\-"))
  geneList[[header[1]]]=uniqGene
  uniqLength=length(uniqGene)
  print(paste(header[1],uniqLength,sep=" "))
}

#绘制vennͼ
venn.plot=venn.diagram(geneList,filename=NULL,fill=rainbow(length(geneList)) )
pdf(file=outPic, width=4, height=4)
grid.draw(venn.plot)
dev.off()

#保存交集基因
intersectGenes=Reduce(intersect,geneList)
write.table(file=outFile,intersectGenes,sep="\t",quote=F,col.names=F,row.names=F)



###lasso
library(survival)
library(survminer)
library(glmnet)

rt=read.table("附表2-3 uniSigExp.xls", header=T, sep="\t", check.names=F, row.names=1)     #??ȡ?????ļ?

###lassoɸѡ????lncRNA??
#rt$futime[rt$futime<=0]=0.003
x=as.matrix(rt[,c(3:ncol(rt))])
y=data.matrix(Surv(rt$futime,rt$fustat))
fit <- glmnet(x, y, family = "cox", maxit = 1000)
pdf("lasso.lambda.pdf")
plot(fit, xvar = "lambda", label = TRUE)
dev.off()
cvfit <- cv.glmnet(x, y, family="cox", maxit = 1000)
pdf("lasso.cvfit.pdf")
plot(cvfit)
abline(v=log(c(cvfit$lambda.min,cvfit$lambda.1se)),lty="dashed")
dev.off()
coef <- coef(fit, s=cvfit$lambda.min)
index <- which(coef != 0)
actCoef <- coef[index]
lassoGene=row.names(coef)[index]
lassoGene=c("futime","fustat",lassoGene)
lassoSigExp=rt[,lassoGene]
lassoSigExp=cbind(id=row.names(lassoSigExp),lassoSigExp)
write.table(lassoSigExp,file="lasso.SigExp.txt",sep="\t",row.names=F,quote=F)

#COXģ?͹???
rt=read.table("input_final.txt",header=T,sep="\t",check.names=F,row.names=1)
multiCox=coxph(Surv(futime, fustat) ~ ., data = rt)
#multiCox=step(multiCox, direction="forward")
multiCoxSum=summary(multiCox)

#????ģ?Ͳ???
outTab=data.frame()
outTab=cbind(
  coef=multiCoxSum$coefficients[,"coef"],
  HR=multiCoxSum$conf.int[,"exp(coef)"],
  HR.95L=multiCoxSum$conf.int[,"lower .95"],
  HR.95H=multiCoxSum$conf.int[,"upper .95"],
  pvalue=multiCoxSum$coefficients[,"Pr(>|z|)"])
outTab=cbind(id=row.names(outTab),outTab)
outTab=gsub("`","",outTab)
write.table(outTab,file="multi.Cox.txt",sep="\t",row.names=F,quote=F)

#???????˷???ֵ
riskScore=predict(multiCox, type="risk", newdata=rt)
coxGene=rownames(multiCoxSum$coefficients)
coxGene=gsub("`", "", coxGene)
outCol=c("futime", "fustat", coxGene)
riskOut=cbind(rt[,outCol], riskScore)
riskOut=cbind(id=rownames(riskOut), riskOut)
write.table(riskOut, file="riskScore.txt", sep="\t", quote=F, row.names=F)


############????ɭ??ͼ????############
bioForest=function(coxFile=null, forestFile=null, forestCol=null){
  #??ȡ?????ļ?
  rt <- read.table(coxFile,header=T,sep="\t",row.names=1,check.names=F)
  gene <- rownames(rt)
  hr <- sprintf("%.3f",rt$"HR")
  hrLow  <- sprintf("%.3f",rt$"HR.95L")
  hrHigh <- sprintf("%.3f",rt$"HR.95H")
  Hazard.ratio <- paste0(hr,"(",hrLow,"-",hrHigh,")")
  pVal <- ifelse(rt$pvalue<0.001, "<0.001", sprintf("%.3f", rt$pvalue))
  
  #????ͼ??
  pdf(file=forestFile, width=9, height=7)
  n <- nrow(rt)
  nRow <- n+1
  ylim <- c(1,nRow)
  layout(matrix(c(1,2),nc=2),width=c(3,2.5))
  
  #????ɭ??ͼ???ߵ??ٴ???Ϣ
  xlim = c(0,3)
  par(mar=c(4,2.5,2,1))
  plot(1,xlim=xlim,ylim=ylim,type="n",axes=F,xlab="",ylab="")
  text.cex=0.8
  text(0,n:1,gene,adj=0,cex=text.cex)
  text(2.08-0.5*0.2,n:1,pVal,adj=1,cex=text.cex);text(2.08-0.5*0.2,n+1,'pvalue',cex=text.cex,font=2,adj=1)
  text(3.12,n:1,Hazard.ratio,adj=1,cex=text.cex);text(3.12,n+1,'Hazard ratio',cex=text.cex,font=2,adj=1,)
  
  #????ɭ??ͼ
  par(mar=c(4,1,2,1),mgp=c(2,0.5,0))
  xlim = c(0,max(as.numeric(hrLow),as.numeric(hrHigh)))
  plot(1,xlim=xlim,ylim=ylim,type="n",axes=F,ylab="",xaxs="i",xlab="Hazard ratio")
  arrows(as.numeric(hrLow),n:1,as.numeric(hrHigh),n:1,angle=90,code=3,length=0.05,col="darkblue",lwd=2.5)
  abline(v=1,col="black",lty=2,lwd=2)
  boxcolor = ifelse(as.numeric(hr) > 1, forestCol[1], forestCol[2])
  points(as.numeric(hr), n:1, pch = 15, col = boxcolor, cex=1.6)
  axis(1)
  dev.off()
}
#????ģ??ɭ??ͼ
bioForest(coxFile="multi.Cox.txt", forestFile="model.multiForest.pdf", forestCol=c("red","green"))

#### IC Risk Score
dat=read.csv("IC_data_gene20_expr.csv",header=T,row.names = 1,stringsAsFactors = FALSE,check.names = FALSE)
X=read.csv("coef.csv",header=T,stringsAsFactors = FALSE,check.names = FALSE)
Y <- dat[,1:20]
Y
X <- X[order(names(X))]

Y <- Y[ , order(colnames(Y))]
RiskScore <- c( )
for(i in 1:nrow(Y)){
  RiskScore <- c(RiskScore, rowSums(Y[i, ] * X))  ## Risk score = β_gene1*expr_gene1 + β_gene2*expr_gene2 + ... + β_genen*expr_genen
}

surv.data <- cbind(dat, RiskScore)
write.csv(surv.data,"ICdata_RiskScore.csv")




setwd("3. 免疫因子")
geneFile="5. Immunostimulator.txt"       #»ùÒòÁÐ±íÎÄ¼þ

setwd("..\\06. corr_all-ML101_All")
#¶ÁÈ¡ÊäÈëÎÄ¼þ£¬²¢¶ÔÊý¾Ý½øÐÐ´¦Àí

expFile="Testing_expr.txt"
expFile="TCGA-STAD_FPKM_uniq.txt"
rt=read.table(expFile, header=T, sep="\t", check.names=F)
rt=as.matrix(rt)
rownames(rt)=rt[,1]
exp=rt[,2:ncol(rt)]
dimnames=list(rownames(exp),colnames(exp))
data=matrix(as.numeric(as.matrix(exp)),nrow=nrow(exp),dimnames=dimnames)
data=avereps(data)
data=data[rowMeans(data)>0,]

#»ñÈ¡ÃâÒß»ùÒò±í´ïÁ¿
gene=read.table(geneFile, header=F, check.names=F, sep="\t")
sameGene=intersect(as.vector(gene[,1]), rownames(data))
geneExp=data[sameGene,]

#Êä³ö½á¹û
out=rbind(ID=colnames(geneExp),geneExp)
write.table(out,file="5. Immunostimulator_expr.txt",sep="\t",quote=F,col.names=F)



library(reshape2)
library(ggpubr)
#输入文件
outFile="ssGSEA_boxplot.pdf"      #输出文件


#读取输入文件
rt=read.table("ssGSEA_input.txt",sep="\t",header=T,check.names=F,row.names=1)
x=colnames(rt)[1]
colnames(rt)[1]="Type"

#把数据转换成gglpot2输入文件
data=melt(rt,id.vars=c("Type"))
colnames(data)=c("Type","Gene","Expression")

#绘制boxplot
p=ggboxplot(data, x="Gene", y="Expression", color = "Type", 
            
            ylab="Gene expression",
            xlab="",
            legend.title=x,
            palette = c("#e41a1c","#2b8cbe"),
            width=0.7, add = "none")
p=p+rotate_x_text(60)
p1=p+stat_compare_means(aes(group=Type),
                        method="wilcox.test",
                        symnum.args=list(cutpoints = c(0, 0.001, 0.01, 0.05, 1), symbols = c("***", "**", "*", " ")),
                        label = "p.signif")

#输出图片
pdf(file=outFile, width=9, height=6)
print(p1)
dev.off()

library(tidyr)
data <- read.table('2. receptor_expr_group.txt', sep = '\t', header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
dat <- gather(data,key=receptor,value = Expression,-c(group,id))

ggboxplot(dat, x = "receptor", y = "log2(Expression)",
          fill = "group", palette = "nrc")+
  stat_compare_means(aes(group = group),
                     method = "wilcox.test",
                     label = "p.signif",
                     symnum.args=list(cutpoints = c(0, 0.001, 0.01, 0.05, 1),
                                      symbols = c("***", "**", "*", "ns")))+
  theme(text = element_text(size=10),
        axis.text.x = element_text(angle=45, hjust=1))
ggsave("2. receptor.pdf", width = 9, height = 4)


library(limma)                #???ð?
pairFile="5. Immunostimulator_expr.txt"     #????lncRNA???ļ?
cliFile="risk.txt"            #?????????ļ?


#??ȡ?????ļ????????????ļ?????
rt=read.table(pairFile, header=T, sep="\t", check.names=F)
rt=as.matrix(rt)
rownames(rt)=rt[,1]
exp=rt[,2:ncol(rt)]
dimnames=list(rownames(exp), colnames(exp))
data=matrix(as.numeric(as.matrix(exp)), nrow=nrow(exp), dimnames=dimnames)
data=avereps(data)

#ɾ????????Ʒ
group=sapply(strsplit(colnames(data),"\\-"),"[",4)
group=sapply(strsplit(group,""),"[",1)
group=gsub("2","1",group)
data=data[,group==0]
colnames(data)=gsub("(.*?)\\-(.*?)\\-(.*?)\\-(.*?)\\-.*", "\\1\\-\\2\\-\\3", colnames(data))
data=t(data)
data=avereps(data)

#??ȡ????????
cli=read.table(cliFile,sep="\t",check.names=F,header=T,row.names=1)     #??ȡ?ٴ??ļ?

#???ݺϲ???????????
sameSample=intersect(row.names(data),row.names(cli))
data=data[sameSample,]
group=cli[sameSample,]
out=cbind(group,data)
out=cbind(id=row.names(out),out)
write.table(out,file="5. Immunostimulator_expr_group.txt",sep="\t",row.names=F,quote=F)

##10.ssGSEA
library(GSVA) 
library("ggpubr")
library("edgeR")
library(tidyverse)
library(RColorBrewer)
data<-read.table("TCGA-STAD_FPKM_uniq.txt",header=TRUE,sep="\t",check.names=F,row.names=1)

group<-read.table("tcga_risk.group.txt",header=T,sep="\t")
rownames(group)<-group$ID
cn<-substr(colnames(data),1,12)
colnames(data)<-cn

data<-data[,group$ID]
group$Group<-group$risk

cellMarker <- read.csv("/public/home/liulun/project/temp/gc/09.Immune_cycle/CellReports.nonNA.txt", header = F, sep = "\t")
cellMarker <- cellMarker %>% column_to_rownames("V1") %>% t()

a <- cellMarker
a <- a[1:nrow(a), ]
set <- colnames(a)
geneSet <- list()
# i <- "Activated CD8 T cell"
for (i in set) {
	x <- as.character(a[,i])
		x <- x[nchar(x)!=0]
		x <- as.character(x)
		geneSet[[i]] <- x
}
data<-read.table("TCGA_STAD.group.expr.txt",header=T,sep="\t",row.names=1,check.names=F)
ssgsea <- gsva(as.matrix(data), geneSet, method='ssgsea', kcdf='Gaussian', abs.ranking=TRUE)

a <- ssgsea %>% t() %>% as.data.frame()
identical(rownames(a), rownames(group))
a$group <- group$Group
a <- a %>% rownames_to_column("sample")

write.table(a, "ssGSEA.txt", sep = "\t", row.names = F, quote = F)

ggsea <- gather(a,key = ssgsea, value = Expression, -c(group,sample)) 
ggsea$group<-factor(ggsea$group,levels=c("low","high"))

#plot
testcolor<-brewer.pal(n = 7, name = "Paired")
aa<-t(as.data.frame(strsplit(ggsea$ssgsea,"_"))) 
aa<-data.frame(aa)
bb<-data.frame(table(aa$X1)/382)
bb$col<-testcolor
colors<-rep(bb$col,bb$Freq)

pdf("ssGSEA.wilcoxtest.pdf",width=10,height=6)
ggplot(ggsea, aes(x = ssgsea, y = Expression)) + 
labs(y=NULL, x =  NULL) +  
geom_boxplot(aes(fill = group), position = position_dodge(0.5), width = 0.5, outlier.alpha = 0) + 
scale_fill_manual(values = c("#2b8cbe", "#e41a1c")) +
theme_bw() + 
theme(plot.title = element_text(size = 12,color="black",hjust = 0.5), 
		axis.text.x = element_text(angle = 45, hjust = 1 ,size=18,color=colors),axis.text.y = element_text(size=15,color="black"),
		panel.grid = element_blank(),
		legend.position = "top",
		legend.text = element_text(size= 15),
		legend.title= element_text(size= 15)) + 
stat_compare_means(aes(group =  group),
		label = "p.signif",
		method = "wilcox.test",
		hide.ns = F,size=5)
dev.off()

#radar
gmt2list <- function(annofile){
	if (!file.exists(annofile)) {
		stop("There is no such gmt file.")
	}

	if (tools::file_ext(annofile) == "xz") {
		annofile <- xzfile(annofile)
			x <- scan(annofile, what="", sep="\n", quiet=TRUE)
			close(annofile)
	} else if (tools::file_ext(annofile) == "gmt") {
		x <- scan(annofile, what="", sep="\n", quiet=TRUE)
	} else {
		stop ("Only gmt and gmt.xz are accepted for gmt2list")
	}

	y <- strsplit(x, "\t")
		names(y) <- sapply(y, `[[`, 1)

		annoList <- lapply(y, `[`, c(-1,-2))
}

siglec15 <- read.csv("easy_input_gene.csv", row.names = 1, check.names = F)

group<-read.table("tcga_risk.group.txt",header=TRUE,sep="\t",row.names=1)
low<-group[group$risk == "low",]
high<-group[group$risk == "high",]

# 加载第一组富集得分
immPath.score <- read.table("go_input_pathway.txt", check.names = F)
# 跟目标基因SIGLEC15的表达量合并
immPath.score <- rbind.data.frame(immPath.score,siglec15)

immPath.score.low<-immPath.score[,rownames(low)]
immPath.score.high<-immPath.score[,rownames(high)]

siglec15.low<-siglec15[rownames(low)]
siglec15.high<-siglec15[rownames(high)]

#循环计算相关性并画图
# 循环计算相关性并绘制左下角
immCorSiglec15 <- NULL
for (i in rownames(immPath.score.low)) {
	cr <- cor.test(as.numeric(immPath.score.low[i,]),
			as.numeric(siglec15.low),
			method = "pearson")
		immCorSiglec15 <- rbind.data.frame(immCorSiglec15,
				data.frame(gene = "riskScore",
					path = i,
					r = cr$estimate,
					p = cr$p.value,
					stringsAsFactors = F),
				stringsAsFactors = F)
}
immCorSiglec15$sign <- ifelse(immCorSiglec15$r > 0,"pos","neg")
immCorSiglec15$absR <- abs(immCorSiglec15$r)
immCorSiglec15$rSeg <- as.character(cut(immCorSiglec15$absR,c(0,0.25,0.5,0.75,1),labels = c("0.25","0.50","0.75","1.00"),include.lowest = T))
immCorSiglec15$pSeg <- as.character(cut(immCorSiglec15$p,c(0,0.001,0.01,0.05,1),labels = c("<0.001","<0.01","<0.05","ns"),include.lowest = T))
immCorSiglec15[nrow(immCorSiglec15),"pSeg"] <- "Not Applicable"

immCorSiglec15$rSeg <- factor(immCorSiglec15$rSeg, levels = c("0.25","0.50","0.75","1.00"))
immCorSiglec15$pSeg <- factor(immCorSiglec15$pSeg, levels = c("<0.001","<0.01","<0.05","Not Applicable","ns"))
immCorSiglec15$sign <- factor(immCorSiglec15$sign, levels = c("pos","neg"))
# 循环计算相关性并绘制右上角
blcaCorSiglec15 <- NULL
for (i in rownames(immPath.score.high)) {
	cr <- cor.test(as.numeric(immPath.score.high[i,]),
			as.numeric(siglec15.high),
			method = "pearson")
		blcaCorSiglec15 <- rbind.data.frame(blcaCorSiglec15,
				data.frame(gene = "riskScore",
					path = i,
					r = cr$estimate,
					p = cr$p.value,
					stringsAsFactors = F),
				stringsAsFactors = F)
}
blcaCorSiglec15$sign <- ifelse(blcaCorSiglec15$r > 0,"pos","neg")
blcaCorSiglec15$absR <- abs(blcaCorSiglec15$r)
blcaCorSiglec15$rSeg <- as.character(cut(blcaCorSiglec15$absR,c(0,0.25,0.5,0.75,1),labels = c("0.25","0.50","0.75","1.00"),include.lowest = T))
blcaCorSiglec15$pSeg <- as.character(cut(blcaCorSiglec15$p,c(0,0.001,0.01,0.05,1),labels = c("<0.001","<0.01","<0.05","ns"),include.lowest = T))
blcaCorSiglec15[nrow(blcaCorSiglec15),"pSeg"] <- "Not Applicable"

blcaCorSiglec15$rSeg <- factor(blcaCorSiglec15$rSeg, levels = c("0.25","0.50","0.75","1.00"))
blcaCorSiglec15$pSeg <- factor(blcaCorSiglec15$pSeg, levels = c("<0.001","<0.01","<0.05","Not Applicable","ns"))
blcaCorSiglec15$sign <- factor(blcaCorSiglec15$sign, levels = c("pos","neg"))

immCorSiglec15$group<-"low"
blcaCorSiglec15$group<-"high"

a<-immCorSiglec15[1:10,c(2,3)]
b<-blcaCorSiglec15[1:10,c(2,3)]
rownames(a)<-a$path
rownames(b)<-b$path

df<-rbind(a$r,b$r)
rownames(df)<-c("low","high")
colnames(df)<-a$path
rownames(df)<-paste("riskScore",rownames(df),sep="-")
data=rbind(max=rep(1,10) , min=rep(-1,10) , df)

rdtable<-paste("GO_radar.input","riskScore","txt",sep=".")
write.table(data,rdtable,quote=F,sep="\t")

library(fmsb)
df<-read.table(rdtable,header=TRUE,sep="\t")
pdfrd=paste("GO_radar","riskScore","pdf",sep=".")
pdf(pdfrd,width=8,height=8)
radarchart(df,            
			axistype = 1,
			pcol = c("#2b8cbe", "#e41a1c"),	cglcol = "grey",
			plty = 1,plwd = 2,
			pty = c(16,18),cglty = 1,cglwd = 0.8, axislabcol = "black",
			vlcex = 1.2, 
			caxislabels = c(-1, -0.5,0,0.5,1));
legend( x =par("usr")[1], y= par("usr")[2], legend = rownames(df[-c(1,2),]), horiz = TRUE,   bty = "n", pch = 20 , col = c("#2b8cbe", "#e41a1c"),   text.col = "black", cex = 1, pt.cex = 1.5 ,xpd=T)
dev.off()

#GSEA
library(org.Hs.eg.db)
library(clusterProfiler)
library(DOSE)
library(topGO)
library(pathview)
library(KEGG.db)
library(enrichplot)
library(limma)
library(dplyr)
library(msigdbr)

expr<-read.table("TCGA_STAD.group.expr.txt",header=TRUE,sep="\t",row.names=1,check.names=F)
risk=read.table("tcga_risk.group.txt", header=T, sep="\t", check.names=F, row.names=1)

exp<-expr
group<-risk
lev<-unique(group$risk)
f<-factor(group$risk,levels=lev)
design<-model.matrix(~0+f)
colnames(design)<-lev
cont.wt<-makeContrasts("high-low",levels=design)
fit<-lmFit(exp,design)
fit2<-contrasts.fit(fit,cont.wt)
fit2<-eBayes(fit2)
DEG<-topTable(fit2,coef=1,n=Inf)
write.table(DEG,file="all.diff.txt",row.names=T,sep="\t",quote=F)

#enrichment
GO_database <- 'org.Hs.eg.db'
KEGG_database <- 'hsa'
#gseKEGG
DEG$gene<-rownames(DEG)
gene <- bitr(DEG$gene,fromType = 'SYMBOL',toType = 'ENTREZID',OrgDb = GO_database)
write.table(gene,"symbol_ENTREZID.txt",quote=F,sep="\t",row.names=F)

DEG$SYMBOL<-DEG$gene
info_merge <- merge(DEG,gene,by='SYMBOL')#合并转换后的基因ID和Log2FoldChange
#rownames(info_merge)<-info_merge$SYMBOL
GSEA_input <- info_merge$logFC
names(GSEA_input) = info_merge$ENTREZID
GSEA_input = sort(GSEA_input, decreasing = TRUE)
GSEA_KEGG <- gseKEGG(GSEA_input, organism = KEGG_database, pvalueCutoff = 1)
saveRDS(GSEA_KEGG,"GSEA_KEGG.rds")
sortGSEA_KEGG<-GSEA_KEGG[order(GSEA_KEGG$enrichmentScore, decreasing=T),]
pdf("gsea.KEGG.pdf",width=7,height=6);
gseaplot2(GSEA_KEGG,1:5,
          title = "",base_size = 14,
          rel_heights = c(1, 0.2, 0.3),subplots = 1:3,
          pvalue_table = FALSE,ES_geom = "line");
dev.off()
write.table(GSEA_KEGG@result,"GSEA_KEGG.result.xls",quote=F,sep="\t")
#gseGO
go2 <- gseGO(
  geneList     = GSEA_input,
  OrgDb        = org.Hs.eg.db,
  ont          = "BP",
  pvalueCutoff = 1,
  verbose      = FALSE
)
saveRDS(go2,"GSEA_GOBP.rds")
#sortGSEA_GOBP<-go2[order(go2$enrichmentScore, decreasing=T),]
pdf("gsea.GOBP.pdf",width=7,height=6);
gseaplot2(go2,1:5,title = "",base_size = 14,rel_heights = c(1, 0.2, 0.3),subplots = 1:3,pvalue_table = FALSE,ES_geom = "line");
dev.off()
write.table(go2@result,"GSEA_GOBP.result.xls",quote=F,sep="\t")

11.Mutation
# BiocManager::install("PoisonAlien/maftools")
library(maftools)
library(tidyverse)
library(dbplyr)
library(ggpubr)
mk<-read.table("MaskedCopyNumberSegment.STAD.txt",header=TRUE,sep="\t")
group<-read.table("tcga_risk.group.txt",header=T,sep="\t",row.names=1,check.names=F)
group<-group[order(group$risk,decreasing=T),]

ov.gistic = readGistic(gisticAllLesionsFile = 'all/all_lesions.conf_90.txt',
		gisticAmpGenesFile = 'all/amp_genes.conf_90.txt', 
		gisticDelGenesFile = 'all/del_genes.conf_90.txt', 
		gisticScoresFile = 'all/scores.gistic', 
		isTCGA = F)
ov.gistic

#genome plot
pdf("genome.plot.pdf",width=10,height=8)
gisticChromPlot(gistic = ov.gistic, ref.build = 'hg38',markBands = "all") ## 参考基因组选hg38
dev.off()

### Bubble plot
pdf("Bubble.plot.pdf",width=10,height=8)
gisticBubblePlot(gistic = ov.gistic)
dev.off()

### oncoplot
pdf("oncoplot.pdf",width=10,height=8)
gisticOncoPlot(ov.gistic,top = 20)
dev.off()

library(TCGAbiolinks)
library(maftools)

query <- GDCquery(
		project = "TCGA-STAD", 
		data.category = "Simple Nucleotide Variation",
		data.type = "Masked Somatic Mutation",
		access = "open"
		)

GDCdownload(query)
maf <- GDCprepare(query)
save(maf,"TCGA-STAD.maf.Rdata")
load("TCGA-STAD.maf.Rdata")
all.lesions = system.file("extdata", "all_lesions.conf_90.txt", package = "maftools")
amp.genes = system.file("extdata", "amp_genes.conf_90.txt", package = "maftools")
del.genes = system.file("extdata", "del_genes.conf_90.txt", package = "maftools")
scores.gis = system.file("extdata", "scores.gistic", package = "maftools")

group<-read.table("../09.Immune_cycle/tcga_risk.group.txt",header=TRUE,sep="\t")
maf$Tumor_Sample_Barcode<-substr(maf$Tumor_Sample_Barcode,1,12)
write.table(maf,file="TCGA-STAD_final.maf", sep = "\t", quote = F,row.names=F)

colnames(group)<-c("Tumor_Sample_Barcode","riskScore","group")
maf1 <- read.maf(maf = maf, clinicalData = group)
pdf("oncoplot.group.pdf", width=12, height=8)
oncoplot(maf = maf1, top = 15, fontSize = 1 ,showTumorSampleBarcodes = F ,
        clinicalFeatures = 'group',removeNonMutated=F,writeMatrix=T,sortByAnnotation = TRUE)
dev.off()

all_mut <- read.maf(
				maf = maf,
				gisticAllLesionsFile = all.lesions,
			    gisticAmpGenesFile = amp.genes,
                gisticDelGenesFile = del.genes,
	            gisticScoresFile = scores.gis,
		        isTCGA = TRUE,
		        verbose = FALSE, 
			    clinicalData = group)


group<-read.table("tcga_risk.group.txt",header=TRUE,sep="\t",row.names=1)
mk<-read.table("MaskedCopyNumberSegment.STAD.txt",header=TRUE,sep="\t")
group<-group[unique(mk$GDC_Aliquot),]

all_mut@clinical.data$cnames<-substr(all_mut@clinical.data$Tumor_Sample_Barcode,1,12)
all_mut@clinical.data<-all_mut@clinical.data[all_mut@clinical.data$cnames %in% rownames(group),]

#TMB
tmb<-read.table("TMB.txt",header=TRUE,sep="\t",row.names=1)
group<-read.table("tcga_risk.group.txt",header=TRUE,sep="\t",row.names=1)
aa<-intersect(rownames(tmb),rownames(group))
tmb<-tmb[aa,,drop=F]
group<-group[aa,]

rt1<-cbind(tmb,group)
rt1$risk<-factor(rt1$risk,levels=c("low","high"))

pdf("vioplot.TMB.pdf",width=5,height=6)
ggplot(rt1, aes(x = risk, y = TMB)) +
labs(y="TMB", x =  NULL) +
geom_boxplot(aes(fill = risk), position = position_dodge(0.6), width = 0.5, outlier.alpha = 1) +
scale_fill_manual(values = c("#2F6DAA","#C45214")) +
theme_classic() + ylab("") + ylim(0,20)+
theme(plot.title = element_text(size = 12,color="black",hjust = 0.5),
axis.text.x = element_text(angle = 45, hjust = 1 ,size=18,color="black"),
axis.text.y = element_text(size=18,color="black"),
panel.grid = element_blank(),
legend.position = "top",
legend.text = element_text(size= 15),
legend.title= element_text(size= 15)) +
stat_compare_means(aes(group=risk),
label = "p.signif",size=7,
method = "wilcox.test",
hide.ns = F)
dev.off()

12.pRRophetic
library(pRRophetic)
library(ggplot2)
library(cowplot)

Sys.setenv(LANGUAGE = "en") #显示英文报错信息
options(stringsAsFactors = FALSE) #禁止chr转成factor
#分组信息
riskFile="tcga_risk.group.txt"
risk=read.table(riskFile, header=T, sep="\t", check.names=F, row.names=1)
rt<- read.table("TCGA_STAD.group.expr.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)
dat<-rt
#药物名字
GCP.drug <- read.table("drug.txt") #如果要例文的两种药物，就换成drug_eg.txt
GCP.drug <- GCP.drug$V1

## 药物敏感性预测和画图
# 自定义足够多的box的颜色，颜色数量至少等于分组数量
jco <- c("#EABF00", "#2874C5", "red")

### 药物敏感性预测 ###、
GCPinfo <- GCP.IC50 <- GCP.expr <- cvOut <- predictedPtype <- predictedBoxdat <- list() # 初始化列表
plotp <- list()

for (drug in GCP.drug) {
  set.seed(1248103) # 因为预测过程默认10-fold CV，所以设置种子以便结果可重复
  cat(drug," starts!\n") # 提示当前药物已开始分析
  # 预测IC50值，采用默认参数，详细可参考??pRRopheticPredict参数列表
  predictedPtype[[drug]] <- pRRopheticPredict(testMatrix = as.matrix(dat[,rownames(risk)]),
                                              drug = drug,
                                              tissueType = "allSolidTumors",
                                              selection = 1) # 1表示若有重复基因取均值处理
  
  if(!all(names(predictedPtype[[drug]])==rownames(risk))) {stop("Name mismatched!\n")} # 若名字不匹配则报错退出
  
  predictedBoxdat[[drug]] <- data.frame("est.ic50"=predictedPtype[[drug]],"ImmClust"=ifelse(risk$risk == "low","low","high"), # 这里我修改了C1和C2的名字
                                        row.names = names(predictedPtype[[drug]])) 
  predictedBoxdat[[drug]]$ImmClust <- factor(predictedBoxdat[[drug]]$ImmClust,levels = c("low","high"),ordered = T) # 把类改成因子变量
  # 绘图
  p <- ggplot(data = predictedBoxdat[[drug]], aes(x=ImmClust, y=est.ic50))
  p <- p + geom_boxplot(aes(fill = ImmClust)) + 
    scale_fill_manual(values = jco[1:length(unique(risk$risk))]) + #自定义box的配色
    theme(legend.position="none") + # 倾斜字体
    theme(axis.text.x = element_text(angle = 45, hjust = 1,size = 16,color="black"),axis.text.y = element_text(size = 16,color="black"),plot.title = element_text(size = 16, hjust = 0.5)) + 
    xlab("") + ylab("Estimated IC50") + stat_compare_means(aes(group=ImmClust),label = "p.signif",size=8,method = "wilcox.test",hide.ns = F) +
    ggtitle(drug) # 补上title
  
  plotp[[drug]] <- p # 保存在列表里供合并图片用
  cat(drug," has been finished!\n") # 提示当前药物已分析结束
}
# 合并图片
#适合展示两种药物
p1 <- plot_grid(plotp[[1]],plotp[[2]],labels = c("A","B"),nrow = 1) # title可以AI下拉到合适位置，就如例文所示
ggsave("boxplot of predicted IC50.pdf", width = 6, height = 5)

# 适合展示多种药物
p2 <- plot_grid(plotlist=plotp[73:84], ncol=6)
ggsave("boxplot of predicted IC50_diff.5.pdf", width = 20, height = 18)

## 检验组间差异
p <- vector()
for (drug in GCP.drug) {
  tmp <- wilcox.test(as.numeric(predictedBoxdat[[drug]][which(predictedBoxdat[[drug]]$ImmClust %in% "low"),"est.ic50"]),
                     as.numeric(predictedBoxdat[[drug]][which(predictedBoxdat[[drug]]$ImmClust %in% "high"),"est.ic50"]))$p.value
  p <- append(p,tmp) # 两组样本秩和检验p值
}
names(p) <- GCP.drug
print(p) #打印p值，因为这里有一个不显著，所以当时没有放在boxplot上，有需要的也可以加在ggplot的title里，或参考FigureYa12box直接画在图上。

#保存到文件
write.table(p,"output_pvalue.txt", quote = F, sep = "\t")
#打开output_pvalue.txt文件，从中挑选合适的药物，把名字写在"drug.txt"文件里，就可以只对这些药物计算和画图了。

13.ConsensusClusterPlus
library(ConsensusClusterPlus)
library(survival)
library(survminer)
library(limma)
library(ggplot2)
library(ggpubr)

riskFile="tcga_risk.group.txt"
data<- read.table("TCGA_STAD.group.expr.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)
genes<-read.table("markers20.txt",header=TRUE,sep="\t")
data<-data[genes$features,]

data2 <- data[apply(data, 1, function(x){sum(is.na(x)) < ncol(data)/2}),]
data2 <- as.matrix(data2)
res <- ConsensusClusterPlus(data2, maxK = 10, reps = 100, pItem = 0.8, pFeature = 1, clusterAlg = "pam", corUse = "complete.obs", seed=1111, distance="pearson", plot="pdf", writeTable=T)

pdf("cluster-consensus.pdf")
icl <- calcICL(res)
dev.off()

#  面积最小值对应K为最佳K
Kvec = 2:10
x1 = 0.1; x2 = 0.9        # threshold defining the intermediate sub-interval
PAC = rep(NA,length(Kvec)) 
names(PAC) = paste("K=",Kvec,sep="")  # from 2 to maxK
for(i in Kvec){
  M = res[[i]]$consensusMatrix
    Fn = ecdf(M[lower.tri(M)])          # M 为计算出共识矩阵
	  PAC[i-1] = Fn(x2) - Fn(x1)
} 
optK = Kvec[which.min(PAC)]  # 理想的K值, K==2
annCol <- data.frame(sample = colnames(data2),results = paste0("C",results[[4]][['consensusClass']]))
head(annCol)
table(annCol$results)
write.table(annCol,"ConsensusClusterPlus.group.txt",quote=F,sep="\t",row.names=F)
rownames(annCol)<-annCol$sample

riskFile="tcga_risk.group.txt"
risk=read.table(riskFile, header=T, sep="\t", check.names=F, row.names=1)
risktime<-read.table("Training_surv.txt",header=T, sep="\t", check.names=F, row.names=1)
risktime<-risktime[rownames(risk),]
colnames(risktime)<-c("fustat","futime")

dat<-cbind(risk[,1:2],group=annCol$results,risktime)
fit <- survfit(Surv(futime, fustat) ~ group, data = dat)
diff=survdiff(Surv(futime, fustat) ~group,data = dat)
pValue=1-pchisq(diff$chisq,df=1)
pValue=signif(pValue,4)
pValue=format(pValue, scientific = TRUE)

saveRDS(fit,"fit.k4.rds")

library(ggsci)
library(scales)
pdf("survplot.k4.pdf",width=7,height=6)
p<-ggsurvplot(fit, # 创建的拟合对象
	data = dat,  # 指定变量数据来源
	conf.int = TRUE, # 显示置信区间
	pval = TRUE, # 添加P值
	risk.table = F, # 绘制累计风险曲线
	legend = c(0.8, 0.8),
	font.legend=10,
	legend.title="Cluster",
	xlab="Time(years)",
	break.time.by = 2,
	surv.median.line = "hv", # 添加中位生存时间线
	#add.all = TRUE, # 添加总患者生存曲线
	cumevents=F)
	#palette = c("#2b8cbe", "#e41a1c"))  # 自定义调色板
print(p, newpage = FALSE)
dev.off()

library(tidyverse)
library(ComplexHeatmap)

#diff
cluFile="ConsensusClusterPlus.group.txt"
data<- read.table("TCGA_STAD.group.expr.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)
Type=read.table(cluFile, header=T, sep="\t", check.names=F, row.names=1)
#clinic
library(limma)
library(pheatmap)
clin<-read.table("TCGA-STAD_cli_input.uniq.txt",header=TRUE,sep="\t",row.names=1,check.names=F)
#clin<-clin[,-c(1:5,8,13)]
cli<-clin
cli<-na.omit(cli)

#model gene
genes<-read.table("markers20.txt",header=TRUE,sep="\t")
exp<-data[genes$features,]
#读取分型的数据
Cluster=read.table(cluFile, header=T, sep="\t", check.names=F, row.names=1)
colnames(Cluster)<-"Cluster"
samSample=intersect(row.names(Cluster), row.names(cli))
cli=cli[samSample,,drop=F]
Cluster=Cluster[samSample,,drop=F]
Type=cbind(Cluster, cli)
Type=Type[order(Type$Cluster),,drop=F]

sigVec=c("Cluster")
for(clinical in colnames(Type[,2:ncol(Type)])){
	data=Type[c("Cluster", clinical)]
	colnames(data)=c("Cluster", "clinical")
	data=data[(data[,"clinical"]!="unknow"),]
	tableStat=table(data)
	stat=chisq.test(tableStat)
	pvalue=stat$p.value
	Sig=ifelse(pvalue<0.001,"***",ifelse(pvalue<0.01,"**",ifelse(pvalue<0.05,"*","")))
	sigVec=c(sigVec, paste0(clinical, Sig))
}
colnames(Type)=sigVec

colorList=list()
bioCol=c("#2b8cbe", "#e41a1c","#ed1299", "#0dbc21", "#246b93", "#cc8e12", "#d561dd", "#6ad157", "#f7aa5d", "#9ed84e", "#39ba30", "#373bbf", "#a1ce4c", "#ef3bb6", "#d66551","#1a918f", "#ddd53e", "#ff66fc", "#2927c4", "#57e559" ,"#8e3af4" ,"#f9a270" ,"#22547f", "#db5e92","#4aef7b", "#e86502", "#99db27", "#e07233", "#8249aa","#cebb10", "#03827f", "#931635", "#ff523f","#edd05e", "#6f25e8", "#0dbc21", "#167275", "#280f7a", "#6373ed", "#5b910f" ,"#7b34c1" ,"#0cf29a" ,"#d80fc1", "#dd27ce", "#07a301", "#391c82", "#2baeb5","#925bea", "#09f9f5",  "#63ff4f")
#bioCol=grDevices::colorRampPalette(c("blue","white","black"))(3)
j=0
for(cli in colnames(Type[,1:ncol(Type)])){
	cliLength=length(levels(factor(Type[,cli])))
	cliCol=bioCol[(j+1):(j+cliLength)]
	j=j+cliLength
	names(cliCol)=levels(factor(Type[,cli]))
	if("unknow" %in% levels(factor(Type[,cli]))){
		cliCol["unknow"]="grey75"
	}
	colorList[[cli]]=cliCol
}
dat<-t(exp)
degs<-data.frame()
for(i in colnames(dat)){
	res<-kruskal.test(dat[,i]~Type$Cluster,dat)
	pvalue=res$p.value
	Sig=ifelse(pvalue<0.001,"***",ifelse(pvalue<0.01,"**",ifelse(pvalue<0.05,"*","")))
	degs=rbind(degs,cbind(id=i,pvalue=pvalue,sig=Sig))	
}
write.table(degs,"degs_genes.txt",quote=F,sep="\t",row.names=F)
rownames(exp)<-paste(degs$id,degs$sig,sep="")

library(pheatmap)
pdf("heatmap.pdf", width=12.5, height=10)
exp1=log2(exp+0.01)
pheatmap(exp1,
	annotation_col=Type,
	annotation_colors = colorList,
	#color = colorRampPalette(c(rep("lightblue",5), "white", rep("#FF4500",5)))(100),
	#color = colorRampPalette(rev(brewer.pal(n = 7, name = "RdYlGn")))(100),
	color = grDevices::colorRampPalette(c("#2EC4B6", "black", "red"))(64),
	cluster_cols =F,
	cluster_rows =T,
	#scale="row",
	show_colnames=F,
	show_rownames=T,
	fontsize=18,
	fontsize_row=18,
	fontsize_col=6)
dev.off()

#PCA
data<- read.table("TCGA_STAD.group.expr.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)
genes<-read.table("markers20.txt",header=TRUE,sep="\t")
data<-data[genes$features,]

data<-t(data)
cluFile="ConsensusClusterPlus.group.txt"
rt=read.table(cluFile, header=T, sep="\t", check.names=F, row.names=1)

Type=rt[,1]
var=colnames(rt)[1]

#PCA分析
data.pca=prcomp(data, scale. = F)
pcaPredict=predict(data.pca)
PCA = data.frame(PC1=pcaPredict[,1], PC2=pcaPredict[,2], Type=Type)

#定义颜色
#col=c("#2b8cbe", "#e41a1c","#0dbc21")
col=c("#F8766D","#7CAE00","#00BFC4","#C77CFF")
if(length(levels(factor(Type)))>2){
	col=rainbow(length(levels(factor(Type))))}

#绘制PCA
outFile="PCA.pdf"
#index<-which(PCA$PC1>80000)
#PCA<-PCA[-index,]
pdf(file=outFile, height=4.5, width=5.5)       #???????????ļ?
p=ggplot(data = PCA, aes(PC1, PC2)) + geom_point(aes(color = Type)) +
	scale_colour_manual(name=var,  values =col)+
	theme_bw()+
	theme(plot.margin=unit(rep(1.5,4),'lines'))+
	theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank())
print(p)
dev.off()

#vln
library(reshape2)
data<- read.table("TCGA_STAD.group.expr.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)
genes<-read.table("markers20.txt",header=TRUE,sep="\t")
data<-data[genes$features,]
data<-t(data)

cluFile="ConsensusClusterPlus.group.txt"
rt=read.table(cluFile, header=T, sep="\t", check.names=F, row.names=1)

data1<-data.frame(cbind(data,group=rt$results))
data1<-melt(data1,id="group")
write.table(data1,"vlnplot.input.txt",quote=F,sep="\t",row.names=F)

pdf("model_genes.pdf",width=10,height=6)
ggplot(data1, aes(x = variable, y = value)) +
labs(y=NULL, x =  NULL) +
geom_boxplot(aes(fill = group), position = position_dodge(0.5), width = 0.5, outlier.alpha = 0) +
scale_fill_manual(values = c("#F8766D","#7CAE00","#00BFC4","#C77CFF")) + ylim(0,250) +
theme_bw() +
theme(plot.title = element_text(size = 12,color="black",hjust = 0.5),
	axis.text.x = element_text(angle = 45, hjust = 1 ,size=18,color="black"),axis.text.y = element_text(size=15,color="black"),
	panel.grid = element_blank(),
	legend.position = "top",
	legend.text = element_text(size= 15),
	legend.title= element_text(size= 15)) +
	stat_compare_means(aes(group =  group),
	label = "p.signif",
	method = "kruskal.test", symnum.args=list(cutpoints = c(0, 0.001, 0.01, 0.05, 1),symbols = c("***", "**", "*", "ns")),
	hide.ns = F,size=5)
dev.off()

#14.scRNA
library(Seurat)
library(data.table)
library(tidyverse)
library(ggthemes)
library(ggrepel)
library(harmony)
library(patchwork)
library(tidyr)
library(cowplot)
library(dplyr)
library(ggplot2)
all<-read.table("GSE206785_scgex.txt",header=TRUE,sep=",",row.names=1,check.names=F)
all<-t(all)
sce <- CreateSeuratObject(counts = all, assay= 'RNA', project = "10X_RNA", min.cells = 3, min.features = 50)
meta<-read.table("GSE206785_metadata.txt",header=TRUE,sep="\t",check.names=F)

scelist <- SplitObject(sce, split.by = "stim")
for(i in 1:length(scelist)){
	sc <- scelist[[i]]
# 计算线粒体比例
		sc[["mt_percent"]] <- PercentageFeatureSet(sc, pattern = "^MT-")
# 计算红细胞比例
		HB_genes <- c("HBA1","HBA2","HBB","HBD","HBE1","HBG1","HBG2","HBM","HBQ1","HBZ")
		HB_m <- match(HB_genes, rownames(sc@assays$RNA))
		HB_genes <- rownames(sc@assays$RNA)[HB_m] 
		HB_genes <- HB_genes[!is.na(HB_genes)] 
		sc[["HB_percent"]] <- PercentageFeatureSet(sc, features=HB_genes) 
# 将sc赋值给scRNAlist[[i]]
		scelist[[i]] <- sc
# 删除sc
		rm(sc)
}
violin_before <- list()
for(i in 1:12){
	violin_before[[i]] <- VlnPlot(scelist[[i]],features = c("nFeature_RNA", "nCount_RNA", "mt_percent","HB_percent"), pt.size = 0.01, ncol = 4) 
}
# 合并图片
violin_before_merge <- CombinePlots(plots = violin_before,nrow=12,legend='none')
# 保存图片
ggsave("violin_before_merge1-12.pdf", plot = violin_before_merge, width = 15, height =30,limitsize = FALSE)
sce.all <- merge(scelist[[1]],y= scelist[ -1 ])

# 查看数据
head(sce.all@meta.data, 10)
pdf("VlnPlot.all.pdf")
VlnPlot(combined, features = c("nFeature_RNA", "nCount_RNA", "mt_percent"), ncol = 3,raster=FALSE)
dev.off()
pdf("FeatureScatter.pdf")
FeatureScatter(sce.all, feature1 = "nCount_RNA", feature2 = "nFeature_RNA" , group.by = "stim")
dev.off()

sce.all <- NormalizeData(sce.all)
sce.all <- FindVariableFeatures(sce.all)
# Identify the 10 most highly variable genes
top10 <- head(VariableFeatures(sce.all), 10)

# plot variable features with and without labels
plot1 <- VariableFeaturePlot(sce.all)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
pdf("variable.features.pdf",width=14,height=5)
plot1 + plot2
dev.off()

#3. PCA
sce.all <- ScaleData(sce.all)
sce.all <- RunPCA(sce.all, features = VariableFeatures(sce.all))
# 应该选多少个主成分进行后续分析
pdf("ElbowPlot.pdf")
ElbowPlot(combined)
dev.off()
#4.harmony和UMAP
sce.all <- RunHarmony(sce.all, group.by.vars="stim")
pdf("DimPlot.harmony.pdf",width=13,height=8)
p1 <- DimPlot(object = sce.all, reduction = "harmony", pt.size = .1, group.by = "stim",raster=FALSE) + theme(axis.text.x = element_text(size=16),axis.text.y = element_text(size=16),axis.title = element_text(size = 20),legend.text=element_text(size=15,color="black"));
p1
dev.off()
pdf("VlnPlot.harmony.pdf",width=18,height=8)
p2 <- VlnPlot(object = sce.all, features = "harmony_1", group.by = "stim", pt.size = .1) + theme(axis.text.x = element_text(size=16),axis.text.y = element_text(size=16),axis.title = element_text(size = 20),legend.text=element_text(size=15,color="black")) + xlab("");
p2
dev.off()
pdf("pca.harmony.pdf",width=14,height=5)
plot_grid(p1,p2)
dev.off()
names(sce.all@reductions)
## [1] "pca"     "harmony"
sce.all <- RunUMAP(sce.all,  dims = 1:30, reduction = "harmony")
sce.all <- FindNeighbors(sce.all,reduction = "harmony",dims = 1:30)
sce.all <- FindClusters(sce.all, resolution = 0.5) #分辨率

pdf("umap.pdf",width=6,height=4)
DimPlot(sce.all,reduction = "umap",label=T,raster=FALSE)
dev.off()

sce.all.markers <- FindAllMarkers(sce.all, only.pos = TRUE, min.pct = 0.1, logfc.threshold = 0.3)
write.table(sce.all.markers,"sce.all.diff.xls",quote=F,sep="\t",row.names=F)

new.cluster.ids <- c("T cells","T cells","Plasma cells","Fibroblasts","Epithelial cells","B cells","Myeloid cells","Myeloid cells","Fibroblasts","EC","NK","Mural cells","T cells","Plasma cells","B cells","Mast cells","Fibroblasts","EC","Glial cells","B cells","Fibroblasts","Epithelial cells")
names(new.cluster.ids) <- levels(sce.all)
combined <- RenameIdents(sce.all, new.cluster.ids)

#percent
df1<-table(combined@active.ident,combined$batch)
df1<-prop.table(df1,2)
df1<-as.data.frame(df1)
colnames(df1)<-c("Type","batch","Percent")
df1$batch<-factor(df1$batch,levels=c("Normal","Tumor"))

pdf("percent_barplot.batch.pdf",width=4,height=4)
ggplot(data = df1,aes(x = batch, y = Percent,fill=Type)) +
geom_bar(stat = 'identity') + labs(x="") +
scale_fill_manual(values=fill.colors) +
theme_bw() +
theme(legend.title = element_blank(),axis.text.x=element_text(size=9.5,color="black",hjust=1,vjust=1,angle=45),axis.text.y = element_text(size=12,color="black"))
dev.off()

#15.T sub
TC<-subset(combined,idents=c("T cells"))
TC <- ScaleData(TC) 
TC <- RunPCA(TC, features = VariableFeatures(object = TC), npcs = 50)   
TC <- FindNeighbors(TC, reduction = "harmony", dims = 1:30) 
TC <- FindClusters(TC, resolution = 0.6)
TC <- RunUMAP(TC,reduction = "harmony",dims = 1:20)

Idents(TC)<-"seurat_clusters"
pdf("umap.pdf",width=10,height=8);
DimPlot(TC, reduction = "umap",label=T,label.size=10,pt.size = 0.8 ,cols=fill.colors) + theme(axis.text.x = element_text(size=25),axis.text.y = element_text(size=25),axis.title = element_text(size = 25),legend.text=element_text(size=30,color="black"));
dev.off()
pdf("umap.batch.pdf",width=11,height=5)
DimPlot(TC, reduction = "umap",label=T,label.size=7,pt.size = 0.8,split.by = "batch",cols=fill.colors) + theme(axis.title = element_text(size = 20), axis.text.x = element_text(size=20),axis.text.y = element_text(size=20),legend.text=element_text(size=25,color="black"))
dev.off()

T.markers <- FindAllMarkers(TC, only.pos = TRUE, min.pct = 0.1, logfc.threshold = 0.25)
top10 <- T.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
pdf("DoHeatmap.pdf",width=15,height=20)
DoHeatmap(TC, features = top10$gene) + NoLegend()
dev.off()
write.table(T.markers,"T.markers.xls",quote=F,sep="\t")
saveRDS(TC,"TC.rds")

#dotplot
top5 <- T.markers %>% group_by(cluster) %>% top_n(n = 5, wt = avg_log2FC)
pdf("Dotplot.top5.pdf",width=12,height=6)
DotPlot(TC,features=top5$gene) + coord_flip()
dev.off()
pdf("celltype1.pdf",width=20,height=14)
VlnPlot(TC,features=c("CD3D","CD4","SELL","CCR7","IL7R","CTLA4","FOXP3","CD8A","JCHAIN","VCAM1","CST3"))
dev.off()

genes<-c("CD3D","CD4","SELL","CCR7","CD8A","GZMK","GZMA","KRT18")
pdf("top1-vln.new.pdf",width=8,height=8);
VlnPlot(TC, genes, stack =T,flip=T) + xlab("") + ylab("") + theme_classic() + theme(legend.title = element_blank(),axis.text.x=element_text(size=18,color="black",angle=45,vjust=1,hjust=1),axis.text.y=element_text(size=18,color="black"),axis.title=element_text(size=19),legend.text=element_text(size=21))
dev.off()

pdf("DoHeatmap.TC.pdf",width=15,height=12);
DoHeatmap(TC, features = top10$gene,label=T,group.colors = fill.colors) + theme(axis.text.y = element_text(size=16,color="black"),legend.text=element_text(size=22,color="black"),legend.key.size=unit(45,"pt"), legend.title=element_blank()) + scale_fill_gradientn(colors = c("navy","white","firebrick3"));
dev.off()

#GO
library("clusterProfiler")
library("org.Hs.eg.db")
library("enrichplot")
library(ggalluvial)

group_g <- TC.cell.markers[,c(6,7)]
colnames(group_g) <- c("group","gene")

tmp <- bitr(group_g$gene, fromType="ALIAS",toType="ENTREZID",OrgDb="org.Hs.eg.db")
de_gene_clusters=merge(tmp,group_g,by.x='ALIAS',by.y='gene')
table(de_gene_clusters$group)

write.table(de_gene_clusters,"de_gene_clusters.alpha.txt",quote=F,sep="\t")
formula_res <- compareCluster(
		ENTREZID~group,
		data=de_gene_clusters,
		fun="enrichGO",
		OrgDb="org.Hs.eg.db",
		ont          = "BP",
		pAdjustMethod = "BH",
		pvalueCutoff  = 0.05,
		qvalueCutoff  = 1
		)
lineage1_ego <- clusterProfiler::simplify(
		formula_res,
		cutoff=0.5,
		by="p.adjust",
		select_fun=min
		)
pdf("GO.TC.simplified.pdf",width=18,height=12)
p<-dotplot(lineage1_ego, showCategory=5,label_format = function(x) stringr::str_wrap(x, width=100))
p+theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1,size=20),axis.text.y = element_text(size=18)) + xlab("")
dev.off()

write.table(formula_res@compareClusterResult,file="GO.xls",sep="\t",quote=F,row.names = F)
write.table(lineage1_ego@compareClusterResult,file="GO_simplified.xls",sep="\t",quote=F,row.names = F)

#16.cellchat
library(CellChat)
library(ggplot2)
library(ggalluvial)
library(svglite)
library(Seurat)
library(mindr)

combined<-readRDS("../../combined.cell.rds")
#combined@active.ident<-factor(combined@active.ident,levels=names(sort(table(combined@active.ident),decreasing=T)))

combined$celltype<-combined@active.ident
#Normal
Normal<-subset(combined,batch=="Normal")
#tumor
Tumor<-subset(combined,batch=="Tumor")
#创建一个Cell Chat对象
cellchat <- createCellChat(combined@assays$RNA@data)
#create a dataframe consisting of the cell labels
identity = data.frame(labels =combined@active.ident, row.names = names(combined@active.ident))
#identity<-read.table("T_SMC.meta.txt",header=TRUE,sep="\t",row.names=1)

cellchat <- createCellChat(Normal@assays$RNA@data)
identity = data.frame(labels =Normal@active.ident, row.names = names(Normal@active.ident))

cellchat <- createCellChat(Tumor@assays$RNA@data)
identity = data.frame(labels =Tumor@active.ident, row.names = names(Tumor@active.ident))

#把metadata信息加到CellChat对象中
cellchat <- addMeta(cellchat, meta = identity, meta.name = "labels")
cellchat <- setIdent(cellchat, ident.use = "labels") # set "labels" as default cell identity
levels(cellchat@idents) # show factor levels of the cell labels

groupSize <- as.numeric(table(cellchat@idents)) # number of cells in each cell group

#导入配受体数据库
CellChatDB <- CellChatDB.human

CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling") # use Secreted Signaling for cell-cell communication analysis
cellchat@DB <- CellChatDB.use # set the used database in the object

#预处理表达数据以进行细胞间相互作用分析
cellchat <- subsetData(cellchat) # subset the expression data of signaling genes for saving computation cost
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- projectData(cellchat, PPI.human)

#推断细胞间相互作用网络与分析
cellchat <- computeCommunProb(cellchat)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)

################ plot #####################
pathway<-cellchat@netP$pathways
cellchat <- netAnalysis_computeCentrality(cellchat)
saveRDS(cellchat,"cellchat_Normal.rds")
saveRDS(cellchat,"cellchat_Tumor.rds")
vertex.receiver = seq(1,10) # a numeric vector

mat <- cellchat@net$weight
pdf("celltype.netVisual_circle.pdf",width=10,height=8)
par(mfrow = c(2,4), xpd=TRUE)
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i])
}
dev.off()

#cellphonedb
library(Seurat)
library(dplyr)
library(psych)
library(qgraph)
library(igraph)
library(tidyverse)
library(ktplots)
library(SingleCellExperiment)
library(reticulate)
combined<-readRDS("combined.cell.rds")
combined$celltype<-combined@active.ident
counts <- as.matrix(combined@assays$RNA@data)

meta_data <- cbind(ID=rownames(combined@meta.data), combined@meta.data[,'celltype', drop=F]) 
meta_data <- as.matrix(meta_data)
meta_data[is.na(meta_data)] = "Unkown"

sce <- SingleCellExperiment(assays = list(counts = counts),colData = meta_data)

pvals <- read.table("statistical_analysis_pvalues_combined.txt",header=TRUE,sep="\t", check.names = FALSE)
means <- read.delim("statistical_analysis_means_combined.txt", check.names = FALSE)

mypvals <- read.table("statistical_analysis_pvalues_combined.txt",header=TRUE,sep="\t", check.names = FALSE)
mymeans <- read.delim("statistical_analysis_means_combined.txt", check.names = FALSE)
##对数据过滤，至少有一个受配体对pvals小于0.05才被保留
logi <- apply(mypvals[,5:ncol(mypvals)]<0.05, 1, sum) 
choose_pvalues <- mypvals[logi>=1,]

# 去掉空值
logi1 <- choose_pvalues$gene_a != ""
logi2 <- choose_pvalues$gene_b != ""
logi <- logi1 & logi2
choose_pvalues <- choose_pvalues[logi,]
#同样条件过滤meanS
choose_means <- mymeans[mymeans$id_cp_interaction %in% choose_pvalues$id_cp_interaction,]

##示例数据取前50行
choose_means <-choose_means[1:20,]
choose_pvalues <- choose_pvalues[1:20,]

library(tidyverse)
meansdf <- choose_means %>% reshape2::melt()
meansdf <- data.frame(interacting_pair = paste0(meansdf$gene_a,"_",meansdf$gene_b),
		CC = meansdf$variable,
		means = meansdf$value)
pvalsdf <- choose_pvalues %>% reshape2::melt()
pvalsdf <- data.frame(interacting_pair = paste0(pvalsdf$gene_a,"_",pvalsdf$gene_b),
		CC = pvalsdf$variable,
		pvals = pvalsdf$value)
# 合并p值和mean文件
pvalsdf$joinlab<- paste0(pvalsdf$interacting_pair,"_",pvalsdf$CC)
meansdf$joinlab<- paste0(meansdf$interacting_pair,"_",meansdf$CC)
pldf <- merge(pvalsdf,meansdf,by = "joinlab")
pldf1<-pldf[pldf$pvals<0.05,]
pdf("plot_cpdb_cell_cell_combined.test.pdf",width=12,height=14)
ggplot(data = pldf1, aes(x = CC.x, y = interacting_pair.x)) +
geom_point(aes(size = -log10(pvals+0.001), fill = log2(means)), 
		shape = 21, color = 'black', stroke = 1) +
labs(x = 'cell', y = 'interacting_pair.x') +
scale_fill_gradient2(low = '#08519c', mid = 'white', high = 'red',limits = c(-5, 5),name = 'log2(means)',na.value = '#08519c') +
theme(strip.background = element_blank(),strip.text.x = element_text(family = 'sans', size = 15),
		panel.background = element_rect(fill = 'white'),
		panel.grid = element_blank(),
		panel.border = element_rect(fill = NA, color = 'gray', linewidth = 2),
		axis.title.x = element_text(family = 'sans', face = 'bold', size = 15),
		axis.text = element_text(family = 'sans', colour = 'black'),
		axis.ticks = element_line(linewidth = 1))+
theme(axis.text.x = element_text(angle = -45,hjust = -0.1,vjust = 0.8))
dev.off()

#17.monocle
library(monocle)
library(tidyverse)
library(Seurat)
library(cowplot)
library(dplyr)
library(ggplot2)

options(stringsAsFactors = F)

TC<-readRDS("TC.celltype.rds")
TC$celltype<-TC@active.ident

monocle.matrix=as.matrix(TC@assays$RNA@counts)
monocle.matrix=cbind(id=row.names(monocle.matrix),monocle.matrix)
monocle.sample=as.matrix(TC@meta.data)
monocle.sample=cbind(id=row.names(monocle.sample),monocle.sample)
monocle.geneAnn=data.frame(gene_short_name = row.names(monocle.matrix), row.names = row.names(monocle.matrix))
monocle.geneAnn=cbind(id=row.names(monocle.geneAnn),monocle.geneAnn)
#将Seurat结果转换为monocle需要的细胞矩阵，细胞注释表和基因注释表表
#monocle.matrix<-monocle.matrix[,-1]
data <- as(as.matrix(TC@assays$RNA@counts), 'sparseMatrix')
monocle.sample<-data.frame(monocle.sample)
pd<-new("AnnotatedDataFrame", data = monocle.sample)
fd<-new("AnnotatedDataFrame", data = monocle.geneAnn)
cds <- newCellDataSet(data, phenoData = pd, featureData = fd)

#--------------------------------diff gene------------------------------
saveRDS(cds,"startcds.rds")
cds<-readRDS("startcds.rds")
pData(cds)$celltype <- TC@active.ident
#伪时间分析流程
cds <- estimateSizeFactors(cds)
cds <- estimateDispersions(cds)
cds <- detectGenes(cds, min_expr=0.1)

#----------------------findallmarker--------------
TC.markers<-readRDS("TC.cell.markers.rds")
ordering_genes<-TC.markers$gene
#标记用来排序的基因
cds <- setOrderingFilter(cds, ordering_genes)
#推算轨迹分支 
cds <- reduceDimension(cds, max_components = 2, method='DDRTree')
cds <- orderCells(cds)
pdf(file="cluster.trajectory.pdf",width=6.5,height=6)
plot_cell_trajectory(cds, color_by = "seurat_clusters")
dev.off()
pdf(file="cellType.trajectory.pdf",width=6.5,height=6)
plot_cell_trajectory(cds,color_by = "celltype")
dev.off()
pdf(file="cellType2.trajectory.pdf",width=20,height=4)
p<-plot_cell_trajectory(cds, color_by = "celltype")
p + facet_grid(.~celltype, scale='free')
dev.off()
pdf(file="State.trajectory.pdf",width=6.5,height=6)
plot_cell_trajectory(cds, color_by = "State")
dev.off()
pdf(file="Pseudotime.trajectory.pdf",width=6.5,height=6)
plot_cell_trajectory(cds, color_by = "Pseudotime")
dev.off()

genes<-read.table("markers20.txt",header=T)
model<-intersect(genes$features,rownames(cds) )

p <- plot_genes_in_pseudotime(cds[model,], color_by="batch",min_expr=0.5, ncol = 4)
ggsave("model-Genes_Jitterplot.batch.pdf", plot = p, width = 9, height = 5)
p <- plot_genes_in_pseudotime(cds[model,], color_by="celltype",min_expr=0.5, ncol = 4)
ggsave("model-Genes_Jitterplot.celltype.pdf", plot = p, width = 9, height = 5)

#18.expr
genes<-read.table(、markers20.txt",header=TRUE)
feature<-genes$features
g<-intersect(rownames(combined),feature)

combined <- AddModuleScore(object = combined,list(feature))
pdf("FeaturePlot.model_genes.pdf",width=14,height=16);
FeaturePlot(combined,features = feature, cols =c("lightgrey", "#ff0000", "red"),order=T,ncol=4,raster=FALSE) + theme(axis.title = element_text(size = 20), axis.text.x = element_text(size=20),axis.text.y = element_text(size=20));
dev.off()


