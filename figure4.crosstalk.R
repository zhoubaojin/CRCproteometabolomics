library(tidyverse)
library(openxlsx)
library(readxl)
library(psych)
library(pheatmap)



sample <- read.xlsx("../../manuascript/supplementary/TableS1.sample.information.xlsx",sheet = "MSinjection") 
sample.dis <- sample %>% filter(Batch == "Discovery cohort")
#sample.val <- sample %>% filter(Batch == "Validation cohort")


col.class <- c("#78A9CD","#F8AB61","#C93735")
names(col.class) <- c("HC","UC","CRC")

sample.noqc <- sample.dis %>% filter(Group != "QC")

#-------------------------
#
# cross study
# part 1. correlation protein and plasma
# part 2. pathway
#
#-------------------------



file.pro <- read_excel("../../manuascript/supplementary/TableS2.proteome.xlsx",sheet = "NormIntensity",skip = 1) 
df.q.pro <- file.pro %>% 
  gather(Sample,int,-ID,-genename)  %>% 
  inner_join(sample.noqc,by = "Sample")


file.met <- read_delim("../../raw/metabolome/serum_308-metabolomics-report/data/3.MetaboliteQuantification/combine.intensity.xls")



id.met <- file.met %>% select(ID:MS1keggID) %>%filter(IsMS2ident == 1)

df.q.met <- file.met %>% 
  #group_by(MS2Metabolite) %>% top_n(n=1 ,wt = ID) %>% 
  select(ID,MS1keggID:ncol(file.met)) %>% select(-MS1keggID) %>% 
  gather(Sample,int,-ID) %>% 
  inner_join(sample.noqc)










sig.pro <- read.xlsx("../../manuascript/supplementary/TableS2.proteome.xlsx",sheet = "DEP")
sig.met <- read.xlsx("../../manuascript/supplementary/TableS3.metabolite.xlsx",sheet = "DEM")




sig.source <- read.xlsx("../../manuascript/supplementary/TableS1.sample.information.xlsx",sheet = "discovery") %>% 
  mutate(ID = "Age",genename = "Age",int = Age) %>% 
  select(ID,genename,int,Sample,Group) 




#----------------------------------------------------
# part 1. correlation of sig metaboltie and proteome
#----------------------------------------------------
cor.out.1<- data.frame()
for(g in unique(sig.pro$genename)) {
  message(g)
  to.cor <- df.q.pro %>% filter(genename == g) %>% 
    mutate(x = log2(int)) %>% select(-int) %>% 
    left_join(sig.source,by = "sample") %>% mutate( y = int)
  
  
  r <- cor(to.cor$x, to.cor$y, method = "spearman")
  p <- cor.test(to.cor$x, to.cor$y, method = "spearman")$p.value
  pp <- scales::scientific(p)
  df.cor <- data.frame(source = "Age",target = g,cor = r,pvalue = p)
  cor.out.1 <- cor.out.1 %>% bind_rows(df.cor)
}
cor.out.1$qvalue <- p.adjust(cor.out.1$pvalue,method = "BH",n = nrow(cor.out.1))

cor.out.2<- data.frame()
for(i in 1: nrow(sig.met)) {
  
  g <- sig.met$ID[i]
  m <- sig.met$MS2Metabolite[i]
  to.cor <- df.q.met %>% filter(ID == g) %>% 
    mutate(x = log2(int)) %>% select(-int) %>% 
    left_join(sig.source,by = "sample") %>% mutate( y = int)
  

  r <- cor(to.cor$x, to.cor$y, method = "spearman")
  p <- cor.test(to.cor$x, to.cor$y, method = "spearman")$p.value
  pp <- scales::scientific(p)
  df.cor <- data.frame(source = "Age",target = m,cor = r,pvalue = p)
  cor.out.2 <- cor.out.2 %>% bind_rows(df.cor)
}
cor.out.2$qvalue <- p.adjust(cor.out.2$pvalue,method = "BH",n = nrow(cor.out.2))




cor.out <- data.frame()
for(g in unique(sig.pro$genename)) {
  message(g)
  df.target <- df.q.pro %>% filter(genename == g) %>% 
    mutate(x = log2(int)) %>% select(-int)

  for(m in unique(sig.met$ID)){
    
    df.source <- sig.met %>% filter(ID == m ) %>% 
      left_join(df.q.met) %>% 
      mutate(y= log2(int)) %>% select(-int)
    met <- df.source %>% group_by(MS2Metabolite) %>% summarise() %>% as.character()
    to.cor <- df.target %>% inner_join(df.source,by = "sample")  %>% 
      left_join(sample,by = "sample")
    
    r <- cor(to.cor$x, to.cor$y, method = "spearman")
    p <- cor.test(to.cor$x, to.cor$y, method = "spearman")$p.value
    pp <- scales::scientific(p)
    df.cor <- data.frame(source = g,target = met,cor = r,pvalue = p)
    cor.out <- cor.out %>% bind_rows(df.cor)
    
    # if(p < 0.001) {
    # plot <- ggplot(to.cor,aes(x,y)) +
    #   geom_point(aes(col = group)) +
    #   geom_smooth(method = "lm") +
    #   annotate(geom = "text", x = min(to.cor$x), y = max(to.cor$y),label = paste0("p = ", pp),hjust = 0) +
    #   annotate(geom = "text", x = min(to.cor$x), y = max(to.cor$y) -( max(to.cor$y) - min(to.cor$y)) * 0.1,label = paste0("r = ", round(r,3)),hjust = 0) +
    #   theme_bw()  +
    #   scale_color_manual(values = col.class) +
    #   labs(x = g,y=met,col = "") +
    #   theme(legend.position = "top")
    # 
    # out.m <- str_replace_all(m,"\\/","_")
    # ggsave(plot,file = paste0("../result/3.omics/",g,"-vs-",out.m,".png"),width = 2.5,height = 3)
    # }
  }
  
}



cor.out$qvalue <- p.adjust(cor.out$pvalue,method = "BH",n = nrow(cor.out))


wb <- createWorkbook()
addWorksheet(wb,"inter")
writeDataTable(wb,"inter",cor.out) 
addWorksheet(wb,"age-pro")
writeDataTable(wb,"age-pro",cor.out.1) 
addWorksheet(wb,"age-met")
writeDataTable(wb,"age-met",cor.out.2) 
saveWorkbook(wb,file = "../result/3.omics/corr.xlsx",overwrite = T)



cor.out.age <- cor.out.1 %>% mutate(type = "Proteins ~ Age") %>% 
  bind_rows(cor.out.2) %>% mutate(type = if_else(is.na(type),"Metabolites ~ Age",type))

ggplot(cor.out.age,aes(y= log10(qvalue),fill = type)) +
  geom_histogram(data = cor.out,aes(y= log10(qvalue),fill = source),bins = 100,color = "white",alpha = 0.2)+
  geom_histogram(position = "identity",col = "black",alpha = 0.5,bins = 100) +
  geom_hline(yintercept = min(log10(cor.out.1$qvalue)),lty = 3 )+
  annotate(geom = "text",x = 15,y = -1.5, label = "Max age-correlated:\nAge~F7 adj.pvalue = 0.0048",hjust = 0) +
  scale_x_continuous(position = "top") +
  scale_y_continuous(labels = abs) +
  labs(x = "Correlated-pairs count",y = "-log10(adj.pvalue)")+
  theme_classic()+
  theme(legend.position = "none") 

ggsave("../result/3.omics/cor.stat.png",width = 3,height = 6)

min(cor.out.1$qvalue)

cor.out <- read.xlsx("../result/3.omics/corr.xlsx",sheet = "inter")
cor.filter <- cor.out %>% filter(qvalue < 0.001) #%>% filter(abs(cor) >0.3)

cor.pro <- cor.filter %>% mutate(genename = source) %>% 
  group_by(genename) %>% summarise() %>% 
  left_join(sig.pro) %>% 
  left_join(df.q.pro) %>% mutate(feature = genename) %>% 
  select(feature,sample,int) %>% spread(sample,int)

cor.met <- cor.filter %>% mutate(MS2Metabolite = target) %>% 
  group_by(MS2Metabolite) %>% summarise() %>% 
  left_join(sig.met) %>% 
  left_join(df.q.met) %>% mutate(feature = MS2Metabolite) %>% 
  group_by(feature) %>% top_n(n =1 ,wt = ID) %>% 
  select(feature,sample,int) %>% spread(sample,int)



# re correlation for heatmap
cor.matrix <- cor.pro %>% bind_rows(cor.met) %>% 
  gather(sample,int,-feature) %>% spread(feature,int) %>% select(-sample)  %>% 
  log2()

to.cor <- cor(cor.matrix,method = "spearman" ) %>% as.data.frame()
to.cor.p <- corr.test(cor.matrix,cor.matrix,method = "spearman",adjust = "BH",ci = F)$p.adj %>% 
  as.data.frame()

df.cor <- to.cor %>% select(cor.filter$source) %>%  
  bind_cols(data.frame(feature = row.names(to.cor))) %>% 
  filter(feature %in% cor.filter$target)

df.cor.p <- to.cor.p %>% select(cor.filter$source) %>%  
  bind_cols(data.frame(feature = row.names(to.cor.p))) %>% 
  filter(feature %in% cor.filter$target)



to.heat <- df.cor %>% select(-feature) %>% as.data.frame()
row.names(to.heat) <- df.cor$feature

to.heat.la <- df.cor.p %>%  select(-feature) %>% as.data.frame()
row.names(to.heat.la) <- df.cor$feature


annot.pro <- sig.pro %>% 
  mutate(Regulated = regulated) %>% 
  select(Regulated) %>% as.data.frame()
row.names(annot.pro) <- sig.pro$genename


to.annot <- sig.met %>% filter(MS2Metabolite %in% row.names(to.heat)) %>% 
  mutate(Class = MS2superclass,Regulated = regulated) %>% 
  select(MS2Metabolite,Class,Regulated)%>% as.data.frame()
annot.met <- to.annot %>% select(-MS2Metabolite)
row.names(annot.met ) <- to.annot$MS2Metabolite


col.heat <- colorRampPalette(c("blue","white","red"))(200)
col.regulated <- c("red3","steelblue3")
names(col.regulated) <- c("up","down")

col.met <- brewer.pal(9,"Paired")
names(col.met) <- unique(sig.met$MS2superclass)





p <- pheatmap::pheatmap(to.heat,clustering_method = "average",
                        annotation_colors = list(Regulated = col.regulated,
                                                 Class = col.met),
                        color = col.heat,
                        annotation_names_col = F,
                        annotation_names_row = F,
                        annotation_row = annot.met,
                        annotation_col = annot.pro,
                        cluster_rows = T,
                        display_numbers = ifelse(to.heat.la < 0.001,"***",
                                                 ifelse(to.heat.la < 0.01,"**",
                                                        ifelse(to.heat.la < 0.05,"*",""))),
                        fontsize_number = 5)

pp <- ggplotify::as.ggplot(p)
ggsave("../result/3.omics/cor.matrix.png",width = 18,height = 12)





#----------------------------------------------------
# part 2. pathway
#----------------------------------------------------

kegg <- readRDS("D:/software/metabolite/MS1/KEGG/V114/kegg.compound2pathway.Rda") 
c2p <- kegg$compound %>% filter(kingdom == "animal")


fun.pro <- sig.pro %>% mutate(term = kegg_pathway) %>% 
  separate_rows(term,sep = ";") %>% 
  filter(!is.na(term)) %>%
  group_by(term) %>% summarise(Feature = paste0(genename,collapse = ";"),num.target =n()) %>% 
  separate(term, into = c("l1","l2","l3"),sep = "\\|\\|") %>% separate(l3,into = c("termid","term"),sep=  "::") %>% 
  mutate(Type = "Proteome")



fun.met <- sig.met %>% mutate(compound = MS2kegg) %>% 
  filter(!is.na(compound)) %>% 
  filter(compound != "null") %>% 
  separate_rows(compound,sep = ";") %>% 
  group_by(compound,ID) %>% summarise() %>% ungroup() %>% 
  group_by(compound) %>% summarise(num.feature = n(),feature = paste(ID,collapse = ";")) %>% ungroup() %>% 
  left_join(c2p) %>% filter(!is.na(term)) %>% 
  group_by(level1,level2,termid,term ) %>% summarise(num.target = n(),Feature = paste0(feature,collapse = ";")) %>% 
  mutate(Type = "metabolome")




# both
fun.both <- fun.pro %>% bind_rows(fun.met) %>% 
  group_by(term)%>% summarise(n=n())  %>% ungroup() %>% 
  filter(n >1)  %>% 
  filter(term != "Pathogenic Escherichia coli infection") %>% 
  filter(term != "Lipid and atherosclerosis") %>% 
  filter(term != "Diabetic cardiomyopathy") 


## correlation
p2g <- fun.both %>% left_join(fun.pro) %>% 
  separate_rows(Feature,sep = ";") %>% 
  mutate(source = term,target = Feature )%>% 
  group_by(source,target) %>% summarise() %>% ungroup()
p2m <-  fun.both %>% left_join(fun.met) %>% 
  separate_rows(Feature,sep = ";") %>% 
  mutate(source = term,target = Feature )%>% 
  group_by(source,target) %>% summarise() %>% ungroup()




## linkET
to.g <- df.q.pro %>% filter(genename %in% p2g$target) %>% 
  mutate(log = log10(int)) %>% select(Sample,genename,log) %>% spread(genename,log) 

to.m <- df.q.met %>% filter(ID %in% p2m$target) %>% 
  left_join(sig.met,by = "ID") %>% 
  mutate(log = log10(int)) %>% select(MS2Metabolite,Sample,log) %>% spread(MS2Metabolite,log)



sort.g <- sig.pro %>% filter(genename %in% p2g$target) 
sort.m <- sig.met %>% filter(ID %in% p2m$target) %>% 
  arrange(regulated,MS2superclass,MS2class,MS2Metabolite)

to.plot <- to.g %>% left_join(to.m) %>% 
  select(sort.g$genename,sort.m$MS2Metabolite) 



linkp2g <- p2g %>% left_join(sig.pro,by = c("target" = "genename")) %>% 
  mutate(spec = source,env = target,type = regulated) %>% 
  select(spec,env,type)
link <- p2m %>% left_join(sig.met,by = c("target" = "ID")) %>% 
  mutate(spec = source,env = MS2Metabolite,type = regulated) %>% 
  select(spec,env,type) %>% 
  bind_rows(linkp2g) %>% 
  left_join(kegg$pathway,by = c("spec" ="term")) %>% filter(kingdom == "animal") %>% 
  arrange(level1id,level2id,termid) %>% 
  mutate(spec = str_replace(spec,"Central carbon metabolism in cancer","Central carbon\nmetabolism in cancer"),
         spec = str_replace(spec,"Non-alcoholic fatty liver disease","Non-alcoholic fatty\nliver disease")) 

  
library(ggsci)

library(linkET)
qcorrplot(correlate(to.plot,method = "spearman"), type = "lower", diag = FALSE) +
  geom_square() +
  scale_fill_gradient2(low = "blue",mid ="white",high = "red3",midpoint = 0) +

  geom_mark(# 添加r值与显著性标记
    sep = '\n', 
    only_mark = T,
    size = 2, 
    sig_level = c(0.05, 0.01, 0.001), # 显著性水平设置
    sig_thres = 0.05 # 显著性阈值，p值大于阈值的相关性系数不会被绘制。
  ) +
  labs(color = "Regulated",fill = "Spearman\ncorrelation") +
  geom_couple(aes(colour = type),nudge_x = 0.5,drop = T,alpha = 0.5,
              data = link, label.size = 3, size =1,
              curvature = nice_curvature())  +
  scale_color_manual(values = c("steelblue","tomato")) +
  theme(legend.position = "bottom")

  
#ggsave("../result/3.omics/linket.png",width = 14,height =10)
ggsave("../result/3.omics/linket.pdf",width = 14,height =10)


  

#-------------------------------------------
# part 3 quantification and function
#-------------------------------------------

library(linkET)
term.pro <- read.xlsx("../../manuascript/supplementary/TableS2.proteome.xlsx",sheet = "Pathway") 
term.met <- read.xlsx("../../manuascript/supplementary/TableS3.metabolite.xlsx",sheet = "Pathway") 



ggVennDiagram::ggVennDiagram(list(pro = unique(term.pro$term),
                                  met = unique(term.met$term)))




term.both <- term.pro %>% 
  mutate(qvalue.pro =qvalue) %>% 
  select(term,qvalue.pro) %>% inner_join(term.met) %>% mutate(qvalue.met = qvalue) %>% 
  select(term,qvalue.pro,qvalue.met) %>% 
  gather(type,qvalue,-term) %>% 
  group_by(term)%>% top_n(n = 1,wt = -qvalue)

type.term.both.pro <- term.pro %>%  filter(term %in% term.both$term) %>% separate_rows(pro,sep = ";") %>% 
  mutate(source = term,target = pro) %>% select(source,target)
type.term.both <- term.met %>%  filter(term %in% term.both$term) %>% separate_rows(metabolite,sep = ";") %>% 
  mutate(source = term,target = metabolite) %>% select(source,target) %>% 
  bind_rows(type.term.both.pro) %>% mutate(type.fun = "both") 

type.term.pro <- term.pro %>% anti_join(term.both,by = "term") %>% 
  filter(qvalue < 0.05)






cor.filter <- cor.out %>% filter(qvalue < 0.000001) %>% filter(abs(cor) >0.3)
net.1 <- cor.filter %>%  mutate(type = "spearmancorrelation")
node.1 <- data.frame(name =c(unique(cor.filter$source),
                             unique(cor.filter$target)),
                     nodetype = c(rep("Protein",length(unique(cor.filter$source))),
                                  rep("Metabolite",length(unique(cor.filter$target))))
)
#dir.create("../result/3.omics/cytoscape")


net <- links %>% mutate(type = "Function") %>% 
  bind_rows(net.1)
node <- data.frame(name = c(unique(links$source)),nodetype = "Pathway") %>% 
  bind_rows(node.1)



write.table(x = net,file ="../result/3.omics/cytoscape/net.txt",row.names = F,quote = F,sep = "\t")
write.table(x = node,file ="../result/3.omics/cytoscape/node.txt",row.names = F,quote = F,sep = "\t")






#-------------------------------------------
#part 5 global plsda
#------------------------------------------
library(ropls)
to.plsda <- df.q.met %>% filter(ID %in% id.met$ID)  %>% 
  bind_rows(df.q.pro) %>% mutate(log = log10(int)) %>% select(ID,Sample,log) %>% 
  spread(ID,log) %>% left_join(sample)

df.plsda <- to.plsda %>% select(-Sample,-Group) %>% as.data.frame()
row.names(df.plsda) <- to.plsda$Sample




#oplsda <-opls (df.plsda, to.plsda$group,crossvalI = nrow(to.plsda),predI = 3,per)
#save(oplsda,file = "../result/3.omics/plsda.rda")
load("../result/3.omics/plsda.rda")
#oplsda <- obj.plsda
r2x <- oplsda@summaryDF[, "R2X(cum)"]
r2y <- oplsda@summaryDF[, "R2Y(cum)"]
q2y <- oplsda@summaryDF[, "Q2(cum)"]
pR2Y <- oplsda@summaryDF[, "pR2Y"]
pQ2 <-  oplsda@summaryDF[, "pQ2"]
scorex <- round(oplsda@modelDF$R2X[1]*100,2)
scorey <- round(oplsda@modelDF$R2X[2]*100,2)
df.score <- data.frame(Sample = rownames(oplsda@scoreMN),
                       p1 = oplsda@scoreMN[,"p1"],
                       p2 = oplsda@scoreMN[,"p2"],
                       p3 = oplsda@scoreMN[,"p3"]) %>% 
  left_join(sample,by = "Sample")




to.plot <- data.frame(Group =  c("HC","UC","CRC")) %>%   left_join(df.score) %>% mutate(class=Group)
to.plot$Group <- factor(to.plot$Group,levels = unique(to.plot$Group),ordered = T)
p1 <- ggpubr::ggscatter(to.plot, x = "p1", y = "p2",
          color  = "Group",
          ellipse = TRUE,
          size =1) +
  
  geom_vline(xintercept = 0,lty = 3,col = "grey")+
  geom_hline(yintercept = 0,lty = 3,col = "grey")+
  scale_y_continuous(expand = c(0.2,0.2)) +
  scale_color_manual(values = col.class) +
  scale_fill_manual(values = col.class) +
  labs(x = paste0("PC1(",scorex,"%)"),y = paste0("PC2(",scorey,"%)"),col = "",fill = "") +
  theme_classic() +
  theme(panel.grid = element_blank(),
        legend.position = c(0.6,0.9),legend.direction = "horizontal",
        legend.background = element_blank()) 




x1 <- oplsda@suppLs[["permMN"]][, "sim"]
y1 <- oplsda@suppLs[["permMN"]][, "R2Y(cum)"]
y2 <- oplsda@suppLs[["permMN"]][, "Q2(cum)"]
df.cor <- data.frame(cor = x1, R2 = y1, Q2 = y2)
df.cor$cor <- abs(df.cor$cor)
df.cor <- df.cor[order(df.cor$cor), ]
lm.r <- lm(I(R2 - r2y) ~ I(cor - 1) + 0, data = df.cor)
lm.q <- lm(I(Q2 - q2y) ~ I(cor - 1) + 0, data = df.cor)
int.R <- predict(lm.r, newdata = list(cor = 0)) + r2y
int.Q <- predict(lm.q, newdata = list(cor = 0)) + q2y
pR2Y <- oplsda@summaryDF[, "pR2Y"]
pQ2 <-  oplsda@summaryDF[, "pQ2"]
df.cor.plot <- df.cor %>%  gather(Type,Value,-cor)
p2 <- 
  ggplot(df.cor.plot,aes(cor,Value,col = Type)) +
  geom_point() +
  annotate(geom = "text",x = 0.2,y = 0.8,label = "100X random permutation",hjust =0) +
  annotate(geom = "text",x = 0.2,y = 0.7,label = paste0("P-value(R2)=",pR2Y),hjust =0) +
  annotate(geom = "text",x = 0.2,y = 0.6,label = paste0("P-value(Q2)=",pQ2),hjust =0) +
  scale_color_manual(values = c("steelblue","green3"))  +
  geom_abline(slope = coef(lm.r),intercept = int.R,lty = 3,col = "green3") +
  geom_abline(slope = coef(lm.q),intercept = int.Q,lty = 3,col = "steelblue") +
  theme_classic() +
  labs(fill = "",
       y = "R2 and Q2",
       x = "Correlation permutated Y to original Y")  +
  theme(
    legend.position = c(0.75,0.3),
    legend.background = element_blank())

#ggsave("../result/3.omics/plsda.per.png",width = 3,height = 3 )

sig.all <- sig.met %>% bind_rows(sig.pro) %>% select(ID,regulated)

df.id.p <- df.q.pro %>% mutate(molecule = genename) %>% group_by(ID,molecule) %>% summarise()
df.id <- id.met  %>% mutate(m = MS2Metabolite) %>% select(ID,m) %>% 
  left_join(sig.met)%>% 
  mutate(molecule = if_else(is.na(regulated),m,MS2Metabolite)) %>%
  select(ID,molecule) %>% 
  bind_rows(df.id.p) %>% left_join(sig.all)




df.vip <- data.frame(ID = names(oplsda@vipVn),vip = oplsda@vipVn)
df.load <- data.frame(oplsda@loadingMN) %>% bind_cols(ID = row.names(oplsda@loadingMN)) %>% 
  mutate(is1 = str_match(ID,"pos")) %>% mutate(is2 = str_match(ID,"neg")) %>% 
  mutate(omics= if_else(is.na(is1) & is.na(is2),"Signif.protein","Signif.metabolite")) %>% 
  select(-is1,-is2) %>% 
  left_join(df.id) %>% 
  left_join(df.vip) 



  





cor.out <- read.xlsx("../result/3.omics/corr.xlsx")
cor.filter <- cor.out %>% filter(qvalue < 0.001)


df.abundance <- df.load %>% filter(omics == "Signif.metabolite") %>% 
  group_by(molecule) %>% summarise(n=n()) %>% filter(n >1) %>% ungroup() %>% 
  left_join(df.load,by = "molecule") %>% filter(is.na(regulated))

df.load.filter <- df.load %>% anti_join(df.abundance,by = "ID")

net <- cor.filter  %>% 
  left_join(df.load.filter, by = c("source" = "molecule")) %>% 
  mutate(source.x = p1,source.y=p2)  %>% select(source,target,source.x,source.y,cor) %>% 
  left_join(df.load.filter, by = c("target" = "molecule")) %>% 
  mutate(target.x = p1,target.y = p2) %>% 
  mutate(cor.type= if_else(cor > 0,"positive","negative")) %>% 
  select(source,target,source.x,source.y,target.x,target.y,cor.type)


load.sig <- df.load %>% filter(!is.na(regulated))

library(ggsci)
pp <- 
ggplot(df.load,aes(p1,p2)) +

  geom_point(size = 1,col = "grey")+
  geom_segment(data = net,aes(x = source.x,
                              y = source.y,
                              xend = target.x,
                              yend = target.y,
                              colour = cor.type),alpha = 0.25,size =0.1)+
  geom_point(data = load.sig,aes(p1,p2,fill = omics,size = vip),shape = 21) +
  ggrepel::geom_text_repel(data = load.sig,aes(p1,p2,label = molecule),size =2)+
  scale_color_manual(values = c("steelblue","red3")) +
  scale_fill_jco() +
  labs(fill = "Molecule",size = "VIP",col = "Correlation",x = "PC1",y ="PC2") +
  scale_x_continuous(labels = scales::percent) +
  scale_y_continuous(labels = scales::percent) +
  theme_classic() +
  theme(legend.position = "bottom",legend.direction = "vertical")




library(patchwork)
pout <- (p1 +p2)/pp +plot_layout(heights = c(2,4))


ggsave(pout,file = "../result/3.omics/plsda.png",width = 6,height = 9)
ggsave(pout,file = "../result/3.omics/plsda.pdf",width = 6,height = 9)


