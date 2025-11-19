setwd("D:/project/omics_colon_cancer/analysis_2024/bin/")

#--------------------------------
# Global view of proteome
# 1. identification
# 2. rank protein intensity
# 3. PCA
# 4. volcano and venn 
# 5. gradient increase and decrease
# 6. function
# 7. select proteins
#--------------------------------


library(tidyverse)
library(openxlsx)
library(patchwork)
library(RColorBrewer)
library(ComplexHeatmap)
library(ggpubr)
load("D:/software/genome/species/human/human.swissprot.function.rda")
df.name <- fun$protein %>% mutate(ID = protein) %>% select(ID,genename)
df.id <- fun$protein %>% mutate(ID = protein) 


sample <- read.xlsx("../../manuascript/supplementary/TableS1.sample.information.xlsx",sheet = "MSinjection") 


sample.dis <- sample %>% filter(Batch == "Discovery cohort")
sample.val <- sample %>% filter(Batch == "Validation cohort")


col.class <- c("#78A9CD","#F8AB61","#C93735","#334A8C")
names(col.class) <- c("HC","UC","CRC","QC")


library(readxl)
df.raw <- read_excel("../../manuascript/supplementary/TableS2.proteome.xlsx",skip = 1)






##-------------------------
## figure1 identification
##-------------------------

df.q <- df.raw %>% select(ID,sample.dis$Sample) %>% 
  filter(ID != "iRT-Kit_WR_fusion") %>% 
  gather(Sample,int,-ID) %>% 
  filter(int > 1)




df.count <- df.q %>% left_join(sample.dis,by = "Sample") %>% 
  group_by(Group,Sample,Injection.order) %>% summarise(n=n())


to.plot <- data.frame(Group =  c("HC","UC","CRC","QC")) %>% 
  left_join(df.count)

to.plot$Group <- factor(to.plot$Group,levels = unique(to.plot$Group),ordered = T)
library(ggpubr)

ggbarplot(to.plot,x = "Group",y = "n",color = "Group",add = "mean_se") +
  geom_jitter(aes(fill = Group),shape = 21,size = 2,width = 0.2) +
  geom_hline(yintercept = mean(to.plot$n),lty = 3) +
  scale_fill_manual(values = col.class) +
  scale_color_manual(values = col.class) +
  annotate(geom = "text",x = "UC",y = 2000,label = paste0("Average protein groups: ", scales::comma(round(mean(to.plot$n),0))),size = 3) +
  scale_y_continuous(labels = scales::comma) +
 # stat_compare_means(comparisons = list(c("HC","CRC")),method = "t.test") +
  labs(x = "",y = "Protein groups count") +
  theme_classic() +
  theme(legend.position = "none")

ggsave("../result/1.global.protein/id.count.pdf",width = 3,height = 3)


to.plot<- to.plot %>% mutate(class = if_else(Group == "QC","QC","Sample"))

ggplot(to.plot) +
  geom_bar(aes(Injection.order,n,fill = class),color = NA,stat = "identity") +
  labs(x = "Injection order",y = "Protein groups count",fill = "") +
  scale_fill_manual(values = c("#334A8C","#FCD7AF"))+
  scale_y_continuous(labels = scales::comma,limits = c(0,2200)) +
  geom_hline(yintercept = mean(to.plot$n),lty = 3) +
  geom_hline(yintercept = 2089,lty = 3) +
  annotate(geom = "text",x = 100,y = 2089,vjust = -1.5,label = paste0("Total protein groups: ", scales::comma(2089)),size = 3) +
  annotate(geom = "text",x = 100,y = 1300,vjust = 1.2,label = paste0("Average protein groups: ", scales::comma(mean(to.plot$n))),size = 3) +
  theme_classic() +
  theme(legend.position = c(0.5,0.75),legend.direction = "horizontal")
ggsave("../result/1.global.protein/id.count2.pdf",width = 3,height = 3)



df.rank <- df.q %>% 
  left_join(df.name) %>% 
  left_join(sample)%>% 
  group_by(Group,genename) %>% summarise(mean = mean(int)) %>% 
  arrange(Group,-mean) %>% 
  filter(Group != "QC") 

df.c <- df.rank %>% group_by(Group) %>% summarise(n=n())

df.rank$rank = c(1:df.c$n[1],1:df.c$n[2],1:df.c$n[3])


to.plot <- data.frame(Group =  c("HC","UC","CRC")) %>% 
  left_join(df.rank)

to.plot$Group <- factor(to.plot$Group,levels = unique(to.plot$Group),ordered = T)

  
  
ggplot(to.plot) +
  geom_point(aes(rank,log10(mean),col = Group),alpha = 0.5) +
  labs(x = "Rank",y = expression(Log[10]*'(mean intenisty)'),col = "") +
  scale_color_manual(values = col.class) +
  scale_y_continuous(n.breaks = 6)+
  theme_classic() +
  scale_x_continuous(labels = scales::comma) +
  theme(legend.position = c(0.8,0.8))
ggsave("../result/1.global.protein/id.rank.png",width = 3,height = 3)







##---------------------------
## figure2 pca 
##---------------------------

file <- read_excel("../../manuascript/supplementary/TableS2.proteome.xlsx",sheet = "NormIntensity",skip = 1)

df.q <- file %>% select(ID,sample.dis$Sample) %>% 
  gather(Sample,int,-ID)



to.pca <- df.q %>%
  mutate(log = log10(int)) %>% 
  select(Sample,ID,log) %>% spread(ID,log)



df <- to.pca %>% select(-Sample) %>% as.matrix()
rownames(df) <- to.pca$Sample
# library(Rtsne)
# tsne <- Rtsne(df, initial_config = NULL, k = 2, initial_dims = 30, perplexity = 10,
#               max_iter = 1000, min_cost = 0, epoch_callback = NULL, whiten = TRUE,
#               epoch=100)
# 
# score <- data.frame(sample = to.pca$sample,tsne$Y ) %>% left_join(sample,by ="sample") %>% 
#   mutate(class=if_else(is.na(group), "QC",group)) 
# ggscatter(score, x = "X1", y = "X2",
#           fill = "class",shape = 21,
#           ellipse = TRUE, ellipse.type = "convex",size =1) +
# 
#   geom_point(aes(fill = class),size =2,shape = 21) +
#   geom_vline(xintercept = 0,lty = 3,col = "grey")+
#   geom_hline(yintercept = 0,lty = 3,col = "grey")+
#   scale_color_manual(values = col.class) +
#   scale_fill_manual(values = col.class)




pca_res <- prcomp(df, scale. = TRUE,center = T)
toscore <-  data.frame(Sample = rownames(pca_res$x),pca_res$x )

to.plot <- data.frame(Group = c("HC","UC","CRC","QC")) %>% 
  left_join(sample.dis) %>% left_join(toscore,by ="Sample") 

pc <- summary(pca_res)$importance




to.plot$Group <- factor(to.plot$Group,levels = unique(to.plot$Group),ordered = T)
ggscatter(to.plot, x = "PC1", y = "PC2",
          color  = "Group",
          ellipse = TRUE,
          size =1) +
 # ggrepel::geom_text_repel(data = df.qc,aes(label = sample)) +
  #geom_point(aes(fill = class),size =2,shape = 21) +
  geom_vline(xintercept = 0,lty = 3,col = "grey")+
  geom_hline(yintercept = 0,lty = 3,col = "grey")+
  scale_color_manual(values = col.class) +
  scale_fill_manual(values = col.class) +
  labs(x = paste0("PC1 (",round(pc[2,"PC1"] *100,2),"%)"),
       y = paste0("PC2 (",round(pc[2,"PC2"] *100,2),"%)"),
       col = "",
       fill = "")+
  theme_classic() +
  theme(legend.position = c(0.75,0.25),legend.background = element_blank(),
    panel.grid = element_blank()) 

ggsave("../result/1.global.protein/quant.pca.pdf",width = 3,height = 3)



##---------------------------
## figure 3 CV and corplot of QC
##---------------------------

file <- read_excel("../../manuascript/supplementary/TableS2.proteome.xlsx",sheet = "NormIntensity",skip = 1)

df.cv.ca <-df.q %>% left_join(sample.dis) %>% 
  mutate(log = log10(int +10))%>% 
  group_by(Group,ID) %>% summarise(cv = sd(log)/mean(log) ) %>% 
  arrange(Group,cv) 


df.cv.count <- df.cv.ca %>% group_by(Group) %>% summarise(sum = n())
df.cv <- df.cv.ca %>%
  group_by(Group,cv) %>% summarise(n = n()) %>%
  mutate(cumsum =cumsum(n) ) %>%
  left_join(df.cv.count,by = "Group") %>% 
  mutate(proportion = cumsum/sum) 

to.plot <- data.frame(Group =  c("HC","UC","CRC","QC")) %>% 
  left_join(df.cv)

to.plot$Group <- factor(to.plot$Group,levels = unique(to.plot$Group),ordered = T)
ggplot(to.plot,aes(cv,proportion,col=Group)) +
  geom_line() +
  scale_color_manual(values = col.class) +
  scale_y_continuous(labels = scales::percent) +
  scale_x_continuous(labels = scales::percent) +
 # geom_vline(xintercept = 0.3,lty = 3,col = "grey") +
  theme_classic() +
  labs(x = "Coefficient of variation", y = "Proportion",col = "") +
  
  theme(legend.position = c(0.9,0.3))
ggsave("../result/1.global.protein/quant.cv.pdf",width = 3,height = 3)



# qc cor matrix

library(ggcorrplot2)
library(psych)
qc.1 <- file %>% select(ID,sample.dis$Sample) %>% select(ID,contains("QC")) 
ct <- qc.1 %>% select(-ID) %>% corr.test(method = "pearson")
corr <- ct$r
p.mat <- ct$p
p1 <- ggcorrplot.mixed(corr,upper = "square",p.mat = p.mat, number.digits = 2) +
  labs(col = "Pearson's correlation",fill = "Pearson's correlation")+
  scale_fill_gradient2(low = "steelblue3",mid = "white",high = "red3",midpoint = 0) +
  scale_color_gradient2(low = "steelblue3",mid = "white",high = "red3",midpoint = 0) +
  theme(legend.position = "bottom")


qc.1 <- file %>% select(ID,sample.val$Sample) %>% select(ID,contains("QC")) 
ct <- qc.1 %>% select(-ID) %>% corr.test(method = "pearson")
corr <- ct$r
p.mat <- ct$p
p2 <- ggcorrplot.mixed(corr,upper = "square",p.mat = p.mat, number.digits = 2) +
  labs(col = "Pearson's correlation",fill = "Pearson's correlation")+
  scale_fill_gradient2(low = "steelblue3",mid = "white",high = "red3",midpoint = 0) +
  scale_color_gradient2(low = "steelblue3",mid = "white",high = "red3",midpoint = 0) +
  theme(legend.position = "bottom")


p1 
ggsave("../result/1.global.protein/qc.cor.1.png",width = 12,height = 12 )
ggsave("../result/1.global.protein/qc.cor.1.pdf",width = 12,height = 12 )

p2 
ggsave("../result/1.global.protein/qc.cor.2.png",width = 8,height = 8 )
ggsave("../result/1.global.protein/qc.cor.2.pdf",width = 8,height = 8 )



##---------------------------
## figure 4 volcano
##---------------------------




df.1 <- read_delim("../proteome/discovery.U_NC.all.xls") %>% 
  mutate(regulated = if_else(wilcox.test_p.value < 0.05 & ratio >2,"sig.up",
                             if_else(wilcox.test_p.value < 0.05 & ratio >1, "up",
                                     if_else(wilcox.test_p.value < 0.05 & ratio <0.5 ,"sig.down",
                                             if_else(wilcox.test_p.value < 0.05 & ratio <1,"down","none")))))

df.2 <- read_delim("../proteome/discovery.CRC_U.all.xls")%>% 
  mutate(regulated = if_else(wilcox.test_p.value < 0.05 & ratio >2,"sig.up",
                             if_else(wilcox.test_p.value < 0.05 & ratio >1, "up",
                                     if_else(wilcox.test_p.value < 0.05 & ratio <0.5 ,"sig.down",
                                             if_else(wilcox.test_p.value < 0.05 & ratio < 1,"down","none")))))

#vol.1 <- 
df.1 %>% group_by(regulated ) %>% summarise(n=n()) %>%mutate(reg = paste0(regulated,"(n=",n,")")) 

ggplot(df.1,aes(log2(ratio),-log10(wilcox.test_p.value))) +
  geom_point(aes(col = regulated,size = regulated)) +
  scale_size_manual(values = c(1,0.1,1,1,1)) +
  scale_color_manual(values =c("steelblue2","grey","steelblue4","red3","pink2")) +
  annotate(geom = "text",x = -6, y = 18,label = "HC enriched\nFC>2: n=234\nFC>1: n=657",hjust = 0,size =3) +
  annotate(geom = "text",x = 6, y = 18,label = "UC enriched\nFC>2: n=21  \nFC>1: n=118",hjust =1,size =3) +
  xlim(-6,6)+
  geom_vline(xintercept = c(-1,1),lty = 3) +
  geom_hline(yintercept = -log10(0.05),lty = 3) +
  labs(x = expression(log[2]*'(Fold change)'),y = expression(-log[10]*'('*italic(P)*' value)'),size = "",color= "") +
  theme_classic() +
  theme(legend.position = "none",
        legend.background = element_blank())

ggsave("../result/1.global.protein/comparison.1.pdf",width = 3,height = 3)

df.2 %>% group_by(regulated ) %>% summarise(n=n()) %>%mutate(reg = paste0(regulated,"(n=",n,")")) 

ggplot(df.2,aes(log2(ratio),-log10(wilcox.test_p.value))) +
  geom_point(aes(col = regulated,size = regulated)) +
  scale_size_manual(values = c(1,0.1,1,1,1)) +
  scale_color_manual(values =c("steelblue2","grey","steelblue4","red3","pink2")) +
  annotate(geom = "text",x = -6, y = 18,label = "UC enriched\nFC>2: n=76\nFC>1: n=161",hjust = 0,size =3) +
  annotate(geom = "text",x = 6, y = 18,label = "CRC enriched\nFC>2: n=209\nFC>1: n=798",hjust =1,size =3) +
  xlim(-6,6)+
  geom_vline(xintercept = c(-1,1),lty = 3) +
  geom_hline(yintercept = -log10(0.05),lty = 3) +
  labs(x = expression(log[2]*'(Fold change)'),y = expression(-log[10]*'('*italic(P)*' value)'),size = "",color= "") +
  theme_classic() +
  theme(legend.position = "none",
        legend.background = element_blank())

ggsave("../result/1.global.protein/comparison.2.pdf",width = 3,height = 3)



df.1.up <- df.1 %>% filter(regulated  == "up" | regulated == "sig.up") %>% arrange(desc(ratio))
df.1.do <- df.1 %>% filter(regulated  == "down" | regulated == "sig.down") %>% arrange(desc(ratio))
df.2.up <- df.2 %>% filter(regulated  == "up" | regulated == "sig.up") %>% arrange(desc(ratio))
df.2.do <- df.2 %>% filter(regulated  == "down" | regulated == "sig.down") %>% arrange(desc(ratio))


ggVennDiagram::ggVennDiagram(list(`UC/HC\ndown` = df.1.do$genename,
                                  `UC/HC\nup` = df.1.up$genename, 
                                  `CRC/UC\nup` = df.2.up$genename,
                                  `CRC/UC\ndown` = df.2.do$genename),
                             label = "count",label_alpha = 0,set_color = c("#1F78B4","#33A02C","#B2DF8A","#A6CEE3")
) +
  scale_x_continuous(expand = c(0.1,0.1)) +
  scale_y_continuous(expand = c(0.1,0.1)) +
  scale_fill_gradient(low = "white",high = "white")+
  theme(legend.position = "none")
ggsave("../result/1.global.protein/comparison.venn.pdf",width = 4,height = 4)


sig.up.pro <- df.1.up %>% 
  mutate(`ratio.U/NC` = ratio, `pvalue.U/NC` = wilcox.test_p.value) %>% 
  select(ID,`ratio.U/NC`,`pvalue.U/NC`) %>%
  inner_join(df.2.up,by = "ID") %>% 
  mutate(`ratio.CRC/U` = ratio, `pvalue.CRC/U` = wilcox.test_p.value) %>% 
  select(ID,contains("ratio.U"),contains("pvalue.U"),contains("ratio.CRC"),contains("pvalue.CRC"),regulated:cazy) %>% 
  filter(!is.na(genename))

sig.do.pro <- df.1.do %>% 
  mutate(`ratio.U/NC` = ratio, `pvalue.U/NC` = wilcox.test_p.value) %>% 
  select(ID,`ratio.U/NC`,`pvalue.U/NC`) %>%
  inner_join(df.2.do,by = "ID") %>% 
  mutate(`ratio.CRC/U` = ratio, `pvalue.CRC/U` = wilcox.test_p.value) %>% 
  select(ID,contains("ratio.U"),contains("pvalue.U"),contains("ratio.CRC"),contains("pvalue.CRC"),regulated:cazy) %>% 
  filter(!is.na(genename))


sig.pro <- sig.up.pro %>% bind_rows(sig.do.pro)




#----------------------------
# figure 5 all significant type
#----------------------------





# sample scale
df.q.t <- df.q %>% mutate(log =log10(int))

to.scale <- df.q.t %>% select(ID,Sample,log) %>% spread(ID,log)
df.scale.sample <- to.scale %>% select(-Sample) %>% scale() %>% bind_cols(Sample = to.scale$Sample) %>% 
  gather(ID,scale,-Sample)

# class scale
to.scale <- df.q.t %>% left_join(sample.dis,by = "Sample") %>% 
  group_by(ID,Group) %>% summarise(mean = median(log)) %>% ungroup() %>% 
  spread(ID,mean) 

df.scale.class <- to.scale %>% select(-Group) %>% scale()  %>% 
  bind_cols(Group = to.scale$Group) 

type.1 <- df.1.up %>% select(ID) %>% inner_join(df.2.up) %>% mutate(type = "1")
type.2 <- df.1.up %>% select(ID) %>% anti_join(df.2.up) %>% anti_join(df.2.do) %>% mutate(type = "2")
type.3 <- df.1.up %>% select(ID) %>% inner_join(df.2.do) %>% mutate(type = "3")
type.4 <- df.1.do %>% select(ID) %>% inner_join(df.2.do) %>% mutate(type = "4")
type.5 <- df.1.do %>% select(ID) %>% anti_join(df.2.up) %>% anti_join(df.2.do) %>% mutate(type = "5")
type.6 <- df.1.do %>% select(ID) %>% inner_join(df.2.up) %>% mutate(type = "6")
type.7 <- df.2.do %>% select(ID) %>% anti_join(df.1.up) %>% anti_join(df.1.do) %>% mutate(type = "7")
type.8 <- df.2.up %>% select(ID) %>% anti_join(df.1.up) %>% anti_join(df.1.do) %>% mutate(type = "8")




df.cluster <- 
  type.1 %>% 
  bind_rows(type.2) %>% 
  bind_rows(type.3) %>% 
  bind_rows(type.4) %>% 
  bind_rows(type.5) %>% 
  bind_rows(type.6) %>% 
  bind_rows(type.7) %>% 
  bind_rows(type.8) %>% 
  select(ID,type)


# function
num.cluster <- df.cluster%>% group_by(type ) %>% summarise(num.type=n())
num.bg <- fun$bgnum %>% filter(database == "kegg") %>% select(bg) %>% as.numeric()
to.term <- df.cluster %>% mutate(protein = ID) %>% 
  left_join(fun$protein,by = "protein") %>% 
  mutate(term = kegg_pathway )%>%  filter(!is.na(term)) %>% 
  separate_rows(term,sep = ";" ) %>% 
  separate(term,into = c("l1","l2","l3"),sep = "\\|\\|") %>% 
  separate(l3,into = c("termid","term"),sep = "::") %>%
  left_join(num.cluster) %>% 
  group_by(type,num.type,term) %>% summarise(protein = paste(genename,collapse = ";"),num.pro = n()) %>% ungroup() %>%
  left_join(fun$term$kegg_pathway,by = "term") %>% 
  group_by(type,level1id,level1,level2,level2id,termid,term,num.pro,bgcount) %>% 
  summarise(pvalue = phyper(num.pro,bgcount,num.bg-bgcount,num.type,log.p = F,lower.tail = F))

to.term$qvalue <-p.adjust(to.term$pvalue,n=nrow(to.term),method = "BH")
#write.xlsx(x = to.term,file ="../result/1.global.protein/comparison.venn.fun.xlsx")



df.type.fun <- read.xlsx("../result/1.global.protein/select.xlsx")


annot.type <- df.type.fun %>% mutate(p = if_else(qvalue <0.0001,"adj.p<0.0001",
                                                 if_else(qvalue <0.001,"adj.p<0.001",
                                                         if_else(qvalue<0.01,"adj.p<0.01","adj.p<0.05")))) %>% 
  mutate(label = paste0(term," (",p,")")) %>% 
  group_by(type) %>% summarise(a = list(label))


annot.type.list <- annot.type$a
names(annot.type.list) <- annot.type$type






# quantification
df.cluster.q <- df.cluster %>% left_join(df.scale.sample,by = "ID") %>% 
  arrange(type) %>% left_join(sample.dis)


to.heat <- data.frame(Group = c("HC","UC","CRC")) %>% left_join(df.cluster.q)
to.heat$Sample <- factor(to.heat$Sample,levels = unique(to.heat$Sample),ordered = T )
to.heat$ID <- factor(to.heat$ID,levels = unique(to.heat$ID),ordered = T)

df.heat <- to.heat %>% select(type,ID,Sample,scale) %>% 
  spread(Sample,scale)





heat <- df.heat %>% select(-ID,-type) %>% as.matrix()
# complex heatmap


heat[heat > 3] <- 3
heat[heat < -3] <- -3

#pheatmap(heat,cluster_rows = T,cluster_cols = F)




to.sample <- data.frame(Sample = colnames(heat) ) %>% left_join(sample.dis) 
annot.sample <- to.sample %>% select(Group) %>% as.data.frame()
annot.sample$Group <- factor(annot.sample$Group,levels = unique(annot.sample$Group),ordered = T)
row.names(annot.sample) <- to.sample$sample


heat.annot.col  = HeatmapAnnotation(
  Cohort = anno_simple(annot.sample,border = T,col = col.class)
)



col.cluster <- brewer.pal(8,"Set2")
names(col.cluster) <-c("1","2","3","4","5","6","7","8")




heat.annot.row  = rowAnnotation(
  type = anno_simple(as.character(df.heat$type),border = T,col = col.cluster),
  annotation_name_side = "top"
)

heat.annot.fun = rowAnnotation(textbox = anno_textbox(df.heat$type,annot.type.list ))

col.heat <- colorRampPalette(c("blue","white","red"))(200)
heat.1 <-
  Heatmap(heat,col = col.heat,name = "z-score",border = T,
          left_annotation = heat.annot.row,
          right_annotation = heat.annot.fun,
          top_annotation = heat.annot.col,
          column_split = annot.sample$group,
          row_split = df.heat$type,
          show_column_names = F,
          show_row_names = F,
          cluster_columns = F,
          cluster_rows = T)




heat.l.type = Legend(labels = unique(df.heat$type), title = "Type",
                    legend_gp = gpar(fill = col.cluster),ncol = 2)
heat.l.cohort = Legend(labels = c("NC","U","CRC"), title = "Cohort",
                     legend_gp = gpar(fill = col.class),ncol = 1)

png("../result/1.global.protein/comparison.all.png",res = 300,units = "cm",width = 30,height = 20)
draw(heat.1,
     
     annotation_legend_list = list(heat.l.cohort,
                                   heat.l.type),
     merge_legend = TRUE,heatmap_legend_side = "bottom", annotation_legend_side = "bottom"
     )
dev.off()




#--------------------------------------------------
# figure 7 decrease and inhance
#--------------------------------------------------
df.target <- sig.pro %>% select(ID,regulated) %>% 
  left_join(df.q) %>% left_join(sample.dis) %>% 
  mutate(regulated = if_else(regulated == "up","Increased gradually",
                             if_else(regulated == "sig.up","Increased gradually","Decreased gradually"))) %>% 
  group_by(ID,Group,regulated) %>% summarise(mean = median(int))   # median


class.num <- df.q %>% left_join(sample.dis) %>% 
  group_by(Group,Sample) %>% summarise() %>% ungroup() %>% 
  group_by(Group) %>% summarise(n=n())  %>%  ungroup() %>% mutate(class =paste0(Group," (n=",n,")"))


to.plot <- data.frame(Group = c("HC","UC","CRC")) %>% left_join(class.num) %>% left_join(df.target) %>% 
  mutate(regulated = str_replace(regulated," gra","\ngra"))
to.plot$Group <- factor(to.plot$Group,levels = unique(to.plot$Group),ordered = T)

ggplot(to.plot,aes(Group,log2(mean))) +
  geom_boxplot(aes(col = Group)) +
  geom_line(aes(group = ID),col  = "grey",linewidth =0.2) +
  geom_point(aes(col = Group)) +
  scale_color_manual(values = col.class) +
  facet_grid(.~regulated ) +  
  labs( y = expression(log[2] * '(Median intensity)'),col = "") +
  theme_bw()  +
  theme(legend.position = "top",
        axis.title.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.text.x = element_blank())

ggsave("../result/1.global.protein/comparison.bp.png",width = 3,height = 3)


#--------------------------------------------------
# figure 8 decrease and inhance tissue originated
#--------------------------------------------------

plasma2tissue <- read.xlsx("D:/software/genome/function/plasma_tissue/1-s2.0-S0092867425002867-mmc11.xlsx")

df.ori<- type.1 %>% bind_rows(type.4) %>% 
  mutate(uniprot = ID) %>% select(uniprot,genename,type) %>% 
  left_join(plasma2tissue,by = "uniprot")


df.cell <- df.ori %>% 
  filter(!is.na(cell.label)) %>% 
  separate_rows(cell.label,sep = "\\.") %>% 
  group_by(cell.label) %>% summarise(n=n(),pro = paste(genename,collapse = ","))  %>% mutate(per = n / 66) %>% 
  arrange(n) %>% 
  mutate(pro = str_replace(pro,"FLNA","\nFLNA")) %>% 
  mutate(cell.label = str_replace(cell.label,"cd","-cd"))

df.cell$cell.label <- factor(df.cell$cell.label,levels = unique(df.cell$cell.label),ordered = T)
                            
ggplot(df.cell,aes(n,cell.label))+
  geom_bar(aes(fill = cell.label),stat="identity",alpha = 0.2) +
  geom_text(aes(label = pro,x= 0),size =1.5,hjust = 0) +
  labs(x= "Count",y="") +
  theme_classic()+
  theme(legend.position = "none")

ggsave("../result/1.global.protein/comparison.venn.cell.png",width = 4.5,height = 3)



df.tissue <- 
  df.ori %>% 
  filter(!is.na(tissue.label)) %>% 
  separate_rows(tissue.label,sep = "\\.") %>% 
  group_by(tissue.label) %>% summarise(n=n(),pro = paste(genename,collapse = ","))  %>% mutate(per = n / 66) %>% 
  arrange(n) 

df.tissue$tissue.label <- factor(df.tissue$tissue.label,levels = unique(df.tissue$tissue.label),ordered = T)

ggplot(df.tissue,aes(n,tissue.label))+
  geom_bar(aes(fill = tissue.label),stat="identity",alpha = 0.2) +
  geom_text(aes(label = pro,x= 0),size =1.5,hjust = 0) +
  labs(x= "Count",y="") +
  theme_classic()+
  theme(legend.position = "none")

ggsave("../result/1.global.protein/comparison.venn.tissue.png",width = 4.5,height = 3)

annote.gene <- sig.pro %>% group_by(regulated) %>% summarise(n = n()) %>% ungroup() %>% mutate(reg = paste0(regulated,"(n=",n,")")) %>% left_join(sig.pro,by = "regulated")










plasma2tissue <- read.xlsx("D:/software/genome/function/plasma_tissue/1-s2.0-S0092867425002867-mmc11.xlsx") %>% 
  mutate(ID = uniprot) %>% 
  select(cell.label,ID,tissue.label) 

df.ori<- plasma2tissue %>% 
  mutate(source.i = tissue.label) %>% inner_join(sig.pro,by = "ID")  %>% 
  mutate(target.i= regulated) %>% 
  select(source.i,target.i) %>% 
  separate_rows(source.i,sep = "\\.") %>% 
  group_by(source.i,target.i) %>% summarise(value=n()) %>% ungroup()



df.cell <- sig.pro %>% 
  mutate(source.i = regulated) %>% inner_join(plasma2tissue,by = "ID") %>% 
  mutate(target.i = cell.label) %>% 
  separate_rows(target.i,sep = "\\.") %>% 
  group_by(source.i,target.i) %>% summarise(value =n())  %>% ungroup() %>% 
  filter(!is.na(target.i))

link <- df.ori %>% 
  bind_rows(df.cell)


tissue.n <- plasma2tissue %>% filter(ID %in% sig.pro$ID) %>% 
  separate_rows(tissue.label,sep = "\\.") %>% 
  group_by(tissue.label) %>% summarise(n=n()) %>% 
  mutate(source.i = tissue.label,source = paste0(source.i," (n=",n,")")) %>% 
  select(source.i,source)
  

reg.n <- sig.pro %>% group_by(regulated) %>% summarise(n=n()) %>% 
  mutate(regn =paste0(regulated," (n=",n,")") )


cell.n <-plasma2tissue %>% 
  filter(ID %in% sig.pro$ID) %>% 
  filter(!is.na(cell.label)) %>% 
  separate_rows(cell.label,sep = "\\.") %>% 
  group_by(cell.label) %>% summarise(n=n()) %>% 
  mutate(target.i = cell.label,target = paste0(target.i," (n=",n,")")) %>% 
  select(target.i,target) 




link.s <- reg.n %>% mutate(source = regn,source.i =regulated ) %>% select(source.i,source) %>% 
  bind_rows(tissue.n) %>% left_join(link)

links <- reg.n %>% mutate(target = regn,target.i =regulated ) %>% select(target.i,target) %>% 
  bind_rows(cell.n) %>% left_join(link.s) %>% select(-source.i,-target.i)

node <- data.frame(
  name=c(as.character(links$source), 
         as.character(links$target)) %>% unique()
)

# With networkD3, connection must be provided using id, not using real name like in the links dataframe.. So we need to reformat it.
links$IDsource <- match(links$source, node$name)-1 
links$IDtarget <- match(links$target, node$name)-1


c1 <- colorRampPalette(brewer.pal(9, "Paired"))(length(tissue.n$source))
c2 <- c("steelblue","pink")
c3 <- colorRampPalette(brewer.pal(6, "Set1"))(length(cell.n$target))

node.n <- paste0('"',paste(c(tissue.n$source,reg.n$regn,cell.n$target),collapse = '","'),'"')
node.c <- paste0('"',paste(c(c1,c2,c3),collapse = '","'),'"')

my_color <- paste0('d3.scaleOrdinal() .domain([',node.n,']) .range([',node.c,'])')


t.c <- 'd3.scaleOrdinal() .domain(["group_A", "group_B","group_C", "group_D", "group_E", "group_F", "group_G", "group_H"]) 
.range(["blue", "blue" , "blue", "red", "red", "yellow", "purple", "purple"])'

p <- sankeyNetwork(Links = links, Nodes = node,
                  Source = "IDsource", Target = "IDtarget",
                  Value = "value", NodeID = "name", 
                  sinksRight=F,colourScale=my_color,
                  fontSize = 12, fontFamily = "Arial Black")


withr::with_dir("../result/1.global.protein/", htmlwidgets::saveWidget(p, "protein.originated.html"))



#-----------------------------------------------
# figure 9 sig function
#-----------------------------------------------

# 
# to.term <- sig.pro %>% mutate(term = reactome_pathways) %>% 
#   separate_rows(term,sep = ";") %>% filter(!is.na(term)) %>% 
#   separate(term,into = c("category","term"),sep = "\\|\\|") %>% 
#   separate(term,into = c("termid","term"),sep = "\\:\\:") 
# 
# num.sig <- sig.pro %>% group_by(regulated) %>% summarise(num.sig=n())
# num.db <- fun$bgnum %>% filter(database == "reactome") %>% select(bg) %>% as.numeric()
# 
# sig.term <- to.term %>% 
#   group_by(regulated,termid) %>% summarise(n =n(),pro = paste(genename,collapse = ";")) %>% 
#   left_join(fun$term$reacome,by = "termid")  %>% 
#   left_join(num.sig) %>% mutate(num.db = num.db) %>% 
#   mutate(pvalue = phyper(n-1,bgcount,num.db-bgcount,num.sig,lower.tail = F, log.p = FALSE))
# sig.term$qvalue <- p.adjust(sig.term$pvalue,method = "BH",n =nrow(sig.term))
# 
# 
# to.plot <- sig.term %>% filter(qvalue < 0.01) %>% filter(n >1)



##
## kegg
##

#to.term <- sig.pro %>% mutate(term = kegg_pathway) %>% 
#  separate_rows(term,sep = ";") %>% filter(!is.na(term)) %>% 
#  separate(term,into = c("l1","l2","l3"),sep = "\\|\\|") %>% 
#  separate(l3,into = c("termid","term"),sep = "\\:\\:") 

# num.sig <- sig.pro %>% group_by(regulated) %>% summarise(num.sig=n())
#num.db <- fun$bgnum %>% filter(database == "kegg") %>% select(bg) %>% as.numeric()

#sig.term <- to.term %>% 
#  group_by(regulated,termid) %>% summarise(n =n(),pro = paste(genename,collapse = ";")) %>%  ungroup() %>% 
#  left_join(fun$term$kegg_pathway,by = "termid")  %>%  
#  left_join(num.sig) %>% mutate(num.db = num.db) %>% 
#  mutate(pvalue = phyper(n,bgcount,num.db-bgcount,num.sig,lower.tail = F, log.p = FALSE))
# sig.term$qvalue <- p.adjust(sig.term$pvalue,method = "BH",n =nrow(sig.term))

#addWorksheet(wb,"Pathway")
#writeDataTable(wb,"Pathway",sig.term)

#saveWorkbook(wb,file = "../result/1.global.protein/proteome.xlsx",overwrite = T)

sig.term <- read.xlsx("../../manuascript/table2.proteome.xlsx",sheet = "Pathway")
to.plot <- sig.term %>% filter(qvalue < 0.05)  %>% 
  mutate(log = if_else(regulated == "up",log10(pvalue),-log10(pvalue))) %>% 
  mutate(just = if_else(regulated == "up",1,0)) %>% 
  filter(term != "Pathways of neurodegeneration - multiple diseases") %>% 
  filter(term != "Prion disease") %>% 
  filter(term != "Spinocerebellar ataxia") %>% 
  filter(term != "Huntington disease") %>% 
  filter(term != "Parkinson disease") %>% 
  filter(term != "Alzheimer disease") %>% 
  filter(term != "Shigellosis") %>% 
  filter(term != "Tuberculosis") %>% 
  filter(term != "Systemic lupus erythematosus") %>% 
  filter(term != "Alzheimer disease") %>% 
  filter(term != "Chronic myeloid leukemia") %>% 
  filter(term != "Amyotrophic lateral sclerosis") %>% 
  filter(term != "osteoclast differentiation") %>%
  filter(term != "Coronavirus disease - COVID-19") %>%
  filter(term != "Rheumatoid arthritis") %>% 
  filter(term != "Malaria") %>% 
  filter(term != "Pertussis") %>% 
  filter(term != "Leishmaniasis") %>% 
  filter(term  != "Viral protein interaction with cytokine and cytokine receptor") %>% 
  arrange(level1id,regulated,-qvalue)  

label <- to.plot %>% group_by(term) %>% top_n(n= 1,wt = log) %>% arrange(level1id)
label$level1 <- factor(label$level1,levels = unique(label$level1),ordered = T)

to.plot$term <- factor(to.plot$term,levels = unique(to.plot$term),ordered = T)
to.plot$level1 <- factor(to.plot$level1,levels = unique(to.plot$level1),ordered = T)


ggplot(to.plot) +
  annotate("rect", xmin = 0, xmax = Inf, ymin = -Inf, ymax = Inf, fill = 'red',alpha = 0.1) +
  annotate("rect", xmin = 0, xmax = -Inf, ymin = -Inf, ymax = Inf, fill = 'blue',alpha = 0.1) +
  
  geom_bar(aes(log,term,fill = level1),stat = "identity",alpha = 0.7,col = "grey") +
  geom_text(data = label,aes(0,term,label = term,hjust = just),size =3.5) +
  facet_grid(level1~. ,space = "free",scales = "free") +
  geom_text(aes(label = level1,col = level1), 
            x = -Inf, y = -Inf, 
            hjust = 0, vjust = -0.5,size =3.8, check_overlap = TRUE) +
  scale_fill_brewer(palette = "Set2") +
  scale_color_brewer(palette = "Set2") +
  scale_x_continuous(labels = abs,limits = c(-5.7,5.7)) +
  labs(x = expression(paste("-log",{}[10],"(",italic(adj.Pval),")"))) +
  theme_bw() +
  theme(legend.position = "none",
        panel.grid = element_blank(),
        axis.title.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.y = element_blank(),
        strip.text.y = element_blank())

ggsave("../result/1.global.protein/comparison.kegg.pdf",height = 10,width = 6)


#------------------
# figure 10 heatmap for significant protein
#------------------

library(ComplexHeatmap)

file <- read_excel("../../manuascript/table2.proteome.xlsx",sheet = "NormIntensity",skip = 1)

df.q <- file %>% select(ID,sample.dis$Sample) %>% 
  gather(Sample,int,-ID) %>% 
  left_join(sample.dis)


to.scale <- file %>% select(ID,sample.dis$Sample) %>% select(-contains("QC")) %>% 
  gather(sample,int,-ID) %>% spread(ID,int) 

df.scale <- to.scale %>% select(-sample) %>% scale() %>% bind_cols(Sample= to.scale$sample) %>% 
  gather(ID,scale,-Sample)  %>% left_join(sample.dis)




sample.dis <- read.xlsx("../../manuascript/table1.sample.information.xlsx",sheet = "discovery") %>% select(Sample,Group,Age,Gender)
sig.pro <- read.xlsx("../../manuascript/table2.proteome.xlsx",sheet = "DEP") %>% 
  mutate(regulated = if_else(regulated == "up","Increase gradually","Decrease gradually"))


df.regulated <- sig.pro %>% select(ID,genename,regulated)
target.pro <-  data.frame(Group =  c("HC","UC","CRC")) %>%   left_join(df.scale) %>% filter(ID %in% sig.pro$ID)%>% 
  left_join(df.regulated)
target.pro$Sample <- factor(target.pro$Sample,levels = unique(target.pro$Sample),ordered = T)



to.heat <- target.pro %>% select(ID,regulated,genename,Sample,scale) %>%  spread(Sample,scale) 
to.heat <- df.regulated %>% select(ID) %>% left_join(to.heat)
heat <- to.heat %>% select(-genename,-ID,-regulated) %>% as.matrix()
row.names(heat) <- to.heat$genename

heat[heat > 3] <- 3
heat[heat < -3] <- -3






sig <- sig.pro %>% 
  mutate(sig1 = if_else(`pvalue.U/NC` < 0.0001,"****",
                        if_else(`pvalue.U/NC` < 0.001,"***",
                                if_else(`pvalue.U/NC` < 0.01,"**",
                                        if_else(`pvalue.U/NC` < 0.05,"*",""))))) %>% 
  mutate(sig2 = if_else(`pvalue.CRC/U` < 0.0001,"****",
                        if_else(`pvalue.CRC/U` < 0.001,"***",
                                if_else(`pvalue.CRC/U` < 0.01,"**",
                                        if_else(`pvalue.CRC/U` < 0.05,"*",""))))) %>% 
  mutate(fc1 = log2(`ratio.U/NC`),fc2 = log2(`ratio.CRC/U`))


sig$`pvalue.U/NC`[sig$`pvalue.U/NC` < 0.0001] <- 0.0001
sig$`pvalue.U/NC`[sig$`pvalue.U/NC` < 0.0001] <- 0.0001
pch.1 <- sig$sig1
pch.2 <- sig$sig2



col.heat <- colorRampPalette(c("blue","white","red"))(200)
col.pvalue <- circlize::colorRamp2(c( 1, 2, 3, 4), c("green", "white", "yellow","red")) 
col.age <-circlize::colorRamp2(c( 25, 50, 75), c("#D0D1E6", "#67A9CF","#016450")) 


col.class <- c("#78A9CD","#F8AB61","#C93735")
names(col.class) <- unique(annot.sample$Group)
col.gender <- c("wheat","wheat4")
names(col.gender) <- c("female","male")


annot.sample <- data.frame(Sample = colnames(heat)) %>% 
  left_join(sample.dis)

row.names(annot.sample) <- annot.sample$Sample
#annot.sample$Group <- factor(annot.sample$Group,levels = unique(annot.sample$Group),ordered = T)


heat.annot.top  = columnAnnotation(Cohort = anno_simple(annot.sample$Group,col = col.class),
                                   Gender = anno_simple(annot.sample$Gender,col = col.gender),
                                   Age = anno_simple(annot.sample$Age,col = col.age))




heat.a.p = Legend(title = "P-value", col_fun = col.pvalue, at = c(1, 2, 3, 4), 
                  labels = c("0.1", "0.01", "0.001", "0.0001"))
heat.a.sig = Legend(pch = c("*","**","***","***"), type = "points", title = "Signif.",
                    labels = c("<0.05","<0.01","<0.001","<0.0001"))
heat.a.age =  Legend(title = "Age", col_fun = col.age, at = c(25, 50, 75), 
                     labels = c("25", "50", "75"))

heat.a.gender = Legend(labels = c("male","female"), title = "Gender",
                    legend_gp = gpar(fill = col.gender,ncol = 1))



#
# legend setting
#

heat.annot.row  = rowAnnotation(
 
  annotation_name_side = "bottom"
)


heat.annot.left  = rowAnnotation(
  `FC(U/NC)` = anno_barplot(sig$fc1, gp = gpar(fill = ifelse(sig$fc1 > 0,"red2","steelblue3")),width = unit(1, "cm")),
  `FC(CRC/U)` = anno_barplot(sig$fc2,gp = gpar(fill = ifelse(sig$fc1 > 0,"red2","steelblue3")),width = unit(1, "cm")), 
  `p(U/NC)` = anno_simple(-log10(sig$`pvalue.U/NC`),col = col.pvalue,pch = pch.1,border = T),
  `p(CRC/U)` = anno_simple(-log10(sig$`pvalue.CRC/U`),col = col.pvalue,pch = pch.2,border = T),
  annotation_name_side = "top"
)




#
# heatmap
#

split <- annot.sample %>% select(Group)
split$Group <- factor(split$Group,levels = unique(split$Group),ordered = T)

heat.1 <-
  Heatmap(heat,col = col.heat,name = "z-score",border = T,
          left_annotation = heat.annot.left,
          #right_annotation = heat.annot.row,
          top_annotation = heat.annot.top,
          column_split = split$Group,

          row_split = sig.pro$regulated,
          show_column_names = F,
          show_row_names = T,
          cluster_columns = F,
          cluster_rows = F)



pdf("../result/1.global.protein/sig.pro.pdf",height = 12,width = 10)
draw(heat.1, 
     annotation_legend_list = list(heat.a.p,
                                   heat.a.sig,
                                   heat.a.age,
                                   heat.a.gender),
     merge_legend = TRUE,heatmap_legend_side = "right", annotation_legend_side = "right",
     padding = unit(c(2, 3, 2, 30), "mm"))
dev.off()

#-------------------------------------------------
# result 7 validation of Fudan discovery cohort
#-------------------------------------------------





to.scale <- df.q %>%  mutate(log = log2(int)) %>% left_join(df.name) %>% 
  select(Sample,genename,log) %>% 
  spread(genename,log)

scale.sh <- to.scale %>% select(-Sample) %>% scale() %>% bind_cols(Sample=to.scale$Sample) %>% 
  gather(ID,scale,-Sample) %>% 
  left_join(sample.dis) %>% 
  mutate(group = paste0("c1.",Group))



sample.fudan  <- read.xlsx("../../public/Fudan_cohort//41467_2024_44911_MOESM7_ESM.xlsx",sheet = "A. Pre-treatment CRC and HC") %>% 
  mutate(sample = Firmina.ID) %>% 
  mutate(group = str_replace(Group,"pre-treatment ","")) %>% 
  mutate(group = paste0("c2.",group))







file.fd <- read.xlsx("../../public/Fudan_cohort//41467_2024_44911_MOESM6_ESM_proteinmatrix.xlsx",sheet = "A. The plasma discovery cohort") 

t.fd <- file.fd[-1,]
colnames(t.fd) <-  file.fd[1,]
df.fd <- t.fd %>% gather(sample,int,-`Gene symbol`) %>% mutate(int =as.numeric(int)) %>% 
  inner_join(sample.fudan,by = "sample") %>% 
  mutate(cohort = "Fudan",ID = `Gene symbol`)  


to.scale <- df.fd %>% mutate(log = log2(int +1)) %>% 
  select(sample,ID,log) %>% 
  spread(ID,log)

scale.fd <- to.scale %>% select(-sample) %>% scale() %>% bind_cols(sample=to.scale$sample) %>% 
  gather(ID,scale,-sample) %>% 
  left_join(sample.fudan)








df.target <- data.frame(ID = c("CRP","LDHA","APOA4","APOC3","APOF","C4B","CLEC3B","FERMT3","GP1BA","RAB11B"))



target.sh <- scale.sh %>% filter(ID %in% df.target$ID) %>% 
  # left_join(sample.sh,by = "sample") %>% 
  mutate(cohort = "This study") 
target.fd <- scale.fd %>% filter(ID %in% df.target$ID) %>% 
  # left_join(sample.fudan,by = "sample") %>% 
  mutate(cohort = "Li et al.")

df.q.target<- target.sh %>% bind_rows(target.fd) #%>%  bind_rows(target.cptac)


to.plot <- data.frame(group = c("c1.HC","c1.UC","c1.CRC","c2.HC","c2.CRC","c3.NC","c3.CRC")) %>% 
  left_join(df.q.target)
to.plot$group <- factor(to.plot$group,levels = unique(to.plot$group),ordered = T)
to.plot <- df.target %>% left_join(to.plot)
to.plot$ID <- factor(to.plot$ID,levels = unique(to.plot$ID),ordered = T)
to.plot$cohort <- factor(to.plot$cohort,levels = unique(to.plot$cohort),ordered = T)




library(ggsci)
library(ggpubr)
ggplot(to.plot,aes(group,scale,fill = cohort)) +
  geom_boxplot(outliers = F)+
  geom_jitter(alpha = 0.1,size =0.5) +
  facet_wrap(ID ~. ,nrow = 1,scales = "free") +
  stat_compare_means(comparisons = list(c("c1.NC","c1.UC"),
                                        c("c1.UC","c1.CRC"),
                                        c("c1.NC","c1.CRC"),
                                        c("c2.NC","c2.CRC")),
                     label = "p.signif") +
  scale_fill_jco() +
  scale_y_continuous(expand =  expansion(mult = c(0.1, 0.15) )) +#,
  #add = c(2, 0))) +
  labs(y = "Relative abundance") +
  theme_bw() +
  theme(legend.position = "top",
        axis.text.x = element_text(angle = 60,hjust = 1),
        axis.title.x = element_blank(),
        strip.background.x = element_blank())





ggsave("../result/1.global.protein/validation.fd.pdf",width = 14,height = 3)







