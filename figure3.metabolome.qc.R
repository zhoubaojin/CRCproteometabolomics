setwd("D:/project/omics_colon_cancer/analysis_2024/bin/")

#--------------------------------
# 1. perform PCA and plsda
# 2. significiant metabolite and overlap
# 3. complex heatmap of gradient change metabolite
#
#--------------------------------


library(tidyverse)
library(openxlsx)
library(ComplexHeatmap)
library(ggpubr)
library(RColorBrewer)


sample <- read.xlsx("../../manuascript/supplementary/TableS1.sample.information.xlsx",sheet = "MSinjection") 
sample.dis <- sample %>% filter(Batch == "Discovery cohort")
#sample.val <- sample %>% filter(Batch == "Validation cohort")


col.class <- c("#78A9CD","#F8AB61","#C93735","#334A8C")
names(col.class) <- c("HC","UC","CRC","QC")

sample.noqc <- sample.dis %>% filter(Group != "QC")

##-------------------------
## figure1 pca for QC
##-------------------------
score <- read_delim("../../raw/metabolome/serum_308-metabolomics-report/data/3.MetaboliteQuantification/combine.pca.score.xls") %>% 
  mutate(Sample = sample) %>% left_join(sample.dis)

pc1 <- colnames(score)[2]
pc2 <- colnames(score)[3]

colnames(score)[c(2:3)] <- c("PC1","PC2")
to.plot <- data.frame(Group =  c("HC","UC","CRC","QC")) %>%   left_join(score)
to.plot$class <- factor(to.plot$Group,levels = unique(to.plot$Group),ordered = T)
ggscatter(to.plot, x = "PC1", y = "PC2",
          color  = "class",
          ellipse = TRUE,
          size =1) +

  geom_vline(xintercept = 0,lty = 3,col = "grey")+
  geom_hline(yintercept = 0,lty = 3,col = "grey")+
  scale_y_continuous(expand = c(0.2,0.2)) +
  scale_color_manual(values = col.class) +
  scale_fill_manual(values = col.class) +
  labs(x = pc1,
       y = pc2,
       col = "",
       fill = "")+
  theme_classic() +
  theme(legend.position = c(0.5,0.92),legend.background = element_blank(),
        legend.direction = "horizontal",
        panel.grid = element_blank()) 

ggsave("../result/2.global.metabolite/q.pca.pdf",width = 3,height = 3)




load("../../raw/proteome/plsda.rda")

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

col.class.noqc  <- col.class[c(1:3)]

to.plot <- data.frame(Group =  c("HC","UC","CRC","QC")) %>%   left_join(df.score)
to.plot$class <- factor(to.plot$Group,levels = unique(to.plot$Group),ordered = T)
ggscatter(to.plot, x = "p1", y = "p2",
          color  = "class",fill = "class",
          ellipse = TRUE,
          size =1) +
  
  geom_vline(xintercept = 0,lty = 3,col = "grey")+
  geom_hline(yintercept = 0,lty = 3,col = "grey")+
  scale_y_continuous(expand = c(0.2,0.2)) +
  scale_color_manual(values = col.class.noqc) +
  scale_fill_manual(values = col.class.noqc) +
  labs(x = paste0("PC1(",scorex,"%)"),y = paste0("PC2(",scorey,"%)"),col = "",fill = "") +
  theme_classic() +
  theme(legend.position = c(0.5,0.9),legend.background = element_blank(),
        legend.direction = "horizontal",
        panel.grid = element_blank()) 
ggsave("../result/2.global.metabolite/q.plsda.pdf",width = 3,height = 3)



y1 <- oplsda@suppLs[["permMN"]][, "R2Y(cum)"]
y2 <- oplsda@suppLs[["permMN"]][, "Q2(cum)"]
df.cor <- data.frame(cor = x1, R2 = y1, Q2 = y2)
df.cor$cor <- abs(df.cor$cor)
df.cor <- df.cor[order(df.cor$cor), ]
lm.r <- lm(I(R2 - r2y) ~ I(cor - 1) + 0, data = df.cor)
lm.q <- lm(I(Q2 - q2y) ~ I(cor - 1) + 0, data = df.cor)
int.R <- predict(lm.r, newdata = list(cor = 0)) + r2y
int.Q <- predict(lm.q, newdata = list(cor = 0)) + q2y

df.cor.plot <- df.cor %>%  gather(Type,Value,-cor)
ggplot(df.cor.plot,aes(cor,Value,col = Type)) +
  geom_point() +
  scale_color_manual(values = c("red","blue"))  +
  geom_abline(slope = coef(lm.r),intercept = int.R,lty = 3,col = "blue") +
  geom_abline(slope = coef(lm.q),intercept = int.Q,lty = 3,col = "red") +
  theme_classic() +
  labs(col = "") +
  theme(legend.position = c(0.8,0.2))

#ggsave("../result/1.global.metabolite/q.plsda.test.png",width = 3,height = 3)


df.vip <- data.frame(ID = names(oplsda@vipVn),
                    VIP = oplsda@vipVn)






#-----------------------
#
# comparison
#
#-----------------------




df.1 <- read_delim("../metabolome//discovery.U_NC.all.xls") %>% 
  mutate(regulated = if_else(wilcox.test_p.value < 0.05 & ratio >2,"sig.up",
                             if_else(wilcox.test_p.value < 0.05 & ratio >1, "up",
                                     if_else(wilcox.test_p.value < 0.05 & ratio <0.5 ,"sig.down",
                                             if_else(wilcox.test_p.value < 0.05 & ratio <1,"down","none")))))
df.2 <- read_delim("../metabolome//discovery.CRC_U.all.xls")%>% 
  mutate(regulated = if_else(wilcox.test_p.value < 0.05 & ratio >2,"sig.up",
                             if_else(wilcox.test_p.value < 0.05 & ratio >1, "up",
                                     if_else(wilcox.test_p.value < 0.05 & ratio <0.5 ,"sig.down",
                                             if_else(wilcox.test_p.value < 0.05 & ratio < 1,"down","none")))))


df.1 %>% group_by(regulated ) %>% summarise(n=n()) %>%mutate(reg = paste0(regulated,"(n=",n,")")) 

ggplot(df.1,aes(log2(ratio),-log10(wilcox.test_p.value))) +
  geom_point(aes(col = regulated,size = regulated)) +
  scale_size_manual(values = c(1,0.1,1,1,1)) +
  scale_color_manual(values =c("steelblue2","grey","steelblue4","red3","pink2")) +
  annotate(geom = "text",x = -6, y = 28,label = "HC enriched\nFC>2: n=271\nFC>1: n=2,057",hjust = 0,size =3) +
  annotate(geom = "text",x = 6, y = 28,label = "UC enriched\nFC>2: n=207\nFC>1: n=1,806",hjust =1,size =3) +
  xlim(-6,6)+
  ylim(0,30) +
  geom_vline(xintercept = c(-1,1),lty = 3) +
  geom_hline(yintercept = -log10(0.05),lty = 3) +
  labs(x = expression(log[2]*'(Fold change)'),y = expression(-log[10]*'('*italic(P)*' value)'),size = "",color= "") +
  theme_classic() +
  theme(legend.position = "none",
        legend.background = element_blank())

ggsave("../result/2.global.metabolite//comparison.1.pdf",width = 3,height = 3)

df.2 %>% group_by(regulated ) %>% summarise(n=n()) %>%mutate(reg = paste0(regulated,"(n=",n,")")) 

ggplot(df.2,aes(log2(ratio),-log10(wilcox.test_p.value))) +
  geom_point(aes(col = regulated,size = regulated)) +
  scale_size_manual(values = c(1,0.1,1,1,1)) +
  scale_color_manual(values =c("steelblue2","grey","steelblue4","red3","pink2")) +
  annotate(geom = "text",x = -6, y = 28,label = "UC enriched\nFC>2: n=1,367\nFC>1: n=2,387",hjust = 0,size =3) +
  annotate(geom = "text",x = 6, y = 28,label = "CRC enriched\nFC>2: n=403   \nFC>1: n=2,332",hjust =1,size =3) +
  xlim(-6,6)+ ylim(0,30) +
  geom_vline(xintercept = c(-1,1),lty = 3) +
  geom_hline(yintercept = -log10(0.05),lty = 3) +
  labs(x = expression(log[2]*'(Fold change)'),y = expression(-log[10]*'('*italic(P)*' value)'),size = "",color= "") +
  theme_classic() +
  theme(legend.position = "none",
        legend.background = element_blank())

ggsave("../result/2.global.metabolite//comparison.2.pdf",width = 3,height = 3)





df.1.up <- df.1 %>% filter(regulated  == "up" | regulated == "sig.up") %>% arrange(desc(ratio))
df.1.do <- df.1 %>% filter(regulated  == "down" | regulated == "sig.down") %>% arrange(desc(ratio))
df.2.up <- df.2 %>% filter(regulated  == "up" | regulated == "sig.up") %>% arrange(desc(ratio))
df.2.do <- df.2 %>% filter(regulated  == "down" | regulated == "sig.down") %>% arrange(desc(ratio))

ggVennDiagram::ggVennDiagram(list(`UC/HC\ndown` = df.1.do$ID,
                                  `UC/HC\nup` = df.1.up$ID, 
                                  `CRC/UC\nup` = df.2.up$ID,
                                  `CRC/UC\ndown` = df.2.do$ID),
                             label = "count",label_alpha = 0,set_color = c("#1F78B4","#33A02C","#B2DF8A","#A6CEE3")
) +
  scale_x_continuous(expand = c(0.1,0.1)) +
  scale_y_continuous(expand = c(0.1,0.1)) +
  scale_fill_gradient(low = "white",high = "white")+
  theme(legend.position = "none")
ggsave("../result/2.global.metabolite//comparison.venn.pdf",width = 4,height = 4)








#----------------------------
#
#
# 3.complexheatmap
#
#
#----------------------------

file <- read.xlsx("../../manuascript/supplementary/TableS3.metabolite.xlsx",sheet = "all_feature")
df.q <- file %>% select(ID,sample.noqc$Sample) %>% 
  gather(Sample,int,-ID)  %>% left_join(sample.dis)

to.scale <- file %>% select(ID,sample.noqc$Sample) %>% 
  gather(sample,int,-ID) %>% spread(ID,int) 

df.scale <- to.scale %>% select(-sample) %>% scale() %>% bind_cols(Sample= to.scale$sample) %>% 
  gather(ID,scale,-Sample)  %>% left_join(sample)



df.met <- read.xlsx("../../manuascript/supplementary/TableS3.metabolite.xlsx",sheet = "DEM") %>% 
  mutate(regulated = if_else(regulated == "up","Increase gradually","Decrease gradually")) %>% 
  arrange(regulated,MS2superclass,MS2class,MS2Metabolite)
df.sample <- read.xlsx("../../manuascript/supplementary/TableS1.sample.information.xlsx",sheet = "discovery") %>% 
  select(Sample,Group,Age,Gender)




target.met <-  data.frame(Group =  c("HC","UC","CRC")) %>%   left_join(df.scale) %>% filter(ID %in% df.met$ID)
target.met$Sample <- factor(target.met$Sample,levels = unique(target.met$Sample),ordered = T)

to.heat <- df.met %>% select(ID,MS2Metabolite) %>% left_join(target.met)
to.heat$MS2Metabolite <- factor(to.heat$MS2Metabolite,levels = unique(to.heat$MS2Metabolite),ordered = T)

to.heat <- to.heat %>% select(MS2Metabolite,Sample,scale) %>%  spread(Sample,scale)
heat <- to.heat %>% select(-MS2Metabolite) %>% as.matrix()
row.names(heat) <- to.heat$MS2Metabolite

heat[heat > 3] <- 3
heat[heat < -3] <- -3

#pheatmap(heat,cluster_rows = T,cluster_cols = F)
sample.class <- df.sample 


heat.annot.top = HeatmapAnnotation(
  Age = anno_simple(sample.class$Age),
  Gender = anno_simple(sample.class$Gender)
)


#
# legend color
#
col.met <- brewer.pal(9,"Paired")
names(col.met) <- unique(df.met$MS2superclass)
annot.col <- list(Class = col.met)


sig <- df.met %>% 
  mutate(sig1 = if_else(p1 < 0.0001,"****",
                        if_else(p1 < 0.001,"***",
                                if_else(p1 < 0.01,"**",
                                        if_else(p1 < 0.05,"*",""))))) %>% 
  mutate(sig2 = if_else(p2 < 0.0001,"****",
                        if_else(p2 < 0.001,"***",
                                if_else(p2 < 0.01,"**",
                                        if_else(p2 < 0.05,"*",""))))) %>% 
  mutate(fc1 = log2(r1),fc2 = log2(r2))

sig$p1[sig$p1 < 0.0001] <- 0.0001
sig$p2[sig$p2 < 0.0001] <- 0.0001
pch.1 <- sig$sig1
pch.2 <- sig$sig2



col.heat <- colorRampPalette(c("blue","white","red"))(200)
col.pvalue = circlize::colorRamp2(c( 1, 2, 3, 4), c("green", "white", "yellow","red")) 
col.age <-circlize::colorRamp2(c( 25, 50, 75), c("#D0D1E6", "#67A9CF","#016450")) 




annot.sample <- data.frame(Sample = colnames(heat)) %>% 
  left_join(df.sample)

row.names(annot.sample) <- annot.sample$Sample

col.class <- c("#78A9CD","#F8AB61","#C93735")
names(col.class) <- unique(annot.sample$Group)
col.gender <- c("wheat","wheat4")
names(col.gender) <- c("female","male")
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



heat.a.met = Legend(labels = unique(df.met$MS2superclass), title = "Class",
                    legend_gp = gpar(fill = col.met),ncol = 2)


#
# legend setting
#

heat.annot.row  = rowAnnotation(
  `FC(U/NC)` = anno_barplot(sig$fc1, gp = gpar(fill = ifelse(sig$fc1 > 0,"red2","steelblue3")),width = unit(2, "cm")),
  `FC(CRC/U)` = anno_barplot(sig$fc2,gp = gpar(fill = ifelse(sig$fc1 > 0,"red2","steelblue3")),width = unit(2, "cm")), 
  `p(U/NC)` = anno_simple(-log10(sig$p1),col = col.pvalue,pch = pch.1,border = T),
  `p(CRC/U)` = anno_simple(-log10(sig$p2),col = col.pvalue,pch = pch.2,border = T),
  class = anno_simple(sig$MS2superclass,col = col.met,border = T),
  
  annotation_name_side = "top"
)







#
# heatmap
#

split <- annot.sample %>% select(Group)
split$Group <- factor(split$Group,levels = unique(split$Group),ordered = T)

heat.1 <-
Heatmap(heat,col = col.heat,name = "z-score",border = T,
        left_annotation = heat.annot.row,
        top_annotation = heat.annot.top,
        column_split = split$Group,
        row_split = df.met$regulated,
        show_column_names = F,
        show_row_names = T,
        cluster_columns = F,
        cluster_rows = F)


# png("../result/2.global.metabolite/sig.met.png",res = 300,units = "cm",width = 40,height = 40)
# draw(heat.1, 
#      annotation_legend_list = list(heat.a.p,
#                                    heat.a.sig,
#                                    heat.a.met),
#      merge_legend = TRUE,heatmap_legend_side = "bottom", annotation_legend_side = "bottom",
#      padding = unit(c(2, 3, 2, 30), "mm"))
# dev.off()

pdf("../result/2.global.metabolite/sig.met.pdf",width = 14,height = 14)
draw(heat.1, 
     annotation_legend_list = list(
       heat.a.age,
       heat.a.gender,
       heat.a.p, heat.a.sig,
                                   heat.a.met
                                  ),
     merge_legend = TRUE,heatmap_legend_side = "bottom", annotation_legend_side = "bottom",
     padding = unit(c(2, 3, 2, 30), "mm"))
dev.off()


df.met %>% group_by(regulated,MS2superclass) %>% summarise(n=n())





#----------------------------
#
# 4. class count
#
#---------------------------
df.met <- read.xlsx("../../manuascript/supplementary/TableS3.metabolite.xlsx",sheet = "DEM") %>% 
  mutate(regulated = if_else(regulated == "up","Increase gradually","Decrease gradually")) %>% 
  arrange(regulated,MS2superclass,MS2class,MS2Metabolite)

col.met <- brewer.pal(9,"Paired")
names(col.met) <- unique(df.met$MS2superclass)
annot.col <- list(Class = col.met)

count.reg <- df.met %>% 
  group_by(regulated) %>% summarise(count.reg = n()) 


count.up <- df.met %>% filter(regulated == "Increase gradually") 

data <- count.up %>% 
  group_by(MS2superclass,regulated) %>% summarise(n=n() ) %>% ungroup() %>%
  left_join(count.reg) %>% mutate(fraction = n/count.reg) %>%
  mutate(
    Category = as.character(MS2superclass),
    ymax = cumsum(fraction),
    label = paste0(Category," (",round(fraction*100,1),"%)") ) 


data$ymin <- c(0, head(data$ymax, n=-1))
data$labelPosition <- (data$ymax + data$ymin) / 2

p1 <- 
ggplot(data, aes(ymax=ymax, ymin=ymin, xmax=4, xmin=3, fill=Category)) +
  geom_rect() +
  annotate(x = 1,y = 0.1,geom = "text",label = "Increase" )+
  scale_fill_manual(values = col.met)+
  coord_polar(theta="y") +
  xlim(c(1, 4)) +
  theme_void() +
  theme(legend.position = "none")





count.up <- df.met %>% filter(regulated == "Decrease gradually") 
data <- count.up %>% 
  group_by(MS2superclass,regulated) %>% summarise(n=n() ) %>% ungroup() %>%
  left_join(count.reg) %>% mutate(fraction = n/count.reg) %>%
  mutate(
    Category = as.character(MS2superclass),
    ymax = cumsum(fraction),
    label = paste0(Category," (",round(fraction*100,1),"%)") ) 


data$ymin <- c(0, head(data$ymax, n=-1))
data$labelPosition <- (data$ymax + data$ymin) / 2

p2 <- 
  ggplot(data, aes(ymax=ymax, ymin=ymin, xmax=4, xmin=3, fill=Category)) +
  geom_rect() +
  scale_fill_manual(values = col.met)+
  annotate(x = 1,y = 0.1,geom = "text",label = "Decrease" )+
  coord_polar(theta="y") +
  xlim(c(1, 4)) +
  theme_void() +
  theme(legend.position = "right")


p1 +p2
ggsave("../result/2.global.metabolite/sig.met.class.pdf",width = 6,height = 2.5)

#--------------------------
#
#
#
# 5.KEGG pathway
#
#
#
#--------------------------
#load("D:/software/metabolite/MS1/KEGG/kegg.compound2pathway.Rda")
df.kegg <- readRDS("D:/software/metabolite/MS1/KEGG/V114/kegg.compound2pathway.Rda")

t1 <- df.kegg$pathway %>% group_by(term)  %>% summarise()
t2 <- df.kegg$compound %>% group_by(compound) %>% summarise()
t3 <- df.kegg$name

df.sig <- openxlsx::read.xlsx("../../manuascript/supplementary/TableS3.metabolite.xlsx",sheet = "DEM") 


sig.count  <- df.sig %>% 
  group_by(regulated) %>% summarise(count.sig = n())
count.bg <- df.kegg$compound %>% group_by(compound) %>% summarise() %>% nrow()

feature.to.term  <- df.sig %>% 
  separate_rows(MS2kegg,sep = ";") %>% 
  filter(!is.na(MS2kegg)) %>% filter(MS2kegg != "null") %>% filter(MS2kegg != "-") %>% 
  left_join(df.kegg$compound,by = c("MS2kegg" = "compound")) %>% filter(kingdom == "animal") 

term.feature <- feature.to.term %>% group_by(regulated,term) %>% summarise(num.feature = n(),metabolite = paste(MS2Metabolite,collapse = ";"))


to.term <- feature.to.term %>% group_by(regulated,term,MS2kegg) %>% summarise() %>% 
  group_by(regulated,term) %>% summarise(count = n(),compound = paste(MS2kegg,collapse = ";")) %>%
  left_join(term.feature,by =c("regulated","term")) %>% 
  left_join(df.kegg$pathway,by = "term")%>% filter(kingdom == "animal") %>% 
  left_join(sig.count) %>% 
  group_by(regulated,level1id,level1,level2id,level2,termid,term,metabolite,compound,num.feature,count,background) %>%
  summarise(pvalue = phyper(count,background,count.bg -background,count.sig, lower.tail = F,log.p = F))

to.term$qvalue <- p.adjust(to.term$pvalue,method = "BH",n = nrow(to.term))
openxlsx::write.xlsx(x = to.term,file = "../result/2.global.metabolite/kegg.xlsx")

to.plot <- to.term %>% 
  filter(qvalue < 0.05) %>% 
  filter(term != "Metabolic pathways") %>% 
  filter(term != "Insulin resistance") %>% 
  filter(term != "Type II diabetes mellitus") %>% 
  filter(term != "Diabetic cardiomyopathy") %>% 
  filter(term != "Pathogenic Escherichia coli infection") %>% 
  filter(term != "African trypanosomiasis") %>% 
  filter(term != "Lipid and atherosclerosis") %>% 
  mutate(log = if_else(regulated == "up",-log10(qvalue),log10(qvalue))) %>% 
  mutate(just = if_else(regulated == "up",0,1)) %>% 
  arrange(level1id,desc(regulated),desc(qvalue))
label <- to.plot %>% group_by(term) %>% top_n(n= 1,wt = log) %>% arrange(level1id)
label$level1 <- factor(label$level1,levels = unique(label$level1),ordered = T)

to.plot$term <- factor(to.plot$term,levels = unique(to.plot$term),ordered = T)
to.plot$level1 <- factor(to.plot$level1,levels = unique(to.plot$level1),ordered = T)



pathway.label <- to.plot %>% group_by(level1) %>% summarise() %>% 
  mutate(pos.x = if_else(level1 == "Cellular Processes", -Inf,-Inf),
         hjust = if_else(level1 == "Cellular Processes",0,0))

ggplot(to.plot,aes(log,term) )+
  annotate("rect", xmin = 0, xmax = Inf, ymin = -Inf, ymax = Inf, fill = 'red',alpha = 0.1) +
  annotate("rect", xmin = 0, xmax = -Inf, ymin = -Inf, ymax = Inf, fill = 'blue',alpha = 0.1) +
  geom_bar(aes(fill = level1),col = "grey",stat = "identity",alpha = 0.7) +
  geom_text(data = label,aes(0,term,label = term,hjust = just),size =3.5) +
  geom_text(data = pathway.label,aes(label = level1,col = level1, x = pos.x,y = -Inf,hjust = hjust), 
            vjust = -0.5, size =3.8, check_overlap = TRUE) +
  scale_fill_brewer(palette = "Set1") +
  scale_color_brewer(palette = "Set1") +
#  annotate(geom = "text",x = 2,y = "Glycerolipid metabolism",label = "Up-regulated",col = "red4",size = 4) +
#  annotate(geom = "text",x = -4,y = "Glycerolipid metabolism",label = "Down-regulated",col = "steelblue4",size = 4) +
  scale_x_continuous(labels = abs,limits = c(-4,4)) +
  facet_grid( level1 ~. ,scales = "free_y",space = "free_y") +
  labs(x = expression(paste("-log",{}[10],"(",italic(adj.Pval),")"))) +
  theme_bw() +
  theme(legend.position = "none",
        panel.grid = element_blank(),
        axis.title.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.y = element_blank(),
        strip.text.y = element_blank())

ggsave("../result/2.global.metabolite/comparison.kegg.png",height = 7,width = 7)


p1 <- to.plot %>% filter(regulated =="up") %>%
  group_by(regulated) %>% 
  top_n(15,wt = -pvalue) %>% 
  ggplot(aes(log,term)) +
  geom_bar(stat = "identity",aes(fill = level1),alpha = 0.2) +
  scale_fill_brewer(palette = "Set1")+
  geom_text(aes(0,term,label = term),hjust = 0) +
  labs(x = expression(paste("-log",{}[10],"(",italic(adj.Pval),")")),title = "Increase gradually") +
  theme_bw() +
  theme(legend.position = "none",
        axis.title.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.y = element_blank())

p2 <- to.plot %>% filter(regulated =="down") %>%
  mutate(log = -log) %>% 
  group_by(regulated) %>% 
  top_n(15,wt = -pvalue) %>% 
  ggplot(aes(log,term)) +
  geom_bar(stat = "identity",aes(fill = level1),alpha = 0.2) +
  scale_fill_brewer(palette = "Set1")+
  geom_text(aes(0,term,label = term),hjust = 0) +
  labs(x = expression(paste("-log",{}[10],"(",italic(adj.Pval),")")),title = "Decrease gradually") +
  theme_bw() +
  theme(legend.position = "none",
        axis.title.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.y = element_blank())

library(patchwork)
p2/p1
ggsave("../result/2.global.metabolite/comparison.kegg.pdf",height = 8,width = 5)





#--------------------
#
# target
#
#--------------------

file <- read.xlsx("../../manuascript/supplementary/TableS3.metabolite.xlsx",sheet = "all_feature")
df.q <- file %>% select(ID,sample.noqc$Sample) %>% 
  gather(Sample,int,-ID)  %>% left_join(sample.dis)


df.target <- c("L-Kynurenine","Creatinine","7alpha-Hydroxy-3-oxo-4-cholestenoic acid","PC(20:3/20:3)","Choline","LysoPA 18:2","Valproic acid","His-Phe")

target.q  <- df.met %>% filter(MS2Metabolite %in% df.target) %>%  
  select(ID,MS2Metabolite) %>% inner_join(df.q)%>% mutate(log = log10(int))


to.plot <- data.frame(Group = c("HC","UC","CRC")) %>% left_join(target.q)
to.plot$Group <- factor(to.plot$Group,levels = unique(to.plot$Group),ordered = T)                      
to.plot <- data.frame(MS2Metabolite = df.target) %>% left_join(to.plot) %>% 
  mutate(MS2Metabolite = str_replace(MS2Metabolite,"oxo-","\noxo"))
to.plot$MS2Metabolite <- factor(to.plot$MS2Metabolite,levels = unique(to.plot$MS2Metabolite),ordered = T)

ggplot(to.plot,aes(Group,log,fill = Group)) +
  geom_boxplot(outliers = F) +
  geom_jitter(alpha = 0.2,size =0.1) +
  facet_wrap(MS2Metabolite ~. ,scales = "free",nrow = 1) +
  scale_y_continuous(expand = c(0.1,0.1)) +
  scale_fill_manual(values = col.class) +
  ggpubr::stat_compare_means(comparisons = list(c("HC","UC"),c("UC","CRC"),c("HC","CRC")),label = "p.signif") +
  labs(y = expression(log[2]*'(Intensity)'),x = "") +
  theme_bw() +
  theme(strip.background.x  = element_blank(),
        legend.position = "none"        
        )


ggsave("../result/2.global.metabolite/sig.met.bp.pdf",width = 13,height = 2.5)
