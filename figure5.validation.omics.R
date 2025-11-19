#---------------------
# 1. filtered protein and metabolite
# 2. chose annother algorithm
# 3. filtered sample
#---------------------
library(tidyverse)
library(openxlsx)
library(readxl)
library(pROC)
library(ggpubr)
library(randomForest)
library(caret)
library(pROC)
library(ggsci)
library(patchwork)

######################################################################
##
## metabolite and protein
##
##
## final 20250731
##
##
######################################################################


file.m <- read_excel("../../manuascript/supplementary/TableS3.metabolite.xlsx",sheet = "all_feature",skip = 0) 
file.p <- read_excel("../../manuascript/supplementary/TableS2.proteome.xlsx",sheet = "NormIntensity",skip = 1)
sample.dis <- read.xlsx("../../manuascript/supplementary/TableS1.sample.information.xlsx",sheet = "discovery") 
sample.val <- read.xlsx("../../manuascript/supplementary/TableS1.sample.information.xlsx",sheet = "validation1")


sig.met.file <- read.xlsx("../../manuascript/supplementary/TableS3.metabolite.xlsx",sheet = "DEM")

sig.met <- data.frame(MS2Metabolite = c("LysoPA 18:2")) %>% 
  left_join(sig.met.file) %>% mutate(molecule = MS2Metabolite) %>% 
  select(ID,molecule)

sig.pro <- data.frame(genename = c("APOA4","APOC3","APOF",
                                   "C4B","CSF1"))  %>% 
  left_join(file.p) %>%  mutate(molecule = genename) %>% 
  select(ID,molecule)


df.q.met <- file.m %>% select(ID,sample.dis$Sample) %>% 
  inner_join(sig.met) 
df.q.pro <- file.p %>% select(ID,sample.dis$Sample) %>% 
  inner_join(sig.pro)

df.q <- df.q.met %>% bind_rows(df.q.pro)

out <- df.q %>% gather(sample,int,-ID,-molecule)  

comparison  <- "CRC:HC;UC:HC;CRC:UC"
comlist <- str_split(comparison,";")[[1]]

result.roc.eachm <-data.frame()
for (com in comlist) {
  coma <- str_split(com,":")[[1]][1]
  comb <- str_split(com,":")[[1]][2]

  
  comout <- str_replace(com,":","-vs-")
  for(i in 1:length(unique(df.q$molecule))){
    i.m <- unique(df.q$molecule)[i]
    
    q.dis <- df.q   %>% gather(Sample,int,-ID,-molecule) %>% 
      filter(Sample %in% sample.dis$Sample) %>% left_join(sample.dis)
    
    
    i.mol <- q.dis %>% 
      filter(molecule == i.m) %>%   
      filter(Group ==coma | Group == comb)
    
    
    roc.obj <- roc(i.mol$Group,i.mol$int)
    df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
      mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
      mutate(comparison = comout ) %>% 
      mutate(data = paste0(i.m,": ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
    
    result.roc.eachm <- result.roc.eachm %>% bind_rows(df.roc)
  }
}








#-----------------------------------------
# discovery cohort
#-----------------------------------------
df.q.t <- df.q %>% gather(Sample,int,-ID,-molecule) 
to.scale <- df.q.t %>% select(-ID) %>% spread(molecule,int)
colnames(to.scale) <- str_replace_all(str_replace_all(colnames(to.scale)," ","_"),":","_")

# nc vs crc

to.sample <- sample.dis %>% filter(Group == "HC" | Group =="CRC") %>%
  mutate(Group = if_else(Group == "HC",0,1)) %>% select(Sample,Group)
to.train <- to.sample %>% left_join(to.scale) %>% select(-Sample) 
df.train <- to.train %>% select(-Group) %>% scale() %>% bind_cols(Group = to.sample$Group)



library(caret)
fitControl<-trainControl(method="repeatedcv",
                         number = 10,
                         repeats = 10,
                         classProbs = TRUE)
model <- train(Group~ #LysoPA_18_1 +
                 LysoPA_18_2 +CSF1 + C4B + APOF +APOA4 +APOC3,
               data= df.train,
               method = "glm",
               trControl = fitControl)

out <- summary(model)
out.p <- out$coefficients %>% as.data.frame() %>% 
  mutate(log =-log10( `Pr(>|t|)`)) %>% 
  bind_cols(molecule = str_replace_all(rownames(out$coefficients),"LysoPA_18_2","LysoPA 18:2") )%>% 
  select(molecule,log) %>% mutate(Group = "-log10(Pvalue)") %>%  spread(molecule,log) %>% select(-`(Intercept)`)




#model <- glm(group ~ ., family = , data = df.train)

library(ggradar)
ggradar(out.p)

ggsave("../result/4.pannel/logist.pvalue.png",width = 6,height = 6)
ggsave("../result/4.pannel/logist.pvalue.pdf",width = 6,height = 6)


model2 <- randomForest( Group ~., data = df.train,importance =T,proximity = T,ntree = 500)


pre <- predict(model, newdata = df.train[,-ncol(df.train)])
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.train$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)

df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(comparison = "CRC-vs-HC" ) %>% 
  mutate(data = paste0("Combine: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))


result.roc <- result.roc.eachm %>% bind_rows(df.roc)

# nc vs u
to.sample <- sample.dis %>% filter(Group == "HC" | Group =="UC") %>%
  mutate(Group = if_else(Group == "HC",0,1)) %>% select(Sample,Group)
to.test <- to.sample %>% left_join(to.scale) %>% select(-Sample) 
df.test <- to.test %>% select(-Group) %>% scale() %>% bind_cols(Group = to.sample$Group)


pre <- predict(model, newdata = df.test[,-ncol(df.test)])
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)

df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(comparison = "UC-vs-HC" ) %>% 
  mutate(data = paste0("Combine: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))

result.roc <- result.roc %>% bind_rows(df.roc)



# U vs crc
to.sample <- sample.dis %>% filter(Group == "UC" | Group =="CRC") %>%
  mutate(Group = if_else(Group == "UC",0,1)) %>% select(Sample,Group)
to.test <- to.sample %>% left_join(to.scale) %>% select(-Sample) 
df.test <- to.test %>% select(-Group) %>% scale() %>% bind_cols(Group = to.sample$Group)


pre <- predict(model, newdata = df.test[,-ncol(df.test)])
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)

df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(comparison = "CRC-vs-UC" ) %>% 
  mutate(data = paste0("Combine: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))

result.roc <- result.roc %>% bind_rows(df.roc)






to.plot <- result.roc %>% filter(comparison == "CRC-vs-HC") %>% mutate(comparison = "Discovery cohort\nHC(n=71), CRC(n=71)")
to.plot$data <- factor(to.plot$data,levels = unique(to.plot$data),ordered = T)

#p1 <- 
ggplot(to.plot,aes(x=FPR, y=TPR,col = data)) +
  geom_step( size=1, direction = "vh") +
  geom_segment(aes(x=0, xend=1, y=0, yend=1),lty = 3,col = "grey")  +
  scale_x_continuous(n.breaks = 6,limits = c(0,1))+
  scale_y_continuous(n.breaks = 6,limits = c(0,1))+ 
  labs(x = "False positive rate", y ="True positive rate", col = "") +
  facet_wrap(comparison ~.) +
  coord_fixed(1) +
  theme_bw() +
  theme(legend.position = c(0.7,0.25),legend.background = element_blank(),legend.text = element_text(size = 10),
        strip.background = element_rect(fill = "#334A8C"),
        strip.text = element_text(color = "white"),
        axis.text = element_text(size = 15),
        axis.title = element_text(size = 15),
        panel.grid = element_blank(),strip.text.x = element_text(size = 15)
  )

ggsave("../result/4.pannel/discovery1.pdf",width = 5.5,height = 5.5)


to.plot <- result.roc %>% filter(comparison == "UC-vs-HC") %>% mutate(comparison = "Discovery cohort\nHC(n=71), UC(n=65)")
to.plot$data <- factor(to.plot$data,levels = unique(to.plot$data),ordered = T)

ggplot(to.plot,aes(x=FPR, y=TPR,col = data)) +
  geom_step( size=1, direction = "vh") +
  geom_segment(aes(x=0, xend=1, y=0, yend=1),lty = 3,col = "grey")  +
  scale_x_continuous(n.breaks = 6,limits = c(0,1))+
  scale_y_continuous(n.breaks = 6,limits = c(0,1))+ 
  labs(x = "False positive rate", y ="True positive rate", col = "") +
  facet_wrap(comparison ~.) +
  coord_fixed(1) +
  theme_bw() +
  theme(legend.position = c(0.7,0.25),legend.background = element_blank(),legend.text = element_text(size = 10),
        strip.background = element_rect(fill = "#334A8C"),
        strip.text = element_text(color = "white"),
        axis.text = element_text(size = 15),
        axis.title = element_text(size = 15),
        panel.grid = element_blank(),strip.text.x = element_text(size = 15)
  )

ggsave("../result/4.pannel/discovery2.pdf",width = 5.5,height = 5.5)


to.plot <- result.roc %>% filter(comparison == "CRC-vs-UC") %>% mutate(comparison = "Discovery cohort\nUC(n=65), CRC(n=71)")
to.plot$data <- factor(to.plot$data,levels = unique(to.plot$data),ordered = T)

ggplot(to.plot,aes(x=FPR, y=TPR,col = data)) +
  geom_step( size=1, direction = "vh") +
  geom_segment(aes(x=0, xend=1, y=0, yend=1),lty = 3,col = "grey")  +
  scale_x_continuous(n.breaks = 6,limits = c(0,1))+
  scale_y_continuous(n.breaks = 6,limits = c(0,1))+ 
  labs(x = "False positive rate", y ="True positive rate", col = "") +
  facet_wrap(comparison ~.) +
  coord_fixed(1) +
  theme_bw() +
  theme(legend.position = c(0.7,0.25),legend.background = element_blank(),legend.text = element_text(size = 10),
        strip.background = element_rect(fill = "#334A8C"),
        strip.text = element_text(color = "white"),
        axis.text = element_text(size = 15),
        axis.title = element_text(size = 15),
        panel.grid = element_blank(),strip.text.x = element_text(size = 15)
  )

ggsave("../result/4.pannel/discovery3.pdf",width = 5.5,height = 5.5)




#-----------------------------------------
# validation cohort 1, mass spectrometer
#-----------------------------------------
df.q.met <- file.m %>% select(ID,sample.val$Sample) %>% 
  inner_join(sig.met) 
df.q.pro <- file.p %>% select(ID,sample.val$Sample) %>% 
  inner_join(sig.pro)

df.q <- df.q.met %>% bind_rows(df.q.pro)


result.roc.val <- data.frame()




df.q.t <- df.q %>%  gather(Sample,int,-ID,-molecule)
to.scale <- df.q.t %>% select(-ID) %>% spread(molecule,int)
colnames(to.scale) <- str_replace_all(str_replace_all(colnames(to.scale)," ","_"),":","_")


to.sample <- sample.val %>% filter(Group == "HC" | Group =="CRC") %>%
  mutate(Group = if_else(Group == "HC",0,1)) %>% select(Sample,Group)
to.test <- to.sample %>% left_join(to.scale) %>% select(-Sample) 
df.test <- to.test %>% select(-Group) %>% scale() %>% bind_cols(Group = to.sample$Group)

pre <- predict(model, newdata = df.test[,-ncol(df.test)])
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)

df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(comparison = paste0("CRC-vs-HC: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))

result.roc.val <- result.roc.val %>% bind_rows(df.roc)



to.sample <- sample.val %>% filter(Group == "HC" | Group =="UC") %>%
  mutate(Group = if_else(Group == "HC",0,1)) %>% select(Sample,Group)
to.test <- to.sample %>% left_join(to.scale) %>% select(-Sample) 
df.test <- to.test %>% select(-Group) %>% scale() %>% bind_cols(Group = to.sample$Group)

pre <- predict(model, newdata = df.test[,-ncol(df.test)])
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)

df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(comparison = paste0("UC-vs-HC: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.val <- result.roc.val %>% bind_rows(df.roc)



to.sample <- sample.val %>% filter(Group == "UC" | Group =="CRC") %>%
  mutate(Group = if_else(Group == "UC",0,1)) %>% select(Sample,Group)
to.test <- to.sample %>% left_join(to.scale) %>% select(-Sample) 
df.test <- to.test %>% select(-Group) %>% scale() %>% bind_cols(Group = to.sample$Group)

pre <- predict(model, newdata = df.test[,-ncol(df.test)])
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)

df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(comparison = paste0("CRC-vs-UC: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))

result.roc.val <- result.roc.val %>% bind_rows(df.roc)


to.plot <- result.roc.val %>%   mutate(data = "Validation cohort1\nHC(n=30), UC(n=34), CRC(n=37)" ) 
to.plot$comparison <- factor(to.plot$comparison,levels = unique(to.plot$comparison),ordered = T)

ggplot(to.plot,aes(x=FPR, y=TPR,col = comparison)) +
  geom_step( size=1, direction = "vh") +
  geom_segment(aes(x=0, xend=1, y=0, yend=1),lty = 3,col = "grey")  +
  scale_x_continuous(n.breaks = 6,limits = c(0,1))+
  scale_y_continuous(n.breaks = 6,limits = c(0,1))+ 
  scale_color_bmj() +
  labs(x = "False positive rate", y ="True positive rate", col = "") +
  facet_wrap(data ~.) +
  coord_fixed(1) +
  theme_bw() +
  theme(legend.position = c(0.65,0.25),legend.background = element_blank(),legend.text = element_text(size = 10),
        strip.background = element_rect(fill = "#F8AB61"),
        strip.text = element_text(color = "white"),
        axis.text = element_text(size = 15),
        axis.title = element_text(size = 15),
        panel.grid = element_blank(),strip.text.x = element_text(size = 15)
  )


ggsave("../result/4.pannel/validation1.pdf",width = 5.5,height = 5.5)




#-----------------------------------------
# validation cohort 2. targeted
#-----------------------------------------

df.q.val2 <- read_excel("../../manuascript/supplementary/TableS4.validation.xlsx") 
  
c3 <- df.q.val2 %>% group_by(sample,group) %>% summarise() %>% group_by(group) %>% summarise(n=n()) %>% ungroup() %>% 
  mutate(label = paste0(group,"(n=",n,")"),cohort = "1") %>% 
  group_by(cohort) %>% summarise(count = paste(label,collapse = ", ")) %>% ungroup() %>% 
  select(count) %>% as.character()



df.q <- df.q.val2 %>% mutate(dataset ="validation")

to.scale <- df.q %>% 
  select(-dataset) %>% 
  filter(group == "HC" | group == "CRC") %>% 
  mutate(group = if_else(group == "HC",0,1))  %>% 
  select(-sample) 

df.test <- to.scale %>% select(-group) %>% scale() %>% bind_cols(group = to.scale$group)

pre <- predict(model, newdata = df.test[,-ncol(df.test)])
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$group))
roc.obj<-roc(to.roc$ori,to.roc$pre)

df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(comparison = paste0("CRC-vs-HC: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))



result.roc.val <- result.roc.val %>% bind_rows(df.roc)



to.scale <- df.q %>%
  select(-dataset) %>% 
  filter(group == "HC" | group == "UC") %>% 
  mutate(group = if_else(group == "HC",0,1))  %>% 
  select(-sample) 

df.test <- to.scale %>% select(-group) %>% scale() %>% bind_cols(group = to.scale$group)

pre <- predict(model, newdata = df.test[,-ncol(df.test)])
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$group))
roc.obj<-roc(to.roc$ori,to.roc$pre)

df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(comparison = paste0("UC-vs-HC: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))

result.roc.val <- result.roc.val %>% bind_rows(df.roc)



to.scale <- df.q %>% 
  select(-dataset) %>% 
  filter(group == "UC" | group == "CRC") %>% 
  mutate(group = if_else(group == "UC",0,1))  %>% 
  select(-sample) 

df.test <- to.scale %>% select(-group) %>% scale() %>% bind_cols(group = to.scale$group)

pre <- predict(model, newdata = df.test[,-ncol(df.test)])
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$group))
roc.obj<-roc(to.roc$ori,to.roc$pre)

df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(comparison = paste0("CRC-vs-UC: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.val <- result.roc.val %>% bind_rows(df.roc)




cohort <- df.q %>% group_by(sample,group) %>% summarise() %>% ungroup() %>% 
  group_by(group) %>% summarise(n=n())
to.plot <- result.roc.val %>%   mutate(data = paste0("Validation cohort2\n",c3) ) 
to.plot$comparison <- factor(to.plot$comparison,levels = unique(to.plot$comparison),ordered = T)

ggplot(to.plot,aes(x=FPR, y=TPR,col = comparison)) +
  geom_step( size=1, direction = "vh") +
  geom_segment(aes(x=0, xend=1, y=0, yend=1),lty = 3,col = "grey")  +
  scale_x_continuous(n.breaks = 6,limits = c(0,1))+
  scale_y_continuous(n.breaks = 6,limits = c(0,1))+ 
  scale_color_bmj() +
  labs(x = "False positive rate", y ="True positive rate", col = "") +
  facet_wrap(data ~.) +
  coord_fixed(1) +
  theme_bw() +
  theme(legend.position = c(0.65,0.25),legend.background = element_blank(),legend.text = element_text(size = 10),
        strip.background = element_rect(fill = "#78A9CD"),
        strip.text = element_text(color = "white"),
        axis.text = element_text(size = 15),
        axis.title = element_text(size = 15),
        panel.grid = element_blank(),strip.text.x = element_text(size = 15)
  )


ggsave("../result/4.pannel/validation2.pdf",width = 5.5,height = 5.5)







save(model,file = "../result/4.pannel/model.protein.metabolite")

