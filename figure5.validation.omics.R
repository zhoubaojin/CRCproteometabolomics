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
## proteome
## metabolome
## CEA, CA19-9
## covariates
##
##
######################################################################


# sample and baseline information
sample.dis <- read_excel("./Supplementary Table 1.xlsx",sheet = "discovery",skip = 1) 
sample.val <- read_excel("./Supplementary Table 1.xlsx",sheet = "validation1",skip = 1)
sample.val2 <- read_excel("./Supplementary Table 1.xlsx",sheet = "validation2",skip = 1)

df.bl <- sample.dis %>% 
  bind_rows(sample.val) %>% 
  bind_rows(sample.val2) %>% 
  mutate(Smoke = if_else(Smoke == "Non-smoker" | Smoke == "No-smoker",0,1))


# CEA and CA19-19
df.elisa <- read.xlsx("elisa.xlsx")
colnames(df.elisa)[5] <- "CA19_9" 


# proteo-metabolome data
file.m <- read_excel("../3.metabolite.xlsx",sheet = "all_feature",skip = 0) 
file.p <- read_excel("../2.proteome.xlsx",sheet = "NormIntensity",skip = 1)

sig.met <- data.frame(ID = c("neg-M433T567"),molecule = c("LysoPA 18:2"))
sig.pro <- data.frame(genename = c("APOA4","APOC3","APOF","C4B","CSF1"))  %>% 
  left_join(file.p) %>%  mutate(molecule = genename) %>% 
  select(ID,molecule)

df.q.met <- file.m %>% select(ID,sample.dis$Sample,sample.val$Sample) %>% 
  inner_join(sig.met) 
df.q.pro <- file.p %>% select(ID,sample.dis$Sample,sample.val$Sample) %>% 
  inner_join(sig.pro)

df.q <- df.q.met %>% bind_rows(df.q.pro)
out <- df.q %>% gather(sample,int,-ID,-molecule)  

# target detection data
df.q.val2 <- read_excel("../4.validation.xlsx") 




vars <- c("LysoPA_18_2","CSF1","C4B", "APOF","APOA4", "APOC3", "CEA","CA19_9")
covars <- c("Age","Gender" ,"BMI" ,"Smoke")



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





df.cea <- read.csv("newresult/cea.roc.csv")


#-----------------------------------------
# discovery cohort
#
# change: 20261013
# 1. add covariates: Age + BMI + Gender + Smoke
# 1. add elisa
#
#-----------------------------------------


df.q.t <- df.q %>% gather(Sample,int,-ID,-molecule) 
to.scale <- df.q.t %>% select(-ID) %>% spread(molecule,int) 
colnames(to.scale) <- str_replace_all(str_replace_all(colnames(to.scale)," ","_"),":","_")

# nc vs crc

to.sample <- sample.dis %>% filter(Group == "HC" | Group =="CRC") %>%
  mutate(Group = if_else(Group == "HC",0,1)) %>% select(Sample,Group)
to.train <- to.sample %>% left_join(to.scale) %>% select(-Sample) 
df.train <- to.train %>% select(-Group) %>% scale() %>% bind_cols(Group = to.sample$Group)



#library(caret)

# set.seed(123)
# fitControl<-trainControl(method="repeatedcv",
#                         number = 10,
#                         repeats = 10,
#                         classProbs = TRUE)






# model 1: from Group ~ LysoPA_18_2 +CSF1 + C4B + APOF +APOA4 +APOC3,




# model 2: from Group ~ LysoPA_18_2 +CSF1 + C4B + APOF +APOA4 +APOC3 + Age + gender + BMI + Smoke

#to.train <- to.sample %>% left_join(df.bl,by = "Sample") %>% select(Age,BMI,Gender,Smoke)
#df.train.1 <- df.train %>% bind_cols(to.train)



#model.adj <- train(Group~ LysoPA_18_2 +CSF1 + C4B + APOF +APOA4 +APOC3 + Age + Gender + BMI + Smoke,
#                   data= df.train.1,
#                   method = "glm",
#                   trControl = fitControl)



# model 3: Group ~ LysoPA_18_2 +CSF1 + C4B + APOF +APOA4 +APOC3 + CEA + CA19-9

#to.elisa <-  to.sample %>% left_join(df.elisa,by = "Sample") %>% select(CEA,CA19_9)
#df.train.2 <- df.train %>%  bind_cols(to.elisa)



#model.2.unadj <- train(Group~ LysoPA_18_2 +CSF1 + C4B + APOF +APOA4 +APOC3 + CEA +CA19_9,
#              data= df.train.2,
#              method = "glm",
#              trControl = fitControl)



# model 4 from Group ~ cc


#to.train <- to.sample %>% left_join(df.bl,by = "Sample") %>% select(covars)
#df.train.3 <- df.train.2 %>% bind_cols(to.train)


#model.2.adj <- train(Group~ LysoPA_18_2 +CSF1 + C4B + APOF +APOA4 +APOC3 + CEA +CA19_9 + Age + Gender + BMI + Smoke,
#                     data= df.train.3,
#                     method = "glm",
#                     trControl = fitControl)


# 
# 
# 
# a <- varImp(model) 
# var.1 <- a$importance %>% rownames_to_column() %>% mutate(type = "proteo-metabolite" )
# 
# a <- varImp(model.adj) 
# var.2 <- a$importance %>% rownames_to_column() %>% mutate(type = "proteo-metabolite adj." )
# 
# a <- varImp(model.2.unadj) 
# var.3 <- a$importance %>% rownames_to_column() %>% mutate(type = "full unadj." )
# 
# a <- varImp(model.2.adj) 
# var.4 <- a$importance %>% rownames_to_column() %>% mutate(type = "full adj." )
# 
# to.p <-bind_rows(var.1,var.3,var.2,var.4) #%>% spread(rowname,Overall)
# to.p$type <- factor(to.p$type,levels = unique(to.p$type),ordered = T)
# to.p$rowname <- factor(to.p$rowname,levels = unique(to.p$rowname),ordered = T)
# to.p <- to.p %>% spread(rowname,Overall)
# to.p[,-1][is.na(to.p[,-1])] <- 0
# 
# library(ggradar)
# ggradar(to.p,
#         #  group.colours = c("#1f77b4", "#d62728"), # 两条线的颜色
#         group.line.width = 1.2,                  # 线条粗细
#         group.point.size = 3,                    # 数据点大小
#         fill = TRUE,                             # 是否填充颜色
#         fill.alpha = 0.1,                        # 填充透明度
#       
#         legend.position = "right",
#         
#         
#         # 网格样式
#         # grid.label.size = 3,
#         axis.label.size = 3.5
# ) +
#   scale_x_continuous(expand = expansion(mult = c(0.2,0.2))) +
#   scale_color_brewer(palette = "Paired") +
#   theme(legend.position = "right")


#ggsave("newresult/model.with_without.covarate.importance.png",width = 6,height = 6)
#ggsave("newresult/ogist.pvalue.pdf",width = 6,height = 6)
# resamps <- resamples(list(
#   `proteo-metabolite` = model,
#   #`full adj..` = model.adj,
#   `full.unadj.` = model.2.unadj
#   #`full.adj.` = model.2.adj
# ))
# 
# df.auc <- resamps$values %>% gather(type,auc,contains("ROC")) 
# df.mean <- df.auc %>% group_by(type) %>% summarise(mean = mean(auc),sd =sd(auc))
# 
# ggplot(df.auc,aes(auc,type,fill = type)) +geom_col(data = df.mean,aes(mean,type),col = "black",width = 0.8) +
#   geom_jitter(shape = 21,size =3,height = 0.2) +geom_errorbar(data = df.mean,aes(xmin = mean-sd,x=mean,xmax = mean+sd,y = type), width = 0.2)+
#   scale_x_continuous(expand = expansion(mult = c(0,0.1)))+
#   labs(y="",x = "AUC") +
#   theme_bw() +
#   theme(panel.grid = element_blank()) +
#   theme(legend.position = "none")
# ggsave("newresult/model.with_without.covarate.roc.png",width = 3,height = 3)
# 
result <- readRDS("newresult/result.rds")
model <- result$model1
model.adj <- result$model2
model.2.unadj <- result$model3
model.2.adj <- result$model4





# model prediction on train data
coma <- "CRC"
comb <- "HC"
cohort.i <- "Discovery cohort"
comparison.i = paste0(coma,"-vs-",comb) 

result.roc.train <- data.frame()

pre <- predict(model, newdata = df.train.3)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.train.3$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i ) %>% 
  mutate(model = "proteo-metabolite unadj.") %>%
  mutate(data = paste0("Model1: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.train <- result.roc.train %>% bind_rows(df.roc)



pre <- predict(model.adj, newdata = df.train.3)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.train.3$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i) %>% 
  mutate(model = "proteo-metabolite adj.") %>%
  mutate(data = paste0("Model2: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.train <- result.roc.train %>% bind_rows(df.roc)



pre <- predict(model.2.unadj, newdata = df.train.3)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.train.3$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i ) %>% 
  mutate(model = "full unadj.") %>%
  mutate(data = paste0("Model3: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.train <- result.roc.train %>% bind_rows(df.roc)



pre <- predict(model.2.adj, newdata = df.train.3)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.train.3$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i ) %>% 
  mutate(model = "full adj.") %>%
  mutate(data = paste0("Model4: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.train <- result.roc.train %>% bind_rows(df.roc)



i.cea <- df.cea %>% filter(cohort == "Discovery cohort" & comparison == "CRC-vs-HC")
to.plot <- result.roc.train %>% bind_rows(i.cea) %>% mutate(comparison= paste0(cohort.i,"\n",comparison.i))
to.plot$data <- factor(to.plot$data,levels = unique(to.plot$data),ordered = T)

p1 <- ggplot(to.plot,aes(x=FPR, y=TPR,col = data)) +
  geom_step( size=1, direction = "vh") +
  geom_segment(aes(x=0, xend=1, y=0, yend=1),lty = 3,col = "grey")  +
  scale_x_continuous(n.breaks = 6,limits = c(0,1))+
  scale_y_continuous(n.breaks = 6,limits = c(0,1))+ 
  scale_color_brewer(palette = "Paired") +
  labs(x = "False positive rate", y ="True positive rate", col = "") +
  facet_wrap(comparison ~.) +
  coord_fixed(1) +
  theme_bw() +
  theme(legend.position = c(0.65,0.25),legend.background = element_blank(),legend.text = element_text(size = 10),
        strip.background = element_rect(fill = "#334A8C"),
        strip.text = element_text(color = "white"),
        axis.text = element_text(size = 15),
        axis.title = element_text(size = 15),
        panel.grid = element_blank(),strip.text.x = element_text(size = 15)
  )




#-----------------------------------------
# model evaluation 2
#-----------------------------------------


result.roc.test.2 <- data.frame()

coma <- "UC"
comb <- "HC"
cohort.i <- "Discovery cohort"
comparison.i = paste0(coma,"-vs-",comb) 

to.sample <- sample.dis %>% filter(Group == coma | Group ==comb) %>%
  mutate(Group = if_else(Group == comb,0,1)) %>% select(Sample,Group)
to.elisa <- to.sample %>% left_join(df.elisa,by = "Sample") %>% select(CEA,CA19_9) 
to.test.1 <- to.sample %>% select(-Group) %>% bind_cols(to.elisa) %>% left_join(df.bl) %>% 
  select(CEA,CA19_9,covars)

to.test <- to.sample %>%  left_join(to.scale) %>% select(-Sample,-Group) %>% scale() 
df.test <- to.sample %>% bind_cols(to.test,to.test.1)




pre <- predict(model, newdata = df.test)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i ) %>% 
  mutate(model = "proteo-metabolite unadj.") %>%
  mutate(data = paste0("Model1: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.test.2 <- result.roc.test.2 %>% bind_rows(df.roc)



pre <- predict(model.adj, newdata = df.test)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i ) %>% 
  mutate(model = "proteo-metabolite adj.") %>%
  mutate(data = paste0("Model2: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.test.2 <- result.roc.test.2 %>% bind_rows(df.roc)



pre <- predict(model.2.unadj, newdata = df.test)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i ) %>% 
  mutate(model = "full unadj.") %>%
  mutate(data = paste0("Model3: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.test.2 <- result.roc.test.2 %>% bind_rows(df.roc)



pre <- predict(model.2.adj, newdata = df.test)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i ) %>% 
  mutate(model = "full adj.") %>%
  mutate(data = paste0("Model4: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.test.2 <- result.roc.test.2 %>% bind_rows(df.roc)


i.cea <- df.cea %>% filter(cohort == cohort.i & 
                             comparison == comparison.i)
to.plot <- result.roc.test.2 %>% bind_rows(i.cea) %>% mutate(comparison= paste0(cohort.i,"\n",comparison.i))
to.plot$data <- factor(to.plot$data,levels = unique(to.plot$data),ordered = T)


p2 <- ggplot(to.plot,aes(x=FPR, y=TPR,col = data)) +
  geom_step( size=1, direction = "vh") +
  geom_segment(aes(x=0, xend=1, y=0, yend=1),lty = 3,col = "grey")  +
  scale_x_continuous(n.breaks = 6,limits = c(0,1))+
  scale_y_continuous(n.breaks = 6,limits = c(0,1))+ 
  scale_color_brewer(palette = "Paired") +
  labs(x = "False positive rate", y ="True positive rate", col = "") +
  facet_wrap(comparison ~.) +
  coord_fixed(1) +
  theme_bw() +
  theme(legend.position = c(0.65,0.25),legend.background = element_blank(),legend.text = element_text(size = 10),
        strip.background = element_rect(fill = "#334A8C"),
        strip.text = element_text(color = "white"),
        axis.text = element_text(size = 15),
        axis.title = element_text(size = 15),
        panel.grid = element_blank(),strip.text.x = element_text(size = 15)
  )





#-----------------------------------------
# model evaluation 3
#-----------------------------------------


result.roc.test.3 <- data.frame()

coma <- "CRC"
comb <- "UC"
cohort.i <- "Discovery cohort"
comparison.i = paste0(coma,"-vs-",comb) 


to.sample <- sample.dis %>% filter(Group == coma | Group ==comb) %>%
  mutate(Group = if_else(Group == comb,0,1)) %>% select(Sample,Group)
to.elisa <- to.sample %>% left_join(df.elisa,by = "Sample") %>% select(CEA,CA19_9) 
to.test.1 <- to.sample %>% select(-Group) %>% bind_cols(to.elisa) %>% left_join(df.bl) %>% 
  select(CEA,CA19_9,covars)


to.test <- to.sample %>%  left_join(to.scale) %>% select(-Sample,-Group) %>% scale() 
df.test <- to.sample %>% bind_cols(to.test,to.test.1)




pre <- predict(model, newdata = df.test)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i ) %>% 
  mutate(model = "proteo-metabolite unadj.") %>%
  mutate(data = paste0("Model1: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.test.3 <- result.roc.test.3 %>% bind_rows(df.roc)



pre <- predict(model.adj, newdata = df.test)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i ) %>% 
  mutate(model = "proteo-metabolite adj.") %>%
  mutate(data = paste0("Model2: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.test.3 <- result.roc.test.3 %>% bind_rows(df.roc)



pre <- predict(model.2.unadj, newdata = df.test)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i ) %>% 
  mutate(model = "full unadj.") %>%
  mutate(data = paste0("Model3: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.test.3 <- result.roc.test.3 %>% bind_rows(df.roc)



pre <- predict(model.2.adj, newdata = df.test)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i ) %>% 
  mutate(model = "full adj.") %>%
  mutate(data = paste0("Model4: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.test.3 <- result.roc.test.3 %>% bind_rows(df.roc)

i.cea <- df.cea %>% filter(cohort == cohort.i & 
                             comparison == comparison.i)
to.plot <- result.roc.test.3 %>% bind_rows(i.cea) %>% mutate(comparison= paste0(cohort.i,"\n",comparison.i))
to.plot$data <- factor(to.plot$data,levels = unique(to.plot$data),ordered = T)

p3 <- ggplot(to.plot,aes(x=FPR, y=TPR,col = data)) +
  geom_step( size=1, direction = "vh") +
  geom_segment(aes(x=0, xend=1, y=0, yend=1),lty = 3,col = "grey")  +
  scale_x_continuous(n.breaks = 6,limits = c(0,1))+
  scale_y_continuous(n.breaks = 6,limits = c(0,1))+ 
  scale_color_brewer(palette = "Paired") +
  labs(x = "False positive rate", y ="True positive rate", col = "") +
  facet_wrap(comparison ~.) +
  coord_fixed(1) +
  theme_bw() +
  theme(legend.position = c(0.65,0.25),legend.background = element_blank(),legend.text = element_text(size = 10),
        strip.background = element_rect(fill = "#334A8C"),
        strip.text = element_text(color = "white"),
        axis.text = element_text(size = 15),
        axis.title = element_text(size = 15),
        panel.grid = element_blank(),strip.text.x = element_text(size = 15)
  )







#-----------------------------------------
# model evaluation 4
#-----------------------------------------


result.roc.test.4 <- data.frame()

coma <- "CRC"
comb <- "HC"
cohort.i <- "Validation cohort 1"
comparison.i = paste0(coma,"-vs-",comb) 


to.sample <- sample.val %>% filter(Group == coma | Group ==comb) %>%
  mutate(Group = if_else(Group == comb,0,1)) %>% select(Sample,Group)
to.elisa <- to.sample %>% left_join(df.elisa,by = "Sample") %>% select(CEA,CA19_9) 
to.test.1 <- to.sample %>% select(-Group) %>% bind_cols(to.elisa) %>% left_join(df.bl) %>% 
  select(CEA,CA19_9,covars)


to.test <- to.sample %>%  left_join(to.scale) %>% select(-Sample,-Group) %>% scale() 
df.test <- to.sample %>% bind_cols(to.test,to.test.1)




pre <- predict(model, newdata = df.test)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i ) %>% 
  mutate(model = "proteo-metabolite unadj.") %>%
  mutate(data = paste0("Model1: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.test.4 <- result.roc.test.4 %>% bind_rows(df.roc)



pre <- predict(model.adj, newdata = df.test)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i ) %>% 
  mutate(model = "proteo-metabolite adj.") %>%
  mutate(data = paste0("Model2: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.test.4 <- result.roc.test.4 %>% bind_rows(df.roc)



pre <- predict(model.2.unadj, newdata = df.test)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i ) %>% 
  mutate(model = "full unadj.") %>%
  mutate(data = paste0("Model3: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.test.4 <- result.roc.test.4 %>% bind_rows(df.roc)



pre <- predict(model.2.adj, newdata = df.test)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i ) %>% 
  mutate(model = "full adj.") %>%
  mutate(data = paste0("Model4: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.test.4 <- result.roc.test.4 %>% bind_rows(df.roc)


i.cea <- df.cea %>% filter(cohort == cohort.i & 
                             comparison == comparison.i)
to.plot <- result.roc.test.4 %>% bind_rows(i.cea) %>% mutate(comparison= paste0(cohort.i,"\n",comparison.i))
to.plot$data <- factor(to.plot$data,levels = unique(to.plot$data),ordered = T)

p4 <- ggplot(to.plot,aes(x=FPR, y=TPR,col = data)) +
  geom_step( size=1, direction = "vh") +
  geom_segment(aes(x=0, xend=1, y=0, yend=1),lty = 3,col = "grey")  +
  scale_x_continuous(n.breaks = 6,limits = c(0,1))+
  scale_y_continuous(n.breaks = 6,limits = c(0,1))+ 
  scale_color_brewer(palette = "Paired") +
  labs(x = "False positive rate", y ="True positive rate", col = "") +
  facet_wrap(comparison ~.) +
  coord_fixed(1) +
  theme_bw() +
  theme(legend.position = c(0.65,0.25),legend.background = element_blank(),legend.text = element_text(size = 10),
        strip.background = element_rect(fill = "#F8AB61"),
        strip.text = element_text(color = "white"),
        axis.text = element_text(size = 15),
        axis.title = element_text(size = 15),
        panel.grid = element_blank(),strip.text.x = element_text(size = 15)
  )


#-----------------------------------------
# model evaluation 5
#-----------------------------------------


result.roc.test.5 <- data.frame()

coma <- "UC"
comb <- "HC"
cohort.i <- "Validation cohort 1"
comparison.i = paste0(coma,"-vs-",comb) 


to.sample <- sample.val %>% filter(Group == coma | Group ==comb) %>%
  mutate(Group = if_else(Group == comb,0,1)) %>% select(Sample,Group)
to.elisa <- to.sample %>% left_join(df.elisa,by = "Sample") %>% select(CEA,CA19_9) 
to.test.1 <- to.sample %>% select(-Group) %>% bind_cols(to.elisa) %>% left_join(df.bl) %>% 
  select(CEA,CA19_9,covars)


to.test <- to.sample %>%  left_join(to.scale) %>% select(-Sample,-Group) %>% scale() 
df.test <- to.sample %>% bind_cols(to.test,to.test.1)




pre <- predict(model, newdata = df.test)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i ) %>% 
  mutate(model = "proteo-metabolite unadj.") %>%
  mutate(data = paste0("Model1: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.test.5 <- result.roc.test.5 %>% bind_rows(df.roc)



pre <- predict(model.adj, newdata = df.test)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i ) %>% 
  mutate(model = "proteo-metabolite adj.") %>%
  mutate(data = paste0("Model2: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.test.5 <- result.roc.test.5 %>% bind_rows(df.roc)



pre <- predict(model.2.unadj, newdata = df.test)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i ) %>% 
  mutate(model = "full unadj.") %>%
  mutate(data = paste0("Model3: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.test.5 <- result.roc.test.5 %>% bind_rows(df.roc)



pre <- predict(model.2.adj, newdata = df.test)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i ) %>% 
  mutate(model = "full adj.") %>%
  mutate(data = paste0("Model4: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.test.5 <- result.roc.test.5 %>% bind_rows(df.roc)


i.cea <- df.cea %>% filter(cohort == cohort.i & 
                             comparison == comparison.i)
to.plot <- result.roc.test.5  %>% bind_rows(i.cea) %>% mutate(comparison= paste0(cohort.i,"\n",comparison.i))
to.plot$data <- factor(to.plot$data,levels = unique(to.plot$data),ordered = T)

p5 <- ggplot(to.plot,aes(x=FPR, y=TPR,col = data)) +
  geom_step( size=1, direction = "vh") +
  geom_segment(aes(x=0, xend=1, y=0, yend=1),lty = 3,col = "grey")  +
  scale_x_continuous(n.breaks = 6,limits = c(0,1))+
  scale_y_continuous(n.breaks = 6,limits = c(0,1))+ 
  scale_color_brewer(palette = "Paired") +
  labs(x = "False positive rate", y ="True positive rate", col = "") +
  facet_wrap(comparison ~.) +
  coord_fixed(1) +
  theme_bw() +
  theme(legend.position = c(0.65,0.25),legend.background = element_blank(),legend.text = element_text(size = 10),
        strip.background = element_rect(fill = "#F8AB61"),
        strip.text = element_text(color = "white"),
        axis.text = element_text(size = 15),
        axis.title = element_text(size = 15),
        panel.grid = element_blank(),strip.text.x = element_text(size = 15)
  )



#-----------------------------------------
# model evaluation 6
#-----------------------------------------


result.roc.test.6 <- data.frame()

coma <- "CRC"
comb <- "UC"
cohort.i <- "Validation cohort 1"
comparison.i = paste0(coma,"-vs-",comb) 


to.sample <- sample.val %>% filter(Group == coma | Group ==comb) %>%
  mutate(Group = if_else(Group == comb,0,1)) %>% select(Sample,Group)
to.elisa <- to.sample %>% left_join(df.elisa,by = "Sample") %>% select(CEA,CA19_9)
to.test.1 <- to.sample %>% select(-Group) %>% bind_cols(to.elisa) %>% left_join(df.bl) %>% 
  select(CEA,CA19_9,covars)


to.test <- to.sample %>%  left_join(to.scale) %>% select(-Sample,-Group) %>% scale() 
df.test <- to.sample %>% bind_cols(to.test,to.test.1)




pre <- predict(model, newdata = df.test)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i ) %>% 
  mutate(model = "proteo-metabolite unadj.") %>%
  mutate(data = paste0("Model1: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.test.6 <- result.roc.test.6 %>% bind_rows(df.roc)



pre <- predict(model.adj, newdata = df.test)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i ) %>% 
  mutate(model = "proteo-metabolite adj.") %>%
  mutate(data = paste0("Model2: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.test.6 <- result.roc.test.6 %>% bind_rows(df.roc)



pre <- predict(model.2.unadj, newdata = df.test)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i ) %>% 
  mutate(model = "full unadj.") %>%
  mutate(data = paste0("Model3: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.test.6 <- result.roc.test.6 %>% bind_rows(df.roc)



pre <- predict(model.2.adj, newdata = df.test)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i ) %>% 
  mutate(model = "full adj.") %>%
  mutate(data = paste0("Model4: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.test.6 <- result.roc.test.6 %>% bind_rows(df.roc)


i.cea <- df.cea %>% filter(cohort == cohort.i & 
                             comparison == comparison.i)
to.plot <- result.roc.test.6 %>% bind_rows(i.cea) %>% mutate(comparison= paste0(cohort.i,"\n",comparison.i))
to.plot$data <- factor(to.plot$data,levels = unique(to.plot$data),ordered = T)

p6 <- ggplot(to.plot,aes(x=FPR, y=TPR,col = data)) +
  geom_step( size=1, direction = "vh") +
  geom_segment(aes(x=0, xend=1, y=0, yend=1),lty = 3,col = "grey")  +
  scale_x_continuous(n.breaks = 6,limits = c(0,1))+
  scale_y_continuous(n.breaks = 6,limits = c(0,1))+ 
  scale_color_brewer(palette = "Paired") +
  labs(x = "False positive rate", y ="True positive rate", col = "") +
  facet_wrap(comparison ~.) +
  coord_fixed(1) +
  theme_bw() +
  theme(legend.position = c(0.65,0.25),legend.background = element_blank(),legend.text = element_text(size = 10),
        strip.background = element_rect(fill = "#F8AB61"),
        strip.text = element_text(color = "white"),
        axis.text = element_text(size = 15),
        axis.title = element_text(size = 15),
        panel.grid = element_blank(),strip.text.x = element_text(size = 15)
  )








#-----------------------------------------
# model evaluation 7
#-----------------------------------------


to.scale <- df.q.val2 %>% mutate(Sample =sample) %>% select(-sample,-group)
result.roc.test.7 <- data.frame()

coma <- "CRC"
comb <- "HC"
cohort.i <- "Validation cohort 2"
comparison.i = paste0(coma,"-vs-",comb) 


to.sample <- sample.val2 %>% filter(Group == coma | Group ==comb) %>%
  mutate(Group = if_else(Group == comb,0,1)) %>% select(Sample,Group)
to.elisa <- to.sample %>% left_join(df.elisa,by = "Sample") %>% select(CEA,CA19_9)

to.test.1 <- to.sample %>% select(-Group) %>% bind_cols(to.elisa) %>% left_join(df.bl) %>% 
  select(CEA,CA19_9,covars)

to.test <- to.sample %>%  left_join(to.scale) %>% select(-Sample,-Group) %>% scale() 
df.test <- to.sample %>% bind_cols(to.test,to.test.1)




pre <- predict(model, newdata = df.test)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i ) %>% 
  mutate(model = "proteo-metabolite unadj.") %>%
  mutate(data = paste0("Model1: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.test.7 <- result.roc.test.7 %>% bind_rows(df.roc)



pre <- predict(model.adj, newdata = df.test)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i ) %>% 
  mutate(model = "proteo-metabolite adj.") %>%
  mutate(data = paste0("Model2: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.test.7 <- result.roc.test.7 %>% bind_rows(df.roc)



pre <- predict(model.2.unadj, newdata = df.test)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i ) %>% 
  mutate(model = "full unadj.") %>%
  mutate(data = paste0("Model3: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.test.7 <- result.roc.test.7 %>% bind_rows(df.roc)



pre <- predict(model.2.adj, newdata = df.test)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i ) %>% 
  mutate(model = "full adj.") %>%
  mutate(data = paste0("Model4: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.test.7 <- result.roc.test.7 %>% bind_rows(df.roc)


i.cea <- df.cea %>% filter(cohort == cohort.i & 
                             comparison == comparison.i)
to.plot <- result.roc.test.7 %>% bind_rows(i.cea) %>% mutate(comparison= paste0(cohort.i,"\n",comparison.i))
to.plot$data <- factor(to.plot$data,levels = unique(to.plot$data),ordered = T)

p7 <- ggplot(to.plot,aes(x=FPR, y=TPR,col = data)) +
  geom_step( size=1, direction = "vh") +
  geom_segment(aes(x=0, xend=1, y=0, yend=1),lty = 3,col = "grey")  +
  scale_x_continuous(n.breaks = 6,limits = c(0,1))+
  scale_y_continuous(n.breaks = 6,limits = c(0,1))+ 
  scale_color_brewer(palette = "Paired") +
  labs(x = "False positive rate", y ="True positive rate", col = "") +
  facet_wrap(comparison ~.) +
  coord_fixed(1) +
  theme_bw() +
  theme(legend.position = c(0.65,0.25),legend.background = element_blank(),legend.text = element_text(size = 10),
        strip.background = element_rect(fill = "#78A9CD"),
        strip.text = element_text(color = "white"),
        axis.text = element_text(size = 15),
        axis.title = element_text(size = 15),
        panel.grid = element_blank(),strip.text.x = element_text(size = 15)
  )


#-----------------------------------------
# model evaluation 8
#-----------------------------------------



result.roc.test.8 <- data.frame()

coma <- "UC"
comb <- "HC"
cohort.i <- "Validation cohort 2"
comparison.i = paste0(coma,"-vs-",comb) 


to.sample <- sample.val2 %>% filter(Group == coma | Group ==comb) %>%
  mutate(Group = if_else(Group == comb,0,1)) %>% select(Sample,Group)
to.elisa <- to.sample %>% left_join(df.elisa,by = "Sample") %>% select(CEA,CA19_9) 

to.test.1 <- to.sample %>% select(-Group) %>% bind_cols(to.elisa) %>% left_join(df.bl) %>% 
  select(CEA,CA19_9,covars)


to.test <- to.sample %>%  left_join(to.scale) %>% select(-Sample,-Group) %>% scale() 
df.test <- to.sample %>% bind_cols(to.test,to.test.1)




pre <- predict(model, newdata = df.test)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i ) %>% 
  mutate(model = "proteo-metabolite unadj.") %>%
  mutate(data = paste0("Model1: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.test.8 <- result.roc.test.8 %>% bind_rows(df.roc)



pre <- predict(model.adj, newdata = df.test)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i ) %>% 
  mutate(model = "proteo-metabolite adj.") %>%
  mutate(data = paste0("Model2: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.test.8 <- result.roc.test.8 %>% bind_rows(df.roc)



pre <- predict(model.2.unadj, newdata = df.test)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i ) %>% 
  mutate(model = "full unadj.") %>%
  mutate(data = paste0("Model3: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.test.8 <- result.roc.test.8 %>% bind_rows(df.roc)



pre <- predict(model.2.adj, newdata = df.test)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i ) %>% 
  mutate(model = "full adj.") %>%
  mutate(data = paste0("Model4: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.test.8<- result.roc.test.8 %>% bind_rows(df.roc)


i.cea <- df.cea %>% filter(cohort == cohort.i & 
                             comparison == comparison.i)
to.plot <- result.roc.test.8 %>% bind_rows(i.cea) %>% mutate(comparison= paste0(cohort.i,"\n",comparison.i))
to.plot$data <- factor(to.plot$data,levels = unique(to.plot$data),ordered = T)

p8 <- ggplot(to.plot,aes(x=FPR, y=TPR,col = data)) +
  geom_step( size=1, direction = "vh") +
  geom_segment(aes(x=0, xend=1, y=0, yend=1),lty = 3,col = "grey")  +
  scale_x_continuous(n.breaks = 6,limits = c(0,1))+
  scale_y_continuous(n.breaks = 6,limits = c(0,1))+ 
  scale_color_brewer(palette = "Paired") +
  labs(x = "False positive rate", y ="True positive rate", col = "") +
  facet_wrap(comparison ~.) +
  coord_fixed(1) +
  theme_bw() +
  theme(legend.position = c(0.65,0.25),legend.background = element_blank(),legend.text = element_text(size = 10),
        strip.background = element_rect(fill = "#78A9CD"),
        strip.text = element_text(color = "white"),
        axis.text = element_text(size = 15),
        axis.title = element_text(size = 15),
        panel.grid = element_blank(),strip.text.x = element_text(size = 15)
  )



#-----------------------------------------
# model evaluation 9
#-----------------------------------------



result.roc.test.9 <- data.frame()

coma <- "CRC"
comb <- "UC"
cohort.i <- "Validation cohort 2"
comparison.i = paste0(coma,"-vs-",comb) 


to.sample <- sample.val2 %>% filter(Group == coma | Group ==comb) %>%
  mutate(Group = if_else(Group == comb,0,1)) %>% select(Sample,Group)
to.elisa <- to.sample %>% left_join(df.elisa,by = "Sample") %>% select(CEA,CA19_9) 

to.test.1 <- to.sample %>% select(-Group) %>% 
  bind_cols(to.elisa) %>% left_join(df.bl) %>% 
  select(CEA,CA19_9,covars)


to.test <- to.sample %>%  left_join(to.scale) %>% select(-Sample,-Group) %>% scale() 
df.test <- to.sample %>% bind_cols(to.test,to.test.1)




pre <- predict(model, newdata = df.test)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i ) %>% 
  mutate(model = "proteo-metabolite unadj.") %>%
  mutate(data = paste0("Model1: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.test.9 <- result.roc.test.9 %>% bind_rows(df.roc)



pre <- predict(model.adj, newdata = df.test)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i ) %>% 
  mutate(model = "proteo-metabolite adj.") %>%
  mutate(data = paste0("Model2: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.test.9 <- result.roc.test.9 %>% bind_rows(df.roc)



pre <- predict(model.2.unadj, newdata = df.test)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i ) %>% 
  mutate(model = "full unadj.") %>%
  mutate(data = paste0("Model3: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.test.9 <- result.roc.test.9 %>% bind_rows(df.roc)



pre <- predict(model.2.adj, newdata = df.test)
to.roc <- data.frame(pre = pre) %>% bind_cols(data.frame(ori = df.test$Group))
roc.obj<-roc(to.roc$ori,to.roc$pre)
df.roc <-  data.frame(FPR = 1- roc.obj$specificities, TPR=roc.obj$sensitivities) %>% arrange(FPR,TPR) %>% 
  mutate(auc = round(ci(roc.obj)[[2]],2)) %>% 
  mutate(cohort = cohort.i ) %>% 
  mutate(comparison = comparison.i ) %>% 
  mutate(model = "full adj.") %>%
  mutate(data = paste0("Model4: ",sprintf("%.3f",ci(roc.obj)[[2]])," (",sprintf("%.3f",ci(roc.obj)[[1]]),"-",sprintf("%.3f",ci(roc.obj)[[3]]),")"))
result.roc.test.9<- result.roc.test.9 %>% bind_rows(df.roc)


i.cea <- df.cea %>% filter(cohort == cohort.i & 
                             comparison == comparison.i)
to.plot <- result.roc.test.9 %>% bind_rows(i.cea) %>% mutate(comparison= paste0(cohort.i,"\n",comparison.i))
to.plot$data <- factor(to.plot$data,levels = unique(to.plot$data),ordered = T)

p9 <- ggplot(to.plot,aes(x=FPR, y=TPR,col = data)) +
  geom_step( size=1, direction = "vh") +
  geom_segment(aes(x=0, xend=1, y=0, yend=1),lty = 3,col = "grey")  +
  scale_x_continuous(n.breaks = 6,limits = c(0,1))+
  scale_y_continuous(n.breaks = 6,limits = c(0,1))+ 
  scale_color_brewer(palette = "Paired") +
  labs(x = "False positive rate", y ="True positive rate", col = "") +
  facet_wrap(comparison ~.) +
  coord_fixed(1) +
  theme_bw() +
  theme(legend.position = c(0.65,0.25),legend.background = element_blank(),legend.text = element_text(size = 10),
        strip.background = element_rect(fill = "#78A9CD"),
        strip.text = element_text(color = "white"),
        axis.text = element_text(size = 15),
        axis.title = element_text(size = 15),
        panel.grid = element_blank(),strip.text.x = element_text(size = 15)
  )

#----
# sum
#----

p1 + p2 +p3 + p4+p5+p6 +p7+p8+p9

ggsave("newresult/model.covarate.roc.png",width = 15,height = 15)
ggsave("newresult/model.covarate.roc.pdf",width = 15,height = 15)


out.roc <-result.roc.train %>% 
  bind_rows(result.roc.test.2,
            result.roc.test.3,
            result.roc.test.4,
            result.roc.test.5,
            result.roc.test.6,
            result.roc.test.7,
            result.roc.test.8,
            result.roc.test.9
  ) %>% mutate(comparison = paste0(cohort," ",comparison)) %>% 
  group_by(comparison,data,model) %>% summarise()





write.table(x = out.roc,"newresult/model.roc.txt",row.names = F,quote = F,sep = "\t")




df.1 <- read_delim("newresult/model.roc.txt")
a <- df.1 %>% 
  #  bind_rows(df.2) %>% 
  #  bind_rows(df.3) %>%
  mutate(model = str_replace(model,"proteo-metabolite\\.adj","full adj\\.")) %>% 
  separate(data,into = c("a1","a2"),sep = "\\(") %>% 
  mutate(roc = as.numeric(str_replace(str_replace(a1,"Model\\d: ","")," ",""))) %>% 
  separate(model,into = c("model.marker","model.covar"),sep = " ")  %>% 
  mutate(cohort =str_replace(str_match(comparison,".+cohort \\w")," [A-Z]","") )  %>% 
  mutate(cohort = str_replace(cohort," cohort","")) %>% 
  mutate(model.marker = str_replace(model.marker,"full","proteo-metabolite\n+CEA+CA19_9"))




a %>% 
  ggplot(aes(model.covar,roc)) +
  geom_boxplot(outliers = F,width =0.6) +
  geom_point(aes(col =cohort )) +
  
  facet_wrap(model.marker ~.)  +
  geom_line(aes(group = comparison,col=cohort)) +
  ggpubr::stat_compare_means(aes(group = comparison),comparisons = list(c("adj.","unadj.")),paired = T,method = "t.test") +#,label = "p.signif") +
  facet_wrap(model.marker ~.)  +
  ylim(0,1.1)+
  labs(col = "",y = "AUC",x = "Model with or without covarites ajusted") +
  theme_bw() +
  theme(strip.text = element_text(angle = 0),legend.position = "top")

ggsave("newresult/adj.png",width = 4,height = 4)  



#result <- list()
#result$model1 <- model
#result$model2 <- model.adj
#result$model3 <- model.2.unadj
#result$model4 <- model.2.adj

#saveRDS(object = result,file = "newresult/result.rds")






