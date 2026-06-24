# analysis for 2024 paired recordings
# do bats sound different depending on recipient?
# for each bat, do a DFA to assign calls to receiver, for loop through bats
# Julia Vrtilek, May 2025

# setup ----
# load packages
library(MASS)
library(data.table)
library(ggdist)
library(tidyverse)
library(gridExtra)

setwd("/Users/jkvrtilek/Desktop/OSU/PhD/GitHub/vocal-labeling/")

# load data
batcalls <- readRDS("vocal_data_2024-pairs_2025-12-09_transformed.RDS") %>% 
  mutate(date = as.Date(date)) %>% 
  mutate(session = case_when(date < "2024-07-22" ~ 1,
                             date > "2024-07-21" & date < "2024-07-29" ~ 2,
                             date > "2024-07-28" ~ 3)) %>% 
  mutate(prediction = "NA") %>%
  mutate(prediction.sess = "NA") %>%
  mutate(prediction.rand = "NA")

# make list of one df per caller
bycaller <- batcalls %>% 
  group_split(caller)


# perform one DFA for each bat that called, assigning calls to recipient -----
# make results df
results <- setNames(data.frame(matrix(ncol = 13, nrow = 7)),
         c("caller","correct.cases","all.cases","num.recipients","accuracy",
           "range.assign.low","range.assign.high","mean.assign","median.assign",
           "range.call.low","range.call.high","mean.call","median.call"))

for (i in 1:7) {
  results$caller[i] <- bycaller[[i]]$caller[1]
  results$num.recipients[i] <- length(unique(bycaller[[i]]$receiver))
  
  dfa <- lda(receiver ~ 
               duration+    
               meanfreq+    
               sd+          
               freq.median+ 
               freq.Q25+ 
               freq.Q75+    
               freq.IQR+    
               time.median+
               time.Q25+   
               time.Q75+    
               time.IQR+    
               skew+        
               kurt+
               sp.ent+      
               time.ent+  
               entropy+     
               sfm+         
               meandom+     
               mindom+     
               maxdom+      
               dfrange+    
               modindx+     
               startdom+    
               enddom+      
               dfslope+   
               meanpeakf+   
               peakf+
               maxslope+
               minslope+
               abs_minslope+
               pos_slopes+
               neg_slopes+
               turns+
               meanslope+
               segments,
             CV=F, 
             data=bycaller[[i]])
  
  # get classification matrix
  predictions <- predict(dfa)
  bycaller[[i]]$prediction <- predictions$class
  cm <- table(bycaller[[i]]$receiver, bycaller[[i]]$prediction)
  
  # get overall correct classification rate (accuracy)
  results$correct.cases[i] <- sum(diag(cm))
  results$all.cases[i] <- sum(cm)
  results$accuracy[i] <- results$correct.cases[i]/results$all.cases[i]
  
  # see median, mean, and range of correct assignments/all assignments to each bat
  results$range.assign.low[i] <- range(diag(cm)/colSums(cm), na.rm=T)[1]
  results$range.assign.high[i] <- range(diag(cm)/colSums(cm), na.rm=T)[2]
  results$mean.assign[i] <- mean(diag(cm)/colSums(cm), na.rm=T)
  results$median.assign[i] <- median(diag(cm)/colSums(cm), na.rm=T)
  
  # see median, mean and range of correct assignments/all calls from each bat
  results$range.call.low[i] <- range(diag(cm)/rowSums(cm), na.rm=T)[1]
  results$range.call.high[i] <- range(diag(cm)/rowSums(cm), na.rm=T)[2]
  results$mean.call[i] <- mean(diag(cm)/rowSums(cm), na.rm=T)
  results$median.call[i] <- median(diag(cm)/rowSums(cm), na.rm=T)
}


# sanity check - within bat, assign calls to SESSION instead of recipient ----
# make results df
sess_results <- setNames(data.frame(matrix(ncol = 12, nrow = 7)),
                         c("caller","correct.cases","all.cases","accuracy",
                           "range.assign.low","range.assign.high","mean.assign","median.assign",
                           "range.call.low","range.call.high","mean.call","median.call"))

# perform one DFA for each bat that called
for (i in 1:7) {
  sess_results$caller[i] <- bycaller[[i]]$caller[1]
  
  dfa <- lda(session ~ 
               duration+    
               meanfreq+    
               sd+          
               freq.median+ 
               freq.Q25+ 
               freq.Q75+    
               freq.IQR+    
               time.median+
               time.Q25+   
               time.Q75+    
               time.IQR+    
               skew+        
               kurt+
               sp.ent+      
               time.ent+  
               entropy+     
               sfm+         
               meandom+     
               mindom+     
               maxdom+      
               dfrange+    
               modindx+     
               startdom+    
               enddom+      
               dfslope+   
               meanpeakf+   
               peakf+
               maxslope+
               minslope+
               abs_minslope+
               pos_slopes+
               neg_slopes+
               turns+
               meanslope+
               segments,
             CV=F, 
             data=bycaller[[i]])
  
  # get classification matrix
  predictions <- predict(dfa)
  bycaller[[i]]$prediction.sess <- predictions$class
  cm <- table(bycaller[[i]]$session, bycaller[[i]]$prediction.sess)
  
  # get overall correct classification rate (accuracy)
  sess_results$correct.cases[i] <- sum(diag(cm))
  sess_results$all.cases[i] <- sum(cm)
  sess_results$accuracy[i] <- sess_results$correct.cases[i]/sess_results$all.cases[i]
  
  # see median, mean, and range of correct assignments/all assignments to each bat
  sess_results$range.assign.low[i] <- range(diag(cm)/colSums(cm), na.rm=T)[1]
  sess_results$range.assign.high[i] <- range(diag(cm)/colSums(cm), na.rm=T)[2]
  sess_results$mean.assign[i] <- mean(diag(cm)/colSums(cm), na.rm=T)
  sess_results$median.assign[i] <- median(diag(cm)/colSums(cm), na.rm=T)
  
  # see median, mean and range of correct assignments/all calls from each bat
  sess_results$range.call.low[i] <- range(diag(cm)/rowSums(cm), na.rm=T)[1]
  sess_results$range.call.high[i] <- range(diag(cm)/rowSums(cm), na.rm=T)[2]
  sess_results$mean.call[i] <- mean(diag(cm)/rowSums(cm), na.rm=T)
  sess_results$median.call[i] <- median(diag(cm)/rowSums(cm), na.rm=T)
}


# permutation test randomizing receiver for each call, within caller -----
# assign number of permutations
perms <- 1000

# make results list
temp <- setNames(data.frame(matrix(ncol = 11, nrow = perms)),
                 c("correct.cases","all.cases","accuracy",
                   "range.assign.low","range.assign.high","mean.assign","median.assign",
                   "range.call.low","range.call.high","mean.call","median.call"))
perm.test <- rep(list(temp),7)
names(perm.test) <- c(unique(batcalls$caller))

for (i in 1:7) {
  
  for (j in 1:perms) {
    
    random.data <- bycaller[[i]] %>% 
      mutate(receiver.rand = sample(receiver, replace = F))
    
    # classify calls to simulated receiver using dfa without cross validation
    dfa.rand <- lda(receiver.rand ~ 
                      duration+    
                      meanfreq+    
                      sd+          
                      freq.median+ 
                      freq.Q25+ 
                      freq.Q75+    
                      freq.IQR+    
                      time.median+
                      time.Q25+   
                      time.Q75+    
                      time.IQR+    
                      skew+        
                      kurt+
                      sp.ent+      
                      time.ent+  
                      entropy+     
                      sfm+         
                      meandom+     
                      mindom+     
                      maxdom+      
                      dfrange+    
                      modindx+     
                      startdom+    
                      enddom+      
                      dfslope+   
                      meanpeakf+   
                      peakf+
                      maxslope+
                      minslope+
                      abs_minslope+
                      pos_slopes+
                      neg_slopes+
                      turns+
                      meanslope+
                      segments,
                    CV=F, 
                    data=random.data)
    
    # get classification matrix
    predictions.rand <- predict(dfa.rand)
    random.data$prediction.rand <- predictions.rand$class
    cm <- table(random.data$prediction.rand, random.data$receiver.rand)
    
    # get overall correct classification rate (accuracy)
    # this is the best accuracy estimate
    perm.test[[i]]$correct.cases[j] <- sum(diag(cm))
    perm.test[[i]]$all.cases[j] <- sum(cm)
    perm.test[[i]]$accuracy[j] <- perm.test[[i]]$correct.cases[j]/perm.test[[i]]$all.cases[j]
    
    # see median, mean, and range of correct assignments/all assignments to each bat
    perm.test[[i]]$range.assign.low[j] <- range(diag(cm)/colSums(cm), na.rm=T)[1]
    perm.test[[i]]$range.assign.high[j] <- range(diag(cm)/colSums(cm), na.rm=T)[2]
    perm.test[[i]]$mean.assign[j] <- mean(diag(cm)/colSums(cm), na.rm=T)
    perm.test[[i]]$median.assign[j] <- median(diag(cm)/colSums(cm), na.rm=T)
    
    # see median, mean and range of correct assignments/all calls from each bat
    perm.test[[i]]$range.call.low[j] <- range(diag(cm)/rowSums(cm), na.rm=T)[1]
    perm.test[[i]]$range.call.high[j] <- range(diag(cm)/rowSums(cm), na.rm=T)[2]
    perm.test[[i]]$mean.call[j] <- mean(diag(cm)/rowSums(cm), na.rm=T)
    perm.test[[i]]$median.call[j] <- median(diag(cm)/rowSums(cm), na.rm=T)
  }
  
}

creep.range95 <- round(quantile(perm.test[[3]]$accuracy, probs= c(0.025, 0.975), na.rm=T),3)
yikes.range95 <- round(quantile(perm.test[[7]]$accuracy, probs= c(0.025, 0.975), na.rm=T),3)

# make plot ----
# 7 rows sorted by total number of calls
# expected distribution for each bat with marker for observed
bat.order <- results %>%
  arrange(all.cases) %>%
  pull(caller)

all.perms <- rbindlist(perm.test, idcol = T) %>%
  mutate(caller = factor(.id, levels = bat.order)) %>%
  dplyr::select(caller, accuracy)

results2 <- results %>% 
  mutate(caller = factor(caller, levels = bat.order))

p1 <- ggplot(data = all.perms, aes(y = caller, x = accuracy)) +
  stat_histinterval() +
  geom_point(data = results, shape = "triangle", color = "red", size = 3) +
  theme_bw()

p2 <- ggplot(data = results2, aes(y = caller, x = all.cases)) +
  geom_col(just = 0) +
  theme_bw() +
  xlab("sample size") +
  theme(axis.text.y = element_blank(),
        axis.title.y = element_blank())

(plot <- grid.arrange(p1,p2,ncol=2))

ggsave(
  "results/FigS2.pdf",
  plot = plot,
  scale = 1,
  width = 6.5,
  height = 4,
  units = c("in", "cm", "mm", "px"),
  dpi = 300)
