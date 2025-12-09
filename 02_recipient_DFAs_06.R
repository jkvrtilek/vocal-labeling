# analysis for 2024 paired recordings
# do bats sound different depending on recipient?
# for each bat, do a DFA to assign calls to receiver, for loop through bats
# Julia Vrtilek, May 2025

# load packages
library(MASS)
library(data.table)
library(ggdist)
library(tidyverse)

setwd("/Users/jkvrtilek/Desktop/OSU/PhD/GitHub/vocal-labeling/")

# load data
batcalls <- readRDS("vocal_data_2024-pairs_transformed.RDS") %>% 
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

# make results df
results <- setNames(data.frame(matrix(ncol = 13, nrow = 7)),
         c("caller","correct.cases","all.cases","num.recipients","accuracy",
           "range.assign.low","range.assign.high","mean.assign","median.assign",
           "range.call.low","range.call.high","mean.call","median.call"))

# perform one DFA for each bat that called, assigning calls to recipient -----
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


# sanity check - assign calls to SESSION instead of recipient ----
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


# permutation tests randomizing receiver for each call, within caller -----

# assign number of permutations
perms <- 1000

# make results list
temp <- setNames(data.frame(matrix(ncol = 11, nrow = perms)),
                 c("correct.cases","all.cases","accuracy",
                   "range.assign.low","range.assign.high","mean.assign","median.assign",
                   "range.call.low","range.call.high","mean.call","median.call"))
perm.test <- rep(list(temp),7)
names(perm.test) <- c(unique(batcalls$caller))

start <- Sys.time()

for (i in 1:7) {
  
  for (j in 1:perms) {
    
    random.data <- bycaller[[i]] %>% 
      mutate(receiver.sim = sample(receiver, replace = F))
    
    # classify calls to simulated receiver using dfa without cross validation
    dfa.rand <- lda(receiver.sim ~ 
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
    cm <- table(random.data$prediction.rand, random.data$receiver.sim)
    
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

end <- Sys.time()

# make overall results table for permuting receiver
table1 <- setNames(data.frame(matrix(ncol = 5, nrow = 7)),
                   c("caller","ind.accuracy","mean.perm.acc","p","ind.minus.mean.perm"))

for (i in 1:7) {
  table1$caller[i] <- unique(batcalls$caller)[i]
  table1$ind.accuracy[i] <- results$accuracy[i]
  table1$mean.perm.acc[i] <- mean(perm.test[[i]]$accuracy)
  table1$p[i] <- mean(perm.test[[i]]$accuracy >= results$accuracy[i])
  table1$ind.minus.mean.perm[i] <- table1$ind.accuracy[i] - table1$mean.perm.acc[i]
}


# permutation tests swapping calls from a whole session to diff receiver ----
sess.perm <- rep(list(temp),7)
names(sess.perm) <- c(unique(batcalls$caller))

start <- Sys.time()

for (i in 1:7) {
  
  for (j in 1:perms) {
    
    sess <- expand_grid(caller = bycaller[[i]]$caller[1],
                        receiver = sort(unique(batcalls$receiver)),
                        session = 1:3) %>% 
      filter(caller != receiver) %>% 
      mutate(ID = paste(receiver,session, sep = "_")) %>% 
      dplyr::select(ID)
    
    sess.sim <- sess %>% 
      mutate(ID.sim = sample(sess$ID, replace = F))
    
    calls.sim <- bycaller[[i]] %>%
      dplyr::select(sound.files:session) %>% 
      mutate(ID = paste(receiver,session, sep = "_"))
    
    calls.sim$ID.sim <- 
      sess.sim$ID.sim[match(calls.sim$ID, sess.sim$ID)]
    
    calls.sim2 <- calls.sim %>% 
      mutate(receiver.sim = substr(ID.sim, 1, 5))
    
    # if a bat called in ≤3 sessions, occasionally randomization results in only one recipient
    while (length(unique(calls.sim2$receiver.sim)) == 1) {
      sess.sim <- sess %>% 
        mutate(ID.sim = sample(sess$ID, replace = F))
      
      calls.sim <- bycaller[[i]] %>%
        dplyr::select(sound.files:session) %>% 
        mutate(ID = paste(receiver,session, sep = "_"))
      
      calls.sim$ID.sim <- 
        sess.sim$ID.sim[match(calls.sim$ID, sess.sim$ID)]
      
      calls.sim2 <- calls.sim %>% 
        mutate(receiver.sim = substr(ID.sim, 1, 5))
    } 
    
    dfa.rand <- lda(receiver.sim ~ 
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
                    data=calls.sim2)
    
    # get classification matrix
    predictions.rand <- predict(dfa.rand)
    calls.sim2$prediction.rand <- predictions.rand$class
    cm <- table(calls.sim2$prediction.rand, calls.sim2$receiver.sim)
    
    # get overall correct classification rate (accuracy)
    # this is the best accuracy estimate
    sess.perm[[i]]$correct.cases[j] <- sum(diag(cm))
    sess.perm[[i]]$all.cases[j] <- sum(cm)
    sess.perm[[i]]$accuracy[j] <- sess.perm[[i]]$correct.cases[j]/sess.perm[[i]]$all.cases[j]
    
    # see median, mean, and range of correct assignments/all assignments to each bat
    sess.perm[[i]]$range.assign.low[j] <- range(diag(cm)/colSums(cm), na.rm=T)[1]
    sess.perm[[i]]$range.assign.high[j] <- range(diag(cm)/colSums(cm), na.rm=T)[2]
    sess.perm[[i]]$mean.assign[j] <- mean(diag(cm)/colSums(cm), na.rm=T)
    sess.perm[[i]]$median.assign[j] <- median(diag(cm)/colSums(cm), na.rm=T)
    
    # see median, mean and range of correct assignments/all calls from each bat
    sess.perm[[i]]$range.call.low[j] <- range(diag(cm)/rowSums(cm), na.rm=T)[1]
    sess.perm[[i]]$range.call.high[j] <- range(diag(cm)/rowSums(cm), na.rm=T)[2]
    sess.perm[[i]]$mean.call[j] <- mean(diag(cm)/rowSums(cm), na.rm=T)
    sess.perm[[i]]$median.call[j] <- median(diag(cm)/rowSums(cm), na.rm=T)
  }
}

end <- Sys.time()

# get p values
pvalues2 <- rep(NA,7)

for (i in 1:7) {
  pvalues2[i] <- mean(sess.perm[[i]]$accuracy >= results$accuracy[i])
}

pvalues2

# make plots ----

# Plot 1: 7 rows sorted by total number of calls, expected distribution for each bat with marker for observed
# maybe also set size of observed marker to number of calls
bat.order <- results %>%
  arrange(all.cases) %>%
  pull(caller)

all.perms <- rbindlist(perm.test, idcol = T) %>%
  mutate(caller = factor(.id, levels = bat.order)) %>%
  dplyr::select(caller, accuracy)

sess.perms <- rbindlist(sess.perm, idcol = T) %>%
  mutate(caller = factor(.id, levels = bat.order)) %>%
  dplyr::select(caller, accuracy)

ggplot(data = all.perms, aes(y = caller, x = accuracy)) +
  stat_histinterval() +
  stat_histinterval(data = sess.perms, color = "green") +
  geom_point(data = results, shape = "triangle", color = "red", size = 3) +
  geom_point(data = sess_results, shape = "square", color = "blue", size = 2) +
  theme_bw()


# Plot 2: Take observed-expected, plot a dot for each bat
# see superb starlings Nature paper, Supplementary Figure 5

d4 <- results %>%
  dplyr::select(caller, accuracy) %>%
  mutate(expected = NA)

for (k in 1:7) {
  d4$expected[k] <- mean(perm.test[[k]]$accuracy)
}

d5 <- d4 %>%
  mutate(obs_exp = accuracy - expected)

perm.accuracy <- setNames(data.frame(matrix(ncol = 3, nrow = 7)),
                          c("caller","low.exp","high.exp"))
perm.accuracy$caller <- unique(batcalls$caller)

for (l in 1:7) {
  perm.accuracy$low.exp[l] <- round(quantile(perm.test[[l]]$accuracy, probs = 0.025, na.rm=T),3)
  perm.accuracy$high.exp[l] <- round(quantile(perm.test[[l]]$accuracy, probs = 0.975, na.rm=T),3)
}

perms.mean <- mean(all.perms$accuracy)
perms.low <- round(quantile(all.perms$accuracy, probs = 0.025, na.rm=T),3)
perms.high <- round(quantile(all.perms$accuracy, probs = 0.975, na.rm=T),3)

ggplot(data = d5) +
  geom_point(aes(x = 0.5, y = obs_exp)) +
  ylab("observed minus average expected accuracy of assigning call to receiver") +
  geom_errorbar(aes(x = 0.53, ymin=perms.low, ymax=perms.high, width=.01)) +
  theme_bw() +
  theme(legend.position= 'none',
        axis.text.x = element_blank(),
        axis.title.x = element_blank())


