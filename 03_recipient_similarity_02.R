# DFA containing all calls
# A = focal receiver, B = focal caller
# get average distance of ALL of B’s calls to all of A’s calls
# compared to average distance of B’s calls to A to all of A’s calls
# need the distances for EVERY CALL, not just group centroids

# load packages
library(MASS)
library(tidyverse)

setwd("/Users/jkvrtilek/Desktop/OSU/PhD/GitHub/vocal-labeling")

# load data
batcalls <- readRDS("vocal_data_2024-pairs_transformed.RDS") %>% 
  dplyr::select(!sound.files) %>% 
  mutate(session = case_when(date < "2024-07-22" ~ 1,
                                       date > "2024-07-21" & date < "2024-07-29" ~ 2,
                                       date > "2024-07-28" ~ 3)) %>% 
  mutate(pair = paste(caller, receiver, sep = "-"))

x <- batcalls %>% 
  group_by(caller, receiver) %>% 
  summarize(n = n())

results <- setNames(data.frame(matrix(ncol = 10, nrow = nrow(x))),
                    c("focal.caller", "focal.receiver", "accuracy", unique(batcalls$caller)))

for (i in 1:nrow(x)) {
  
  focal_caller <- x$caller[i]
  focal_receiver <- x$receiver[i]
  
  # all calls from all bats EXCEPT focal caller
  d1 <- batcalls %>% 
    filter(caller != focal_caller)
  
  # only calls from focal bat to focal receiver
  d2 <- batcalls %>% 
    filter(caller == focal_caller) %>% 
    filter(receiver == focal_receiver)
  
  d <- rbind(d1,d2) %>% 
    mutate(is.receiver = case_when(receiver == focal_receiver ~ T,
                                   receiver != focal_receiver ~ F))
  
  # assign call to caller
  dfa <- lda(caller ~ 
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
             data=d)
  
  meanGroup <- dfa$means
  distance <- as.matrix(dist(meanGroup %*% dfa$scaling)) # get distance from means
  sm <- 1- (distance/max(distance)) # convert distance to similarity
  rownames(sm) <- colnames(sm)
  
  # add similarity to focal caller to results df
  results[i,4:10] <- sm[focal_caller,]
  
  dfaCV <- lda(caller ~ 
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
             CV=T, 
             data=d)
  
  # get classification matrix
  cm <- table(d$caller, dfaCV$class)
  
  # get overall correct classification rate (accuracy)
  correct.cases <- sum(diag(cm))
  all.cases <- sum(cm)
  accuracy <- correct.cases/all.cases
  
  results$focal.caller[i] <- focal_caller
  results$focal.receiver[i] <- focal_receiver
  results$accuracy[i] <- accuracy
  
  print(i)
}

# Next step: permutation code, one per DFA
# Test the code with 10 permutations, not cross-validated
# Assign Sys.Time to “start” and “end” to assess time taken
# P-value code: mean(expected >= observed) - how many T/F are T
# Add to table: not-cross-validated accuracy of individual DFAs; mean of permutation test accuracy; p-value of permutation tests; difference between observed not-cross-validated and mean of perm test
# Plot 1: 7 rows sorted by total number of calls, expected distribution for each bat with marker for observed, maybe also set size of observed marker to number of calls
# Plot 2: Take observed-expected, plot a dot for each bat - see superb starlings Nature paper, Supplementary Figure 5













