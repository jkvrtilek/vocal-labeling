# analysis for 2024 paired recordings
# can a DFA within bat AND within session predict that bat's receivers in other sessions?
# Julia Vrtilek, February 2026

# setup ----
# load packages
library(MASS)
library(see)
library(data.table)
library(ggdist)
library(tidyverse)

setwd("/Users/jkvrtilek/Desktop/OSU/PhD/GitHub/vocal-labeling/")

# load data
batcalls <- readRDS("vocal_data_2024-pairs_2025-12-09_transformed.RDS") %>% 
  mutate(date = as.Date(date)) %>% 
  mutate(session = case_when(date < "2024-07-22" ~ 1,
                             date > "2024-07-21" & date < "2024-07-29" ~ 2,
                             date > "2024-07-28" ~ 3))

# get number of calls per dyad
calls_per_dyad <- batcalls %>% 
  mutate(undir.pair = if_else(caller < receiver,
                              paste(caller, receiver, sep = "-"),
                              paste(receiver, caller, sep = "-"))) %>% 
  group_by(session, undir.pair, caller) %>% 
  summarize(n = n()) %>% 
  # only creep and yikes have enough calls to 2+ bats in 2+ sessions
  filter(caller == "creep" | caller == "yikes")

# function to run DFA
dfa <- function(class, data){
  lda(class ~ 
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
      data=data)
}

# function to get classification accuracy
get_accuracy <- function(given, predicted){
  
  # get classification matrix
  cm <- table(given, predicted)
  
  # get overall correct classification rate (accuracy)
  correct <- sum(diag(cm))
  all <- sum(cm)
  accuracy <- correct/all
}


# creep ------------------------------------------------------------------------------------------

# creep made the most calls to the most bats in session 1
## DFA on session 1 ----
creep <- batcalls %>% 
  filter(caller == "creep")

# make training dataset
c.train <- creep %>% 
  filter(session == 1)

# make test dataset
c.test <- creep %>% 
  filter(session != 1)

c.DFA <- dfa(c.train$receiver, c.train)

# get training accuracy
c.train.accuracy <- get_accuracy(c.train$receiver,
                                 predict(c.DFA, c.train)$class)

## predict receiver in session 2 ----
# get test accuracy
c.test.accuracy <- get_accuracy(c.test$receiver,
                                predict(c.DFA, c.test)$class)

## permutation test ----
# does the trained DFA predict random test recipients as well as the real test recipients?
perms <- 1000

c.perm.test <- setNames(data.frame(matrix(ncol = 2, nrow = perms)), c("bat","perm.accuracy"))
c.perm.test$bat <- "creep"

for (i in 1:perms) {
  
  set.seed(123*i)
  
  c.perm <- c.test %>% 
    mutate(rand.rec = sample(receiver, replace = F))
  
  c.perm.test[i,2] <- get_accuracy(c.perm$rand.rec,
                                 predict(c.DFA, c.perm)$class)
  
  print(i)
}

c.perm.accuracy <- mean(c.perm.test$perm.accuracy)

c.range95 <- round(quantile(c.perm.test$perm.accuracy, probs= c(0.025, 0.975), na.rm=T),3)


# yikes ------------------------------------------------------------------------------------------

# yikes made the most calls to the most bats in session 3
## DFA on session 3 ----
yikes <- batcalls %>% 
  filter(caller == "yikes")

# make training dataset
y.train <- yikes %>% 
  filter(session == 3)

# make test dataset
y.test <- yikes %>% 
  filter(session != 3)

y.DFA <- dfa(y.train$receiver, y.train)

# get training accuracy
y.train.accuracy <- get_accuracy(y.train$receiver,
                                 predict(y.DFA, y.train)$class)

## predict receiver in sessions 1&2 ----
# get test accuracy
y.test.accuracy <- get_accuracy(y.test$receiver,
                                predict(y.DFA, y.test)$class)

## permutation test ----
# does the trained DFA predict random test recipients as well as the real test recipients?
perms <- 1000

y.perm.test <- setNames(data.frame(matrix(ncol = 2, nrow = perms)), c("bat","perm.accuracy"))
y.perm.test$bat <- "yikes"

for (i in 1:perms) {
  
  set.seed(123*i)
  
  y.perm <- y.test %>% 
    mutate(rand.rec = sample(receiver, replace = F))
  
  y.perm.test[i,2] <- get_accuracy(y.perm$rand.rec,
                                 predict(y.DFA, y.perm)$class)
  
  print(i)
}

y.perm.accuracy <- mean(y.perm.test$perm.accuracy)

y.range95 <- round(quantile(y.perm.test$perm.accuracy, probs= c(0.025, 0.975), na.rm=T),3)


# make plot ----
perms <- rbind(y.perm.test, c.perm.test)

(p <- ggplot() +
    stat_halfeye(data = perms, aes(x = bat, y = perm.accuracy), .width = 0.95,
                 slab_alpha = 0.5) +
    geom_point(aes(x = "creep", y = c.test.accuracy), color = "red", shape = "triangle", size = 5) +
    geom_point(aes(x = "yikes", y = y.test.accuracy), color = "red", shape = "triangle", size = 5) +
    geom_point(aes(x = "creep", y = c.train.accuracy), color = "blue", shape = "triangle", size = 5) +
    geom_point(aes(x = "yikes", y = y.train.accuracy), color = "blue", shape = "triangle", size = 5) +
    coord_flip() +
    theme_bw() +
    ylab("accuracy") +
    xlab("bat name") +
    theme(axis.text.y = element_text(size = 12),
          axis.text.x = element_text(size = 12),
          axis.title.x = element_text(size = 15),
          axis.title.y = element_text(size = 15))
)

ggsave(
  "results/Fig1.pdf",
  plot = p,
  scale = 1,
  width = 6.5,
  height = 4,
  units = c("in", "cm", "mm", "px"),
  dpi = 300)

