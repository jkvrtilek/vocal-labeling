# filter calls that are too short, transform numerical variables
# Julia Vrtilek, May 2025

# load packages
library(tidyverse)
library(colorspace)
library(viridis)

# set working directory
setwd("/Users/jkvrtilek/Desktop/OSU/PhD/GitHub/vocal-labeling")

# combine spectro_analysis measures and fundamental frequency measures ----
spec <- readRDS("spectro_analysis_2025-11-16.RDS") %>% 
  mutate(ID = paste(sound.files, caller, sep = "_"))

ff <- readRDS("fundfreq_measures_2025-05-08.RDS") %>% 
  mutate(ID = paste(sound.files, caller, sep = "_")) %>% 
  select(ID, maxslope:segments)

d <- inner_join(spec, ff, by = "ID") %>% 
  mutate(date = substring(date, 1, 10)) %>% 
  select(!ID)

# convert seconds to milliseconds ----
d$duration <- d$duration * 1000
d$time.median <- d$time.median * 1000
d$time.Q25 <- d$time.Q25 * 1000
d$time.Q75 <- d$time.Q75 * 1000
d$time.IQR <- d$time.IQR * 1000

# filter duration, peak frequency, and time variables to remove sounds that are not contact calls ----
d2 <- d %>% 
  filter(duration > 3) %>% 
  filter(duration < 50) %>% 
  filter(peakf > 10) %>% 
  filter(time.Q25 > 0) %>% 
  filter(time.median > 0) %>% 
  filter(time.Q75 > 0) %>% 
  filter(time.IQR > 0) %>% 
  filter(!is.na(meanslope)) %>% 
  filter(!is.nan(meanslope))

# remove sounds that were manually designated not bat calls ----
x <- list.files("/Users/jkvrtilek/Desktop/OSU/PhD/GitHub/vocal-labeling/not_batcalls/")

not.batcalls <- as.data.frame(x) %>% 
  mutate(x2 = substr(x,1,nchar(x)-5)) %>% 
  separate(x2, into = c("date","numbers"), sep = "_") %>% 
  separate(numbers, into = c("wav","selec"), sep = "-") %>% 
  mutate(filter = paste(date, wav, selec, sep = "_"))

d3 <- d2 %>% 
  filter(!sound.files %in% not.batcalls$filter)

callstats <- d3 %>% 
  group_by(caller) %>% 
  summarize(n = n()) %>% 
  arrange(n)
mean <- mean(callstats$n)


# make heatmap of calls per directed dyad ----
temp1 <- d3 %>% 
  group_by(caller, receiver) %>% 
  summarize(numcalls = n()) %>% 
  mutate(pair = paste(caller, receiver)) %>% 
  ungroup() %>% 
  select(pair, numcalls)

temp2 <- expand_grid(caller = sort(unique(d3$receiver)),
                     receiver = sort(unique(d3$receiver))) %>% 
  mutate(pair = paste(caller, receiver))

hm <- left_join(temp2, temp1, by = "pair") %>% 
  mutate(n.calls = case_when(!is.na(numcalls)~numcalls,
                             is.na(numcalls) & caller != receiver~0))

(heatmap <- 
  ggplot(hm, aes(receiver, caller, fill = n.calls, label = n.calls)) +
  geom_tile() +
  scale_fill_continuous_sequential(palette = "Plasma", begin = 1, end = 0.3, na.value = "white") +
  geom_text(color = "white") +
  theme_bw())

# save plot
ggsave(
  "results/heatmap.pdf",
  plot = heatmap,
  scale = 1,
  width = 6.5,
  height = 4,
  units = c("in", "cm", "mm", "px"),
  dpi = 300)

# scale all variables ----
# function to make scale() function return a vector not a matrix
scale2 <- function(x){as.vector(scale(x, scale = FALSE))}

# convert time variables into percentages 
d4 <- d3 %>% 
  mutate(time.Q25 = time.Q25/duration,
         time.median = time.median/duration,
         time.Q75 = time.Q75/duration,
         time.IQR = time.IQR/duration) %>% 
  # scale all numeric variables to remove units
  mutate(across(.cols=duration:peakf, .fns = scale2))

timestamp <- substr(gsub(x=gsub(":","",Sys.time()), pattern=" ", replacement="_"), start=1, stop=10)
saveRDS(d4, paste("vocal_data_2024-pairs", timestamp, "transformed.RDS", sep = "_"))
