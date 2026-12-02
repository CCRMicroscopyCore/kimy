# PLA analysis for kimy
# 10/07/24
# Author: Andy D. Tran, CCR Microscopy Core, LCBG, CCR, NCI

# 03_19 dataset

# Libraries and themes---------------------------------------------------------

library(tidyverse)
library(ggsci)

theme <- theme(panel.grid.major=element_blank(),
               panel.grid.minor=element_blank(),
               panel.background=element_blank(),
               axis.line=element_line(color='black', linewidth=1),
               axis.ticks=element_line(color='black', linewidth=1),
               text=element_text(size=18),
               plot.title=element_text(size=24),
               axis.text=element_text(color='black'),
               plot.margin=unit(c(0.1, 0.1, 0.1, 0.1), 'cm'))

# Define functions-------------------------------------------------------------

csv_open <- function(csv_name){
  csv_path <- file.path(base_path, csv_name)
  csv_tmp <- read_csv(csv_path) %>% 
    mutate(image = str_replace(csv_name, '_output.csv', '')) %>% 
    mutate(roi_id = as.integer(roi_id),
           cell_id = as.integer(cell_id),
           pla_int = as.numeric(pla_int)) %>% 
    select(image, roi_id, cell_id, pla_int)
  return(csv_tmp)
}

# Define paths-----------------------------------------------------------------

base_path <- '/Volumes/LECIMAGE/Analysis/[NCI] [LCBG] Jing Huang/Young-Im Kim/images/PLA/03_19'
output_path <- '/Volumes/LECIMAGE/Analysis/[NCI] [LCBG] Jing Huang/Young-Im Kim/results/PLA/03_19'

# Download data----------------------------------------------------------------

df_tmp <- tibble(image = character(),
                 roi_id = integer(),
                 cell_id = integer(),
                 pla_int = numeric())

csv_list <- list.files(base_path, pattern = '_output.csv')
for(csv_name in csv_list){
  csv_tmp <- csv_open(csv_name)
  df_tmp <- full_join(df_tmp, csv_tmp)
}

df_foci <- df_tmp

df_tmp <- tibble(image = character(),
                 roi_id = integer(),
                 cell_id = integer(),
                 pla_int = numeric())

csv_list <- list.files(base_path, pattern = '_cell.csv')
for(csv_name in csv_list){
  csv_tmp <- csv_open(csv_name)
  df_tmp <- full_join(df_tmp, csv_tmp)
}

df_cell <- df_tmp

# Data cleaning----------------------------------------------------------------

df_cell2 <- df_cell %>% 
  select(image, cell_id)

df <- full_join(df_foci, df_cell2) %>% 
  filter(!grepl('_01_', image)) %>% 
  mutate(condition = case_when(
    grepl('GPC1_Fgfr2', image) ~ 'GPC1 + FGFR2',
    grepl('GPC1', image) ~ 'GPC1 single Ab',
    grepl('Fgfr2', image) ~ 'FGFR2 single Ab'
  )) %>% 
  replace_na(list(roi_id = 0)) %>% 
  mutate(count = ifelse(roi_id > 0, 1, 0))

df$condition <- factor(df$condition, levels = c('GPC1 single Ab',
                                                'FGFR2 single Ab',
                                                'GPC1 + FGFR2'))

df2 <- df %>% 
  group_by(image, condition, cell_id) %>% 
  summarise(count = sum(count))

# Plot PLA foci counts---------------------------------------------------------

ggplot(df2, aes(x = condition, y = count, fill = condition)) +
  geom_jitter(width = 0.35, size = 1, alpha = 0.5, show.legend = F) +
  geom_violin(width = 0.5, alpha = 0.5, col = 'black', show.legend = F) +
  geom_boxplot(width = 0.1, alpha = 0.5, col = 'black', show.legend = F,
               outlier.size = -1) +
  theme +
  labs(title = 'PLA foci count per cell',
       y = 'Foci count / cell')

plotname <- 'pla_foci_count.png'
ggsave(plotname, plot = last_plot(), path = output_path, width = 8,
       height = 10, dpi = 150)

# Plot foci intensity----------------------------------------------------------

ggplot(df, aes(x = condition, y = pla_int, fill = condition)) +
  geom_jitter(width = 0.35, size = 1, alpha = 0.1, show.legend = F) +
  geom_violin(width = 0.5, alpha = 0.75, col = 'black', show.legend = F) +
  geom_boxplot(width = 0.1, alpha = 0.75, col = 'black', show.legend = F,
               outlier.size = -1) +
  theme +
  scale_y_log10() +
  annotation_logticks(base = 10, sides = 'l') +
  labs(title = 'PLA foci intensity',
       y = 'Intensity [AU]')

plotname <- 'pla_foci_intensity.png'
ggsave(plotname, plot = last_plot(), path = output_path, width = 8,
       height = 10, dpi = 150)

# Export spreadsheet-----------------------------------------------------------

csvname <- 'pla_0319_output.csv'
csvpath <- file.path(output_path, csvname)
write_csv(df, csvpath)

csvname <- 'pla_0319_count.csv'
csvpath <- file.path(output_path, csvname)
write_csv(df2, csvpath)
