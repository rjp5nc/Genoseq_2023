#ijob -A berglandlab -c10 -p standard --mem=100G
#module load gcc/11.4.0  openmpi/4.1.4 icu R/4.3.1
#R

library(data.table)
fst_raw <- read.table("/scratch/rjp5nc/UK2022_2024/daphnia_phylo/usdobtusa_indv/usobtusa_fst_mitosup.txt",header = TRUE,sep = "\t")
dxy_raw <- read.table("/scratch/rjp5nc/UK2022_2024/daphnia_phylo/usdobtusa_indv/usobtusa_dxy_mitosup.txt",header = TRUE,sep = "\t")
pi_raw <- read.table("/scratch/rjp5nc/UK2022_2024/daphnia_phylo/usdobtusa_indv/usobtusa_pi_mitosup.txt",header = TRUE,sep = "\t")

library(ggplot2)



head(dxy_raw)
summary(dxy_raw$avg_dxy)

dxy_clean <- na.omit(dxy_raw)


library(dplyr)
library(tidyr)

dxy_cmp <- dxy_clean %>%
  mutate(
    mito1 = sub(".*_", "", pop1),
    mito2 = sub(".*_", "", pop2),
    comparison = if_else(mito1 == mito2, "within", "between")
  )


table(dxy_cmp$comparison)

dxy_cmp %>%
  group_by(comparison) %>%
  summarise(
    n = n(),
    mean_dxy = mean(avg_dxy, na.rm = TRUE),
    median_dxy = median(avg_dxy, na.rm = TRUE),
    sd_dxy = sd(avg_dxy, na.rm = TRUE)
  )

dxy_cmp$avg_dxy <- as.numeric(dxy_cmp$avg_dxy)


dxy_cmp <- subset(dxy_cmp, comp != "pop1_pop2")

plot <- ggplot(dxy_cmp, aes(x = comparison, y = avg_dxy)) +
  geom_boxplot(outlier.shape = NA) +
  theme_bw() +
  labs(
    x = NULL,
    y = "Average dXY per window",
    title = "Within- vs between-mitotype divergence"
  ) + ylim(0,0.02)

  
ggsave("/scratch/rjp5nc/UK2022_2024/daphnia_phylo/usdobtusa_indv/dxy_cmp.png",
       plot = plot, width = 7, height = 6, dpi = 300)

m1 <- dxy_cmp$mito1
m2 <- dxy_cmp$mito2

lo <- pmin(m1, m2)
hi <- pmax(m1, m2)

dxy_cmp$comp <- paste0(lo, "_", hi)

dxy_cmp <- subset(dxy_cmp, comp != "pop1_pop2")

unique(dxy_cmp$comp)

plot <- ggplot(dxy_cmp, aes(x = comp, y = avg_dxy)) +
  geom_boxplot(outlier.shape = NA) +
  theme_bw() +
  labs(
    x = NULL,
    y = "Average dXY per window",
    title = "Within- vs between-mitotype divergence"
  ) + ylim(0,0.015)



ggsave("/scratch/rjp5nc/UK2022_2024/daphnia_phylo/usdobtusa_indv/dxy_cmp_box.pdf",
       plot = plot, width = 4, height = 4, dpi = 300)

ggsave("/scratch/rjp5nc/UK2022_2024/daphnia_phylo/usdobtusa_indv/dxy_cmp_box.png",
       plot = plot, width = 4, height = 4, dpi = 300)



dxy_cmp2 <- dxy_cmp %>%
  mutate(
    mito_loc1 = paste(loc1, mito1, sep = "_"),
    mito_loc2 = paste(loc2, mito2, sep = "_"),
    mito_a = pmin(mito_loc1, mito_loc2),
    mito_b = pmax(mito_loc1, mito_loc2)
  )


# now average after fixing direction
dxy_summary <- dxy_cmp2 %>%
  group_by(mito_a, mito_b) %>%
  summarise(mean_dxy = mean(avg_dxy, na.rm = TRUE), .groups = "drop")

# copy to both directions for plotting
dxy_summary_sym <- bind_rows(
  dxy_summary %>% rename(mito_loc1 = mito_a, mito_loc2 = mito_b),
  dxy_summary %>% rename(mito_loc1 = mito_b, mito_loc2 = mito_a)
) %>%
  distinct(mito_loc1, mito_loc2, .keep_all = TRUE)

# make full square grid
all_levels <- sort(unique(c(dxy_summary_sym$mito_loc1, dxy_summary_sym$mito_loc2)))

dxy_summary_full <- expand_grid(
  mito_loc1 = all_levels,
  mito_loc2 = all_levels
) %>%
  left_join(dxy_summary_sym, by = c("mito_loc1", "mito_loc2")) %>%
  mutate(
    mito_loc1 = factor(mito_loc1, levels = all_levels),
    mito_loc2 = factor(mito_loc2, levels = all_levels)
  )

heatmap_plot <- ggplot(
  dxy_summary_full,
  aes(x = mito_loc1, y = mito_loc2, fill = mean_dxy)
) +
  geom_tile(color = "white") +
  scale_fill_viridis_c(
    name = "Mean dXY",
    na.value = "grey90",
    limits = c(0, 0.006)
  ) +
  coord_equal() +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(
    x = "Population / Mitotype 1",
    y = "Population / Mitotype 2",
    title = "Pairwise dXY among Mitotype–Location Combinations"
  )


ggsave(
  "/scratch/rjp5nc/UK2022_2024/daphnia_phylo/usdobtusa_indv/dxy_heatmap.png",
  plot = heatmap_plot,
  width = 8,
  height = 7,
  dpi = 300
)







dxy_cmp$loc1 <- sub("_.*", "", dxy_cmp$pop1)
dxy_cmp$loc2 <- sub("_.*", "", dxy_cmp$pop2)

  
dxy_cmpP66 <- subset(dxy_cmp, loc1 == "P66" & loc2 == "P66")



plot <- ggplot(dxy_cmpP66, aes(x = comp, y = avg_dxy)) +
  geom_boxplot(outlier.shape = NA) +
  theme_bw() +
  labs(
    x = NULL,
    y = "Average dXY per window",
    title = "Within- vs between-mitotype divergence"
  ) + ylim(0,0.02)



ggsave("/scratch/rjp5nc/UK2022_2024/daphnia_phylo/usdobtusa_indv/dxy_cmpP66.png",
       plot = plot, width = 7, height = 6, dpi = 300)




dxy_cmpP63 <- subset(dxy_cmp, loc1 == "P63" & loc2 == "P63")

plot <- ggplot(dxy_cmpP63, aes(x = comp, y = avg_dxy)) +
  geom_boxplot(outlier.shape = NA) +
  theme_bw() +
  labs(
    x = NULL,
    y = "Average dXY per window",
    title = "Within- vs between-mitotype divergence"
  ) + ylim(0,0.02)



ggsave("/scratch/rjp5nc/UK2022_2024/daphnia_phylo/usdobtusa_indv/dxy_cmpP63.png",
       plot = plot, width = 7, height = 6, dpi = 300)




dxy_cmp_no58 <- subset(
  dxy_cmp,
  !grepl("^P58_", pop1) & !grepl("^P58_", pop2)
)



plot <- ggplot(dxy_cmp_no58, aes(x = comp, y = avg_dxy)) +
  geom_boxplot(outlier.shape = NA) +
  theme_bw() +
  labs(
    x = NULL,
    y = "Average dXY per window",
    title = "Within- vs between-mitotype divergence"
  ) + ylim(0,0.02)



ggsave("/scratch/rjp5nc/UK2022_2024/daphnia_phylo/usdobtusa_indv/dxy_cmp_no58.png",
       plot = plot, width = 7, height = 3, dpi = 300)









dxy_mat <- dxy_cmp %>%
  group_by(pop1, pop2) %>%
  summarise(
    mean_dxy = mean(avg_dxy, na.rm = TRUE),
    .groups = "drop"
  )

  dxy_mat_sym <- bind_rows(
  dxy_mat,
  dxy_mat %>% rename(pop1 = pop2, pop2 = pop1)
) %>%
  group_by(pop1, pop2) %>%
  summarise(mean_dxy = mean(mean_dxy), .groups = "drop")


  # pop_levels <- dxy_cmp %>%
  # distinct(pop1, loc1, mito1) %>%
  # arrange(loc1, mito1, pop1) %>%
  # pull(pop1)


  pop_levels <- dxy_cmp %>%
  distinct(pop1, mito1, loc1) %>%
  arrange(mito1, loc1, pop1) %>%   # <-- mitotype first
  pull(pop1)

dxy_mat_sym$pop1 <- factor(dxy_mat_sym$pop1, levels = pop_levels)
dxy_mat_sym$pop2 <- factor(dxy_mat_sym$pop2, levels = pop_levels)


dxy_mat_sym <- na.omit(dxy_mat_sym)

plot <- ggplot(dxy_mat_sym, aes(x = pop1, y = pop2, fill = mean_dxy)) +
  geom_tile() +
  scale_fill_viridis_c(option = "magma", name = "Mean Dxy", limits = c(0.000, 0.008))+
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
    axis.title = element_blank(),
    panel.grid = element_blank()
  ) +
  labs(
    title = "Mean Dxy between populations",
    subtitle = "Averaged across genomic windows"
  )




ggsave("/scratch/rjp5nc/UK2022_2024/daphnia_phylo/usdobtusa_indv/dxy_cmp_heatmap.png",
       plot = plot, width = 7, height = 6, dpi = 300)

dxy_mat_sym_nopop58 <- subset(
  dxy_mat_sym,
  !grepl("^P58_", pop1) & !grepl("^P58_", pop2)
)

plot <- ggplot(dxy_mat_sym_nopop58, aes(x = pop1, y = pop2, fill = mean_dxy)) +
  geom_tile() +
  scale_fill_viridis_c(option = "magma", name = "Mean dXY", limits = c(0.000, 0.008)) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
    axis.title = element_blank(),
    panel.grid = element_blank()
  ) +
  labs(
    title = "Mean dXY between populations",
    subtitle = "Averaged across genomic windows"
  )




ggsave("/scratch/rjp5nc/UK2022_2024/daphnia_phylo/usdobtusa_indv/dxy_cmp_heatmap_nopop58.png",
       plot = plot, width = 7, height = 6, dpi = 300)




dxy_cmp2 <- dxy_cmp

dxy_cmp2 <- dxy_cmp %>%
  mutate(
    window_pos_1 = as.numeric(window_pos_1),
    window_pos_2 = as.numeric(window_pos_2)
  )


dxy_cmp2 <- dxy_cmp2 %>%
  mutate(pos_mid = (window_pos_1 + window_pos_2) / 2)

  library(dplyr)

dxy_comp_avg <- dxy_cmp2 %>%
  group_by(chromosome, pos_mid, comp) %>%
  summarise(
    mean_dxy = mean(avg_dxy, na.rm = TRUE),
    .groups = "drop"
  )


  chrom_order <- dxy_comp_avg %>%
  distinct(chromosome) %>%
  arrange(chromosome) %>%
  pull(chromosome)

chrom_offsets <- dxy_comp_avg %>%
  group_by(chromosome) %>%
  summarise(chr_len = max(pos_mid)) %>%
  arrange(chromosome) %>%
  mutate(offset = lag(cumsum(chr_len), default = 0))

dxy_comp_avg <- dxy_comp_avg %>%
  left_join(chrom_offsets, by = "chromosome") %>%
  mutate(genome_pos = pos_mid + offset)



library(ggplot2)

ggplot(dxy_comp_avg, aes(x = genome_pos, y = mean_dxy)) +
  geom_point(size = 0.3, alpha = 0.6) +
  facet_wrap(~ comp, ncol = 1, scales = "free_y") +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank()
  ) +
  labs(
    x = "Genome position",
    y = "Mean dXY",
    title = "Genome-wide dXY averaged by mitotype comparison"
  )

plot <- ggplot(dxy_comp_avg, aes(genome_pos, mean_dxy)) +
  geom_point(size = 0.3, alpha = 0.6) +
  facet_wrap(~ comp, ncol = 1, scales = "free_y") +
  geom_vline(
    data = chrom_offsets,
    aes(xintercept = offset),
    color = "grey70",
    linewidth = 0.3
  ) +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank()
  )



ggsave("/scratch/rjp5nc/UK2022_2024/daphnia_phylo/usdobtusa_indv/dxy_cmp_heatmap_manhatten.png",
       plot = plot, width = 7, height = 6, dpi = 300)
