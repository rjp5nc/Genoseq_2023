#ijob -A berglandlab -c10 -p standard --mem=40G
#module load gcc/11.4.0  openmpi/4.1.4 icu R/4.3.1
#R


library(ggplot2)
library(ggalluvial)
library(dplyr)
library(viridis)
library(dplyr)
library(data.table)
library(patchwork)

metadata_with_clone <- read.csv("/project/berglandlab/Robert/UKSequencing2022_2024/old_stuff/metadata_with_clone.csv", header = TRUE)
metadata_with_clone <- subset(metadata_with_clone, clone !="Blank" & clone !="BLANK")
mitotypes <- read.csv("/scratch/rjp5nc/UK2022_2024/NA1_Dobtusa/allsites_mito/mito_types.csv")
genomic_types <- read.csv("/scratch/rjp5nc/UK2022_2024/daphnia_phylo/usdobtusa_indv/genomic_types_v2.csv")



pops <- read.table("/scratch/rjp5nc/UK2022_2024/daphnia_phylo/usdobtusa_indv/pops_fixed.txt",
                   header = FALSE, stringsAsFactors = FALSE)

genomic_ids <- genomic_types$CloneA
pop_ids <- pops$V1

# find those in pops but not in genomic_types
pops_not_in_genomic <- setdiff(pop_ids, genomic_ids)

# make a dataframe for these, with Group = "OO"
new_rows <- data.frame(
  CloneA = pops_not_in_genomic,
  Group = paste0("OO_", seq_along(pops_not_in_genomic)),
  stringsAsFactors = FALSE
)

# bind to genomic_types
genomic_types_extended <- rbind(
  genomic_types[, c("CloneA", "Group")],  # keep only relevant cols
  new_rows
)

genomic_types2 <- genomic_types_extended %>%
  left_join(metadata_with_clone, by = c("CloneA" = "Well")) %>%
  left_join(mitotypes, by = c("CloneA" = "sampleA"))

genomic_types2 <- subset(genomic_types2, date != "2023" & date != "2024")


genomic_types_filtered <- genomic_types2 %>%
  dplyr::select(all_of(c("CloneA", "date", "Group.x", "accuratelocation", "Group.y"))) %>%
  dplyr::rename(
    superclone = "Group.x",
    mitotype   = "Group.y"
  )


genomic_types_clean <- genomic_types_filtered %>%
  na.omit()

# Count (sum) by superclone and date
superclone_counts <- genomic_types_clean %>%
  group_by(superclone, accuratelocation, date) %>%
  summarise(count = n(), .groups = "drop")


  subset(genomic_types_clean, superclone == "G" & accuratelocation == "P62")
  subset(genomic_types_clean, superclone == "N" & accuratelocation == "P66")

# Count (sum) by mitotype and date
mitotype_counts <- genomic_types_clean %>%
  group_by(mitotype, accuratelocation, date) %>%
  summarise(count = n(), .groups = "drop")


mitotype_counts <- as.data.frame(mitotype_counts)

mitotype_counts$date <- as.Date(mitotype_counts$date, format = "%m/%d/%Y")
mitotype_counts$date[is.na(mitotype_counts$date)] <- as.Date(paste0(mitotype_counts$date[is.na(mitotype_counts$date)], "-01-01"))

# Reorder factor levels by date
mitotype_counts$date <- factor(mitotype_counts$date, levels = unique(mitotype_counts$date[order(mitotype_counts$date)]))



png("/scratch/rjp5nc/UK2022_2024/daphnia_phylo/usdobtusa_indv/mitotype_counts.png", res = 600,
    width = 10000, height = 5000)

# Plot
ggplot(mitotype_counts,
       aes(x = date, 
           stratum = mitotype, 
           alluvium = mitotype, 
           y = count,
           fill = mitotype,
           label = mitotype)) +
  geom_flow(alpha = 0.5, width = 0.3) +
  geom_stratum(width = 0.3, color = "grey30") +
  geom_text(stat = "stratum", size = 3) +
  scale_fill_viridis_d(option = "C") +
  theme_bw() + facet_grid(~accuratelocation, scales = "free_x")+
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "mitotype Transitions Over Time",
       y = "Count",
       x = "Timepoint")

dev.off()

library(dplyr)

mitotype_sum <- mitotype_counts %>%
  group_by(accuratelocation, mitotype) %>%
  summarise(total = sum(count), .groups = "drop")

mitotype_sum

p_mitotype <- 
ggplot(mitotype_counts,
       aes(x = date, 
           stratum = mitotype, 
           alluvium = mitotype, 
           y = count,
           label = mitotype)) +
  geom_flow(alpha = 0.5, width = 0.3) +
  geom_stratum(width = 0.3, color = "grey30") +
  geom_text(stat = "stratum", size = 3) +
  scale_fill_viridis_d(option = "C") +
  theme_bw() + facet_grid(~accuratelocation, scales = "free_x")+
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "mitotype Transitions Over Time",
       y = "Count",
       x = "Timepoint")





superclone_counts <- as.data.frame(superclone_counts)

superclone_counts$date <- as.Date(superclone_counts$date, format = "%m/%d/%Y")
superclone_counts$date[is.na(superclone_counts$date)] <- as.Date(paste0(superclone_counts$date[is.na(superclone_counts$date)], "-01-01"))

# Reorder factor levels by date
superclone_counts$date <- factor(superclone_counts$date, levels = unique(superclone_counts$date[order(superclone_counts$date)]))



# Identify OO* superclones
oo_clones <- unique(superclone_counts$superclone[grepl("^OO", superclone_counts$superclone)])
other_clones <- setdiff(unique(superclone_counts$superclone), oo_clones)

# Assign colors: gray for OO*, viridis for others
fill_colors <- c(
  setNames(rep("grey80", length(oo_clones)), oo_clones),
  setNames(viridis(length(other_clones), option = "C"), other_clones)
)

png("/scratch/rjp5nc/UK2022_2024/daphnia_phylo/usdobtusa_indv/superclone_counts.png", res = 600,
    width = 10000, height = 5000)

ggplot(superclone_counts,
       aes(x = date,
           stratum = superclone,
           alluvium = superclone,
           y = count,
          # fill = superclone,
           label = superclone)) +
  geom_flow(alpha = 0.5, width = 0.3) +
  geom_stratum(width = 0.3, color = "grey30") +
  geom_text(stat = "stratum", size = 3) +
  scale_fill_manual(
    values = fill_colors,
    breaks = other_clones  # only show non-OO* in legend
  ) +
  theme_bw() +
  facet_grid(~accuratelocation, scales = "free_x") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Superclones Over Time",
       y = "Count",
       x = "Timepoint")

dev.off()





# -------------------------------
# Figure 2: Superclones over time (by pond)
# -------------------------------
p_superclone_time <- ggplot(superclone_counts,
       aes(x = date,
           stratum = superclone,
           alluvium = superclone,
           y = count,
#           fill = superclone,
           label = superclone)) +
  geom_flow(alpha = 0.5, width = 0.3) +
  geom_stratum(width = 0.6, color = "grey30") +
  geom_text(stat = "stratum", size = 3) +
  scale_fill_manual(values = fill_colors, breaks = other_clones) + theme_bw() + facet_grid(~accuratelocation, scales = "free_x") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Superclones Over Time",
       y = "Count",
       x = "Timepoint")

ggsave(
  "/scratch/rjp5nc/UK2022_2024/daphnia_phylo/usdobtusa_indv/superclone_counts.pdf",
  plot = p_superclone_time,
  width = 16,
  height = 5
)

supermito_time <- p_superclone_time / p_mitotype +
  plot_annotation(tag_levels = "A")

ggsave(
  "/scratch/rjp5nc/UK2022_2024/daphnia_phylo/usdobtusa_indv/supermito_counts.pdf",
  plot = supermito_time,
  width = 12,
  height = 9
)














# Count (sum) by superclone and date
superclone_counts <- genomic_types_clean %>%
  group_by(superclone, accuratelocation) %>%
  summarise(count = n(), .groups = "drop")

superclone_counts <- as.data.frame(superclone_counts)

superclone_counts$date <- as.Date(superclone_counts$date, format = "%m/%d/%Y")
superclone_counts$date[is.na(superclone_counts$date)] <- as.Date(paste0(superclone_counts$date[is.na(superclone_counts$date)], "-01-01"))

# Reorder factor levels by date
superclone_counts$date <- factor(superclone_counts$date, levels = unique(superclone_counts$date[order(superclone_counts$date)]))



# Identify OO* superclones
oo_clones <- unique(superclone_counts$superclone[grepl("^OO", superclone_counts$superclone)])
other_clones <- setdiff(unique(superclone_counts$superclone), oo_clones)

# Assign colors: gray for OO*, viridis for others
fill_colors <- c(
  setNames(rep("grey80", length(oo_clones)), oo_clones),
  setNames(viridis(length(other_clones), option = "C"), other_clones)
)

png("/scratch/rjp5nc/UK2022_2024/daphnia_phylo/usdobtusa_indv/superclone_counts_overponds.png",
    width = 1000, height = 500)

ggplot(superclone_counts,
       aes(x = accuratelocation,
           stratum = superclone,
           alluvium = superclone,
           y = count,
           fill = superclone,
           label = superclone)) +
  geom_flow(alpha = 0.5, width = 0.3) +
  geom_stratum(width = 0.3, color = "grey30") +
  geom_text(stat = "stratum", size = 3) +
  scale_fill_manual(
    values = fill_colors,
    breaks = other_clones  # only show non-OO* in legend
  ) +
  theme_bw() +
  facet_grid(~accuratelocation, scales = "free_x") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Superclones Over Time",
       y = "Count",
       x = "Timepoint")

dev.off()









png("/scratch/rjp5nc/UK2022_2024/daphnia_phylo/usdobtusa_indv/superclone_counts_overponds.png", res = 600,
    width = 5000, height = 5000)

ggplot(superclone_counts,
       aes(x = accuratelocation,
           stratum = superclone,
           alluvium = superclone,
           y = count,
           fill = superclone,
           label = superclone)) +
  geom_flow(alpha = 0.5, width = 0.3) +
  geom_stratum(width = 0.3, color = "grey30") +
  geom_text(stat = "stratum", size = 3) +
  scale_fill_manual(
    values = fill_colors,
    breaks = other_clones  # only show non-OO* in legend
  ) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Superclones Over Time",
       y = "Count",
       x = "Timepoint")

dev.off()



superclone_counts <- genomic_types_clean %>%
  mutate(
    date = as.Date(date, format = "%m/%d/%Y"),
    year = format(date, "%Y")
  ) %>%
  group_by(superclone, accuratelocation, year) %>%
  summarise(count = n(), .groups = "drop")

# Filter out ponds (accuratelocation) that have no samples in each year
superclone_counts_filtered <- superclone_counts %>%
  group_by(year) %>%
  filter(sum(count) > 0) %>%  # ensures this year has any data
  group_by(year, accuratelocation) %>%
  filter(sum(count) > 0) %>%  # ensures this pond has any data in this year
  ungroup()

# Consistent factor ordering *within each year* (alphabetical)
superclone_counts_filtered <- superclone_counts_filtered %>%
  group_by(year) %>%
  mutate(accuratelocation = factor(accuratelocation, levels = unique(sort(accuratelocation)))) %>%
  ungroup()

# Order rows for stable flow layout
plot_df <- superclone_counts_filtered %>%
  arrange(year, superclone, accuratelocation)

# Identify OO* vs others
oo_clones    <- unique(plot_df$superclone[grepl("^OO", plot_df$superclone)])
other_clones <- sort(setdiff(unique(plot_df$superclone), oo_clones))  # alphabetically sorted
fill_colors <- c(
  setNames(rep("grey80", length(oo_clones)), oo_clones),
  setNames(viridis(length(other_clones), option = "C"), other_clones)
)





png("/scratch/rjp5nc/UK2022_2024/daphnia_phylo/usdobtusa_indv/superclone_counts_overponds_byyear.png",
    res = 600, width = 5000, height = 5000)

ggplot(plot_df,
       aes(x = accuratelocation,
           stratum = superclone,
           alluvium = superclone,
           y = count,
           fill = superclone,
           label = superclone)) +
  geom_flow(stat = "flow", aes.flow = "forward",
            alpha = 0.5, width = 0.3, knot.pos = 0.4) +
  geom_stratum(width = 0.3, color = "grey30") +
  geom_text(stat = "stratum", size = 3) +
  scale_fill_manual(values = fill_colors, breaks = other_clones) +
  facet_wrap(~ year, scales = "free_x") +
  labs(title = "Superclones Across Ponds by Year",
       x = "Pond", y = "Count") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.background = element_rect(fill = "grey90"),
    strip.text = element_text(size = 12, face = "bold")
  )

dev.off()















# ---- Step 1: Open GDS file ----

metadata <- read.csv("/project/berglandlab/Robert/UKSequencing2022_2024/old_stuff/2022_2024seqmetadata20250131.csv", header = TRUE)
metadata_with_clone <- read.csv("/project/berglandlab/Robert/UKSequencing2022_2024/old_stuff/metadata_with_clone.csv", header = TRUE)

samples <- read.csv("/scratch/rjp5nc/UK2022_2024/daphnia_phylo/Sample_ID_Species_merged_20250627.csv")

usobtusasamps <- subset(samples, Species == "Daphnia obtusa" & Continent == "NorthAmerica")
metadata_with_clone$clone <- trimws(metadata_with_clone$clone)

metadata_with_clone <- subset(metadata_with_clone, clone !="Blank")
metadata_with_clone <- subset(metadata_with_clone, clone !="BLANK")

head(metadata)
metadata$clone <- trimws(metadata$clone)
metadata <- metadata %>% 
  filter(!tolower(clone) %in% c("blank", "blanks", "na", "missing"))

df1 <- read.csv("/scratch/rjp5nc/UK2022_2024/daphnia_phylo/usdobtusa_indv/genomic_types_v2.csv")
df2 <- read.csv("/scratch/rjp5nc/UK2022_2024/daphnia_phylo/usdobtusa_indv/mito_types_v2.csv")

genomictypes <- df1[, c(3,4)]
mitotypes <- df2[, c(2,3)]

types <- merge(genomictypes,mitotypes, by="CloneA")

types$types <- paste(types$Group.x, types$Group.y, sep ="_")

table(types$types)
table(types$Group.x)
table(types$Group.y)

type_counts <- as.data.frame(table(types$types))

# Rename columns
colnames(type_counts) <- c("Type", "Count")

# View the table
print(type_counts)

# Optional: sort by count descending
type_counts <- type_counts[order(-type_counts$Count), ]

# Save to CSV
write.csv(type_counts, "/scratch/rjp5nc/UK2022_2024/daphnia_phylo/type_counts.csv", row.names = FALSE)

library(tidyverse)

combos <- types %>%
  count(across(2:4))

png("/scratch/rjp5nc/UK2022_2024/daphnia_phylo/usdobtusa_indv/genxmitotypes.png", res = 300, width = 2000, height = 3000)

# Make a bar plot
ggplot(combos, aes(x = Group.x, y = n, col=Group.y)) +
  geom_point(position = position_jitter(width = 0.2, height = 0)) +
  ylim(0,55)+
    geom_text(aes(label = n), vjust = -0.5, size = 4) +  # add counts above points
  labs(x = "Superclone", y = "Mitotype", title = "Counts of A_*, B_*, etc. grouped by prefix") +
  theme_bw()

dev.off()

subset(types, Group.y == "E" | Group.y == "F")

subset(types, Group.x == "A")







metadata_with_cloneA_label_no_NA_filtered <- read.csv("/scratch/rjp5nc/UK2022_2024/daphnia_phylo/usdobtusa_indv/Gilmer_A_het_blocks_all.csv")

metadata_with_cloneA_label_no_NA_filtered$signature <-
  sprintf("%08d", metadata_with_cloneA_label_no_NA_filtered$signature)

A_signature_counts <- metadata_with_cloneA_label_no_NA_filtered %>%
  mutate(
    date = as.Date(date, format = "%m/%d/%Y"),
    superclone = paste0("A_", signature)
  ) %>%
  count(superclone, accuratelocation, date, name = "count")


superclone_counts_nonA <- genomic_types_clean %>%
  mutate(date = as.Date(date, format = "%m/%d/%Y")) %>%
  filter(!is.na(date)) %>%
  group_by(superclone, accuratelocation, date) %>%
  summarise(count = n(), .groups = "drop") %>%
  filter(superclone != "A")   # drop old aggregated A

# A_signature_counts already has: superclone, accuratelocation, date, count
# (make sure date is Date)
A_signature_counts2 <- A_signature_counts %>%
  mutate(date = as.Date(date)) %>%
  select(superclone, accuratelocation, date, count)

# Combine: non-A + A signatures
superclone_counts_fixed <- bind_rows(superclone_counts_nonA, A_signature_counts2) %>%
  arrange(accuratelocation, date, superclone)

# sanity: should be zero
sum(is.na(superclone_counts_fixed$date))



png("/scratch/rjp5nc/UK2022_2024/daphnia_phylo/usdobtusa_indv/superclone_counts_withA_sigs.png", res = 600,
    width = 16000, height = 5000)

ggplot(superclone_counts_fixed,
       aes(x = date,
           stratum = superclone,
           alluvium = superclone,
           y = count,
           fill = superclone,
           label = superclone)) +
  geom_flow(alpha = 0.5, width = 0.3) +
  geom_stratum(width = 0.3, color = "grey30") +
  geom_text(stat = "stratum", size = 3) +
  scale_fill_manual(
    values = fill_colors,
    breaks = other_clones  # only show non-OO* in legend
  ) +
  theme_bw() +
  facet_grid(~accuratelocation, scales = "free_x") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Superclones Over Time",
       y = "Count",
       x = "Timepoint")

dev.off()

superclone_counts_fixed2 <- superclone_counts_fixed %>%
  mutate(
    date = as.Date(date),
    date_f = factor(format(date, "%Y-%m-%d"),
                    levels = sort(unique(format(date, "%Y-%m-%d"))))
  )

png("/scratch/rjp5nc/UK2022_2024/daphnia_phylo/usdobtusa_indv/superclone_counts_withA_sigs.png",
    res = 600, width = 14000, height = 5000)

ggplot(superclone_counts_fixed2,
       aes(x = date_f,
           stratum = superclone,
           alluvium = superclone,
           y = count,
           fill = superclone,
           label = superclone)) +
  geom_flow(alpha = 0.5, width = 0.3) +
  geom_stratum(width = 0.5, color = "grey30") +
  geom_text(stat = "stratum", size = 3) +
  scale_x_discrete(drop = TRUE) +
  scale_fill_manual(values = fill_colors, breaks = other_clones) +
  theme_bw() +
  facet_grid(~accuratelocation, scales = "free_x", space = "free_x") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Superclones Over Time", y = "Count", x = "Timepoint")

dev.off()



# -------------------------------
# Figure 1: Mitotype transitions over time
# -------------------------------
p_mitotype <- ggplot(mitotype_counts,
       aes(x = date, 
           stratum = mitotype, 
           alluvium = mitotype, 
           y = count,
           fill = mitotype,
           label = mitotype)) +
  geom_flow(alpha = 0.5, width = 0.3) +
  geom_stratum(width = 0.3, color = "grey30") +
  geom_text(stat = "stratum", size = 3) +
  scale_fill_viridis_d(option = "C") +
  theme_bw() +
  facet_grid(~accuratelocation, scales = "free_x") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Mitotype Transitions Over Time",
       y = "Count",
       x = "Timepoint")

ggsave(
  "/scratch/rjp5nc/UK2022_2024/daphnia_phylo/usdobtusa_indv/mitotype_counts.pdf",
  plot = p_mitotype,
  width = 16,
  height = 8
)





# -------------------------------
# Figure 3: Superclones aggregated across ponds
# -------------------------------
p_superclone_ponds <- ggplot(superclone_counts,
       aes(x = accuratelocation,
           stratum = superclone,
           alluvium = superclone,
           y = count,
           fill = superclone,
           label = superclone)) +
  geom_flow(alpha = 0.5, width = 0.3) +
  geom_stratum(width = 0.3, color = "grey30") +
  geom_text(stat = "stratum", size = 3) +
  scale_fill_manual(values = fill_colors, breaks = other_clones) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Superclones Across Ponds",
       y = "Count",
       x = "Pond")

ggsave(
  "/scratch/rjp5nc/UK2022_2024/daphnia_phylo/usdobtusa_indv/superclone_counts_overponds.pdf",
  plot = p_superclone_ponds,
  width = 10,
  height = 8
)



# -------------------------------
# Figure 4: Superclones across ponds by year
# -------------------------------
p_superclone_byyear <- ggplot(plot_df,
       aes(x = accuratelocation,
           stratum = superclone,
           alluvium = superclone,
           y = count,
           fill = superclone,
           label = superclone)) +
  geom_flow(stat = "flow", aes.flow = "forward",
            alpha = 0.5, width = 0.3, knot.pos = 0.4) +
  geom_stratum(width = 0.3, color = "grey30") +
  geom_text(stat = "stratum", size = 3) +
  scale_fill_manual(values = fill_colors, breaks = other_clones) +
  facet_wrap(~ year, scales = "free_x") +
  labs(title = "Superclones Across Ponds by Year",
       x = "Pond", y = "Count") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.background = element_rect(fill = "grey90"),
    strip.text = element_text(size = 12, face = "bold")
  )

ggsave(
  "/scratch/rjp5nc/UK2022_2024/daphnia_phylo/usdobtusa_indv/superclone_counts_overponds_byyear.pdf",
  plot = p_superclone_byyear,
  width = 14,
  height = 10
)



# -------------------------------
# Figure 5: Genomic × mitotype combinations
# -------------------------------
p_genxmito <- ggplot(combos, aes(x = Group.x, y = n, col = Group.y)) +
  geom_point(position = position_jitter(width = 0.2, height = 0)) +
  ylim(0, 55) +
  geom_text(aes(label = n), vjust = -0.5, size = 4) +
  labs(x = "Superclone",
       y = "Count",
       title = "Counts of Genomic × Mitotype Combinations") +
  theme_bw()

ggsave(
  "/scratch/rjp5nc/UK2022_2024/daphnia_phylo/usdobtusa_indv/genxmitotypes.pdf",
  plot = p_genxmito,
  width = 8,
  height = 10
)



# -------------------------------
# Figure 6: Superclones over time with A signatures
# -------------------------------
p_superclone_A <- ggplot(superclone_counts_fixed,
       aes(x = date,
           stratum = superclone,
           alluvium = superclone,
           y = count,
           fill = superclone,
           label = superclone)) +
  geom_flow(alpha = 0.5, width = 0.3) +
  geom_stratum(width = 0.3, color = "grey30") +
  geom_text(stat = "stratum", size = 3) +
  scale_fill_manual(values = fill_colors, breaks = other_clones) +
  theme_bw() +
  facet_grid(~accuratelocation, scales = "free_x") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Superclones Over Time (A Signatures)",
       y = "Count",
       x = "Timepoint")

ggsave(
  "/scratch/rjp5nc/UK2022_2024/daphnia_phylo/usdobtusa_indv/superclone_counts_withA_sigs.pdf",
  plot = p_superclone_A,
  width = 18,
  height = 8
)



# -------------------------------
# Figure 7: Superclones over time with A signatures (discrete dates)
# -------------------------------
p_superclone_A2 <- ggplot(superclone_counts_fixed2,
       aes(x = date_f,
           stratum = superclone,
           alluvium = superclone,
           y = count,
           fill = superclone,
           label = superclone)) +
  geom_flow(alpha = 0.5, width = 0.3) +
  geom_stratum(width = 0.5, color = "grey30") +
  geom_text(stat = "stratum", size = 3) +
  scale_x_discrete(drop = TRUE) +
  scale_fill_manual(values = fill_colors, breaks = other_clones) +
  theme_bw() +
  facet_grid(~accuratelocation, scales = "free_x", space = "free_x") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Superclones Over Time (A Signatures)",
       y = "Count",
       x = "Timepoint")

ggsave(
  "/scratch/rjp5nc/UK2022_2024/daphnia_phylo/usdobtusa_indv/superclone_counts_withA_sigs_discrete.pdf",
  plot = p_superclone_A2,
  width = 18,
  height = 8
)
