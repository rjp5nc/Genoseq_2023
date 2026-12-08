#ijob -A berglandlab -c10 -p standard --mem=40G
#module load gcc/11.4.0  openmpi/4.1.4 icu R/4.3.1;R







suppressPackageStartupMessages({
  library(vcfR)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(readr)
  library(ggplot2)
})

# ---- paths (edit if needed) ----
VCF_IN   <- "/scratch/rjp5nc/UK2022_2024/NA1_Dobtusa/allsites_mito/snpeff/output.ann.vcf"
MITO_TSV <- "/scratch/rjp5nc/UK2022_2024/NA1_Dobtusa/allsites_mito/mito_types.csv"
OUT_DIR  <- "/scratch/rjp5nc/UK2022_2024/NA1_Dobtusa/allsites_mito/snpeff"
PREFIX   <- "biallelic.snp_lists"

GROUP1 <- c("A","B","C")   # merged group ABC

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

OUT_WITHIN_MITO_CSV   <- file.path(OUT_DIR, paste0(PREFIX, ".within_mitotypes.polymorphic.csv"))
OUT_PAIR_FIXED_CSV    <- file.path(OUT_DIR, paste0(PREFIX, ".between_mitotypes.fixed_differences.csv"))
OUT_GROUP_FIXED_CSV   <- file.path(OUT_DIR, paste0(PREFIX, ".between_groups.ABC_vs_Other.fixed_differences.csv"))

# ============================================================
# (1) Load mitotype map (force first 2 cols if needed)
# ============================================================
mito_df_raw <- suppressMessages(read_delim(
  MITO_TSV,
  delim = ifelse(grepl("\\.csv$", MITO_TSV, ignore.case = TRUE), ",", "\t"),
  show_col_types = FALSE
))

if (!all(c("sample","mitotype") %in% names(mito_df_raw))) {
  if (ncol(mito_df_raw) < 2) stop("MITO_TSV must have >= 2 columns.")
  mito_df_raw <- mito_df_raw[, 1:2]
  names(mito_df_raw) <- c("sample","mitotype")
}

mito_df <- mito_df_raw %>%
  transmute(sample = as.character(sample),
            mitotype = as.character(mitotype)) %>%
  filter(!is.na(sample), !is.na(mitotype)) %>%
  distinct() %>%
  mutate(group = ifelse(mitotype %in% GROUP1, "ABC", "Other"))

# ============================================================
# (2) Read VCF, subset to biallelic, subset samples
# ============================================================
vcf    <- read.vcfR(VCF_IN, verbose = FALSE)
gt_all <- extract.gt(vcf, element = "GT")                  # variants x samples
fix_all <- as.data.frame(vcf@fix, stringsAsFactors = FALSE)

bial_mask <- !is.na(fix_all$ALT) & !str_detect(fix_all$ALT, ",")
fix_bi <- fix_all[bial_mask, , drop = FALSE]
gt_bi  <- gt_all[bial_mask, , drop = FALSE]
info_bi <- getINFO(vcf)[bial_mask]

keep_samples <- intersect(colnames(gt_bi), mito_df$sample)
if (length(keep_samples) < 2) stop("Too few VCF samples match mitotype map.")
gt_bi <- gt_bi[, keep_samples, drop = FALSE]
mito_df <- mito_df %>% filter(sample %in% keep_samples)

# ============================================================
# (3) Parse ANN -> gene + effect (syn/nonsyn), prefer missense if present
# ============================================================
parse_ann <- function(info) {
  if (is.na(info) || !str_detect(info, "ANN=")) return(c(NA_character_, NA_character_))
  ann <- str_replace(info, "^.*ANN=", "")
  ann <- str_split(ann, ";", n = 2, simplify = TRUE)[1]
  entries <- str_split(ann, ",")[[1]]

  gene_syn <- NA_character_
  for (e in entries) {
    f <- str_split(e, "\\|", simplify = TRUE)
    if (ncol(f) < 5) next
    eff  <- f[1,2]
    gene <- f[1,4]
    if (is.na(gene) || gene == "") next

    if (str_detect(eff, "missense_variant")) return(c(gene, "nonsyn"))
    if (is.na(gene_syn) && str_detect(eff, "synonymous_variant")) gene_syn <- gene
  }
  if (!is.na(gene_syn)) return(c(gene_syn, "syn"))
  c(NA_character_, NA_character_)
}

anno_mat <- t(vapply(info_bi, parse_ann, FUN.VALUE = character(2)))
fix_bi$gene   <- anno_mat[,1]
fix_bi$effect <- anno_mat[,2]

keep_eff <- !is.na(fix_bi$gene) & fix_bi$effect %in% c("syn","nonsyn")
fix2 <- fix_bi[keep_eff, , drop = FALSE]
gt2  <- gt_bi[keep_eff, , drop = FALSE]

if (nrow(fix2) == 0) stop("No syn/nonsyn biallelic records after ANN parsing.")

# ============================================================
# (4) GT -> allele index (first allele)
# ============================================================
gt_to_allele <- function(x) {
  if (is.na(x) || x %in% c(".", "./.", ".|.")) return(NA_integer_)
  a <- str_split(x, "[/|]", simplify = TRUE)[1]
  suppressWarnings(as.integer(a))
}
allele_mat <- apply(gt2, c(1,2), gt_to_allele)

# ============================================================
# (5) Build a variant annotation table (one row per variant)
# ============================================================
var_tbl <- tibble(
  variant_index = seq_len(nrow(fix2)),
  CHROM = fix2$CHROM,
  POS   = as.integer(fix2$POS),
  REF   = fix2$REF,
  ALT   = fix2$ALT,
  variant_id = paste(fix2$CHROM, fix2$POS, fix2$REF, fix2$ALT, sep=":"),
  gene  = fix2$gene,
  effect = fix2$effect
)

# ============================================================
# (6) Helper: fixed allele and polymorphic flag within a sample set
# ============================================================
fixed_allele <- function(mat, samples) {
  sub <- mat[, samples, drop = FALSE]
  apply(sub, 1, function(v) {
    vv <- v[!is.na(v)]
    u <- unique(vv)
    if (length(u) == 1) u[1] else NA_integer_
  })
}

is_poly <- function(mat, samples) {
  if (length(samples) < 2) return(rep(FALSE, nrow(mat)))
  sub <- mat[, samples, drop = FALSE]
  apply(sub, 1, function(v) {
    vv <- v[!is.na(v)]
    length(unique(vv)) > 1
  })
}

# ============================================================
# (7) (A) SNPs polymorphic WITHIN each mitotype
# ============================================================
mito_levels <- sort(unique(mito_df$mitotype))
mito_to_samples <- split(mito_df$sample, mito_df$mitotype)

within_list <- lapply(mito_levels, function(m) {
  s <- mito_to_samples[[m]]
  if (length(s) < 2) return(NULL)
  idx <- which(is_poly(allele_mat, s))
  if (length(idx) == 0) return(NULL)

  var_tbl[idx, ] %>%
    mutate(mitotype = m) %>%
    select(mitotype, variant_id, CHROM, POS, REF, ALT, gene, effect)
})
within_mito_snps <- bind_rows(within_list)



write_csv(within_mito_snps, OUT_WITHIN_MITO_CSV)

# ============================================================
# (8) (B) SNPs FIXED DIFFERENCES between each mitotype pair
#     Condition: both mitotypes fixed (non-NA) and alleles differ
# ============================================================
fixed_by_mito <- sapply(mito_levels, function(m) fixed_allele(allele_mat, mito_to_samples[[m]]))
if (is.vector(fixed_by_mito)) fixed_by_mito <- matrix(fixed_by_mito, ncol = 1, dimnames = list(NULL, mito_levels))

pair_mat <- t(combn(mito_levels, 2))
pair_df <- tibble(mitoA = pair_mat[,1], mitoB = pair_mat[,2])

pair_rows <- vector("list", nrow(pair_df))
for (k in seq_len(nrow(pair_df))) {
  a <- pair_df$mitoA[k]; b <- pair_df$mitoB[k]
  fa <- fixed_by_mito[, a]
  fb <- fixed_by_mito[, b]
  idx <- which(!is.na(fa) & !is.na(fb) & fa != fb)
  if (length(idx) == 0) next

  pair_rows[[k]] <- var_tbl[idx, ] %>%
    mutate(
      mitoA = a, mitoB = b,
      pair = paste0(a, " vs ", b),
      alleleA = fa[idx],
      alleleB = fb[idx]
    ) %>%
    select(pair, mitoA, mitoB, variant_id, CHROM, POS, REF, ALT, gene, effect, alleleA, alleleB)
}

pair_fixed_snps <- bind_rows(pair_rows)
write_csv(pair_fixed_snps, OUT_PAIR_FIXED_CSV)

# ============================================================
# (9) (C) SNPs FIXED DIFFERENCES between merged groups: ABC vs Other
# ============================================================
group_levels <- c("ABC","Other")
group_to_samples <- split(mito_df$sample, mito_df$group)[group_levels]

fa_g <- fixed_allele(allele_mat, group_to_samples[["ABC"]])
fb_g <- fixed_allele(allele_mat, group_to_samples[["Other"]])

idx_g <- which(!is.na(fa_g) & !is.na(fb_g) & fa_g != fb_g)

group_fixed_snps <- var_tbl[idx_g, ] %>%
  mutate(
    groupA = "ABC",
    groupB = "Other",
    comparison = "ABC vs Other",
    alleleA = fa_g[idx_g],
    alleleB = fb_g[idx_g]
  ) %>%
  select(comparison, groupA, groupB, variant_id, CHROM, POS, REF, ALT, gene, effect, alleleA, alleleB)

write_csv(group_fixed_snps, OUT_GROUP_FIXED_CSV)

message("Wrote CSVs:\n",
        OUT_WITHIN_MITO_CSV, "\n",
        OUT_PAIR_FIXED_CSV, "\n",
        OUT_GROUP_FIXED_CSV)




OUT_MERGED_CSV <- file.path(OUT_DIR, paste0(PREFIX, ".ALL_SNP_LISTS.merged.csv"))
OUT_POS_PNG    <- file.path(OUT_DIR, paste0(PREFIX, ".ALL_SNP_LISTS.position.png"))
OUT_POS_PDF    <- sub("\\.png$", ".pdf", OUT_POS_PNG)

GROUP1 <- c("A","B","C") # ABC
# If you already have mito_df$group from earlier, this will just re-derive consistently:
if (!("group" %in% names(mito_df))) {
  mito_df <- mito_df %>%
    mutate(group = if_else(mitotype %in% GROUP1, "ABC", "Other"))
}

# ----------------------------
# Variant metadata table
# ----------------------------
var_meta <- fix2 %>%
  mutate(
    variant_index = seq_len(n()),
    POS = as.integer(POS),
    effect = as.character(effect),
    gene   = as.character(gene)
  ) %>%
  select(variant_index, CHROM, POS, REF, ALT, gene, effect)

stopifnot(nrow(var_meta) == nrow(allele_mat))

# ----------------------------
# Helper: fixed allele per set of samples
# ----------------------------
fixed_allele_vec <- function(allele_mat, samples) {
  if (length(samples) < 1) return(rep(NA_integer_, nrow(allele_mat)))
  sub <- allele_mat[, samples, drop = FALSE]
  apply(sub, 1, function(v) {
    vv <- v[!is.na(v)]
    u <- unique(vv)
    if (length(u) == 1) u[1] else NA_integer_
  })
}

# ----------------------------
# (1) Within each mitotype: polymorphic sites
# ----------------------------
mito_levels     <- sort(unique(mito_df$mitotype))
mito_to_samples <- split(mito_df$sample, mito_df$mitotype)

poly_by_mito <- matrix(FALSE, nrow = nrow(allele_mat), ncol = length(mito_levels),
                      dimnames = list(NULL, mito_levels))
for (m in mito_levels) {
  s <- mito_to_samples[[m]]
  if (length(s) < 2) next
  sub <- allele_mat[, s, drop = FALSE]
  poly_by_mito[, m] <- apply(sub, 1, function(v) {
    vv <- v[!is.na(v)]
    length(unique(vv)) > 1
  })
}

df_within_mito <- as.data.frame(poly_by_mito) %>%
  mutate(variant_index = seq_len(nrow(poly_by_mito))) %>%
  pivot_longer(-variant_index, names_to = "mitotype", values_to = "is_poly") %>%
  filter(is_poly) %>%
  transmute(
    variant_index,
    class = "within_mitotype_polymorphic",
    comparison = mitotype
  ) %>%
  left_join(var_meta, by = "variant_index")

# ----------------------------
# (2) Fixed SNPs between individual mitotypes (pairwise fixed differences)
#     Condition: both mitotypes fixed (no within-mito polymorphism among called),
#     and fixed alleles differ.
# ----------------------------
fixed_by_mito <- matrix(NA_integer_, nrow = nrow(allele_mat), ncol = length(mito_levels),
                        dimnames = list(NULL, mito_levels))
for (m in mito_levels) {
  s <- mito_to_samples[[m]]
  fixed_by_mito[, m] <- fixed_allele_vec(allele_mat, s)
}

pair_mat <- t(combn(mito_levels, 2))
pair_df  <- tibble(mitoA = pair_mat[,1], mitoB = pair_mat[,2]) %>%
  mutate(pair = paste0(mitoA, " vs ", mitoB))

pair_hits <- vector("list", nrow(pair_df))
for (k in seq_len(nrow(pair_df))) {
  a <- pair_df$mitoA[k]
  b <- pair_df$mitoB[k]
  fa <- fixed_by_mito[, a]
  fb <- fixed_by_mito[, b]
  idx <- which(!is.na(fa) & !is.na(fb) & fa != fb)
  if (length(idx) == 0) next

  pair_hits[[k]] <- tibble(
    variant_index = idx,
    class = "between_mitotypes_fixed",
    comparison = pair_df$pair[k]
  )
}

df_between_pairs <- bind_rows(pair_hits) %>%
  left_join(var_meta, by = "variant_index")

# ----------------------------
# (3) Fixed SNPs between ABC vs Other (merged groups)
# ----------------------------
group_levels <- c("ABC","Other")
group_to_samples <- split(mito_df$sample, mito_df$group)[group_levels]

fa_g <- fixed_allele_vec(allele_mat, group_to_samples[["ABC"]])
fb_g <- fixed_allele_vec(allele_mat, group_to_samples[["Other"]])
idx_g <- which(!is.na(fa_g) & !is.na(fb_g) & fa_g != fb_g)

df_between_groups <- tibble(
  variant_index = idx_g,
  class = "between_groups_fixed",
  comparison = "ABC vs Other"
) %>%
  left_join(var_meta, by = "variant_index")

# ----------------------------
# MERGE ALL INTO ONE CSV
# ----------------------------
all_snps <- bind_rows(df_within_mito, df_between_pairs, df_between_groups) %>%
  filter(!is.na(gene), effect %in% c("syn","nonsyn")) %>%
  mutate(
    effect = recode(effect, syn = "Synonymous", nonsyn = "Nonsynonymous"),
    class  = factor(class, levels = c("within_mitotype_polymorphic",
                                     "between_mitotypes_fixed",
                                     "between_groups_fixed"))
  ) %>%
  arrange(CHROM, POS, gene, class, comparison)

# write CSV
readr::write_csv(all_snps, OUT_MERGED_CSV)
message("Wrote merged CSV: ", OUT_MERGED_CSV)

# ============================================================
# PLOT: show where these differences sit along the genome
#   x = position
#   y = class (within vs between vs merged-group between)
#   color = effect (syn vs nonsyn)
#   faceted by gene (good for mito)
# ============================================================
p_pos <- ggplot(all_snps, aes(x = POS, y = class, color = effect)) +
  geom_point(alpha = 0.65, size = 1.4, position = position_jitter(height = 0.12, width = 0)) +
  facet_wrap(~ gene, scales = "free_x", ncol = 2) +
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    strip.text = element_text(size = 9)
  ) +
  labs(
    x = "Genomic position (POS)",
    y = "SNP class",
    color = "Effect",
    title = "Synonymous vs nonsynonymous SNPs by position",
    subtitle = "Merged table: within-mitotype polymorphism, pairwise fixed differences, and ABC vs Other fixed differences (biallelic)"
  )

ggsave(OUT_POS_PNG, p_pos, width = 20, height = 15, dpi = 300)
ggsave(OUT_POS_PDF, p_pos, width = 20, height = 15, device = cairo_pdf)
message("Wrote position plot:\n", OUT_POS_PNG, "\n", OUT_POS_PDF)



between_groups <- (subset(all_snps, class == "between_groups_fixed"))


freq_one_var_dplyr <- between_groups %>%
  count(gene)
print(freq_one_var_dplyr)

# Frequency by two variables
freq_two_vars_dplyr <- between_groups %>%
  count(gene, effect)
print(freq_two_vars_dplyr)

freq_two_vars_dplyrnonsyn <- subset(freq_two_vars_dplyr, effect == "Nonsynonymous")

merged122 <- left_join(freq_one_var_dplyr, freq_two_vars_dplyrnonsyn, by = "gene")

merged122$n.y[is.na(merged122$n.y)] <- 0

merged122$nonsynovertotal <- merged122$n.y/merged122$n.x
merged122$synovertotal <- 1-(merged122$n.y/merged122$n.x)


p_pos_nonvssyn <- ggplot(merged122, aes(x = nonsynovertotal, y = synovertotal, color = gene)) +
  geom_point() +
  theme_bw() +
  labs(
    x = "prop nonsyn",
    y = "prop syn",
  ) + xlim(0,1)+ylim(0,1)

ggsave("/scratch/rjp5nc/UK2022_2024/NA1_Dobtusa/allsites_mito/snpeff/nonsynoversyn.png", p_pos_nonvssyn, width = 9, height = 5, dpi = 300)


merged122$pNpS <- merged122$n.y / (merged122$n.x - merged122$n.y)
merged122$pN <- merged122$n.y 
merged122$pS <- (merged122$n.x - merged122$n.y)

merged122clean <- merged122

merged122clean$gene <- sub("^cds_transcript_", "", merged122clean$gene)


p_pos_nonvssyn2 <- ggplot(merged122clean, aes(x = gene, y = pNpS)) +
  geom_point() +
  geom_text(
    aes(label = paste0("N=", pN, "  S=", pS)),
    vjust = -0.6,
    size = 3,
    show.legend = FALSE
  ) +
  scale_x_discrete(expand = expansion(mult = c(0.05, 0.05))) +
  theme_bw() + ylim(0,1)+
  labs(
    x = "Gene",
    y = "pNpS"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

ggsave(
  "/scratch/rjp5nc/UK2022_2024/NA1_Dobtusa/allsites_mito/snpeff/ABCvOtherpNpS.png",
  p_pos_nonvssyn2,
  width = 11,
  height = 4,
  dpi = 300
)



ggsave(
  "/scratch/rjp5nc/UK2022_2024/NA1_Dobtusa/allsites_mito/snpeff/ABCvOtherpNpS.pdf",
  p_pos_nonvssyn2,
  width = 11,
  height = 4,
  dpi = 300
)




















between_mitotypes_fixed <- (subset(all_snps, class == "between_mitotypes_fixed"))


freq_one_var_dplyr_mito <- between_mitotypes_fixed %>%
  count(gene, comparison)
print(freq_one_var_dplyr_mito)

# Frequency by two variables
freq_two_vars_dplyr_mito <- between_mitotypes_fixed %>%
  count(gene, effect, comparison)
print(freq_two_vars_dplyr_mito)

freq_two_vars_dplyr_mitononsyn <- subset(freq_two_vars_dplyr_mito, effect == "Nonsynonymous")
freq_two_vars_dplyr_mitosyn <- subset(freq_two_vars_dplyr_mito, effect == "Synonymous")

colnames(freq_two_vars_dplyr_mitononsyn) <- c("gene", "effect", "comparison", "numbernonsyn")
colnames(freq_two_vars_dplyr_mitosyn) <- c("gene", "effect", "comparison", "numbersyn")
colnames(freq_one_var_dplyr_mito) <- c("gene", "comparison", "total")


merged3 <- left_join(freq_one_var_dplyr_mito, freq_two_vars_dplyr_mitononsyn, by = c("gene", "comparison"))
merged4 <- left_join(merged3, freq_two_vars_dplyr_mitosyn, by = c("gene", "comparison"))

merged4$numbernonsyn[is.na(merged4$numbernonsyn)] <- 0
merged4$numbersyn[is.na(merged4$numbersyn)] <- 0.5

merged4$pNpS <- merged4$numbernonsyn/ merged4$numbersyn


merged4$gene <- sub("^cds_transcript_", "", merged4$gene)


p_pos_nonvssyn3 <- ggplot(merged4, aes(x = gene, y = pNpS)) +
  geom_point() + facet_wrap(~comparison)+
  geom_text(
    aes(label = paste0("N=", numbernonsyn, "  S=", numbersyn)),
    vjust = -0.6,
    size = 3,
    show.legend = FALSE
  ) +
  scale_x_discrete(expand = expansion(mult = c(0.05, 0.05))) +
  theme_bw() + ylim(0,5)+
  labs(
    x = "Gene",
    y = "pNpS"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

ggsave(
  "/scratch/rjp5nc/UK2022_2024/NA1_Dobtusa/allsites_mito/snpeff/ABCvOtherpNpS_comps.png",
  p_pos_nonvssyn3,
  width = 11,
  height = 11,
  dpi = 300
)

ggsave(
  "/scratch/rjp5nc/UK2022_2024/NA1_Dobtusa/allsites_mito/snpeff/ABCvOtherpNpS.pdf",
  p_pos_nonvssyn3,
  width = 11,
  height = 4,
  dpi = 300
)








between_mitotypes_fixed <- (subset(all_snps, class == "between_mitotypes_fixed"))


freq_one_var_dplyr_mito <- between_mitotypes_fixed %>%
  count(comparison)
print(freq_one_var_dplyr_mito)

# Frequency by two variables
freq_two_vars_dplyr_mito <- between_mitotypes_fixed %>%
  count(effect, comparison)
print(freq_two_vars_dplyr_mito)

freq_two_vars_dplyr_mitononsyn <- subset(freq_two_vars_dplyr_mito, effect == "Nonsynonymous")
freq_two_vars_dplyr_mitosyn <- subset(freq_two_vars_dplyr_mito, effect == "Synonymous")

colnames(freq_two_vars_dplyr_mitononsyn) <- c("effect", "comparison", "numbernonsyn")
colnames(freq_two_vars_dplyr_mitosyn) <- c("effect", "comparison", "numbersyn")
colnames(freq_one_var_dplyr_mito) <- c("comparison", "total")


merged3 <- left_join(freq_one_var_dplyr_mito, freq_two_vars_dplyr_mitononsyn, by = c("comparison"))
merged4 <- left_join(merged3, freq_two_vars_dplyr_mitosyn, by = c("comparison"))

merged4$numbernonsyn[is.na(merged4$numbernonsyn)] <- 0
merged4$numbersyn[is.na(merged4$numbersyn)] <- 0.5

merged4$pNpS <- merged4$numbernonsyn/ merged4$numbersyn


merged4$gene <- sub("^cds_transcript_", "", merged4$gene)


p_pos_nonvssyn4 <- ggplot(merged4, aes(x = comparison, y = pNpS)) +
  geom_point()+
  geom_text(
    aes(label = paste0("N=", numbernonsyn, "  S=", numbersyn)),
    vjust = -0.6,
    size = 3,
    show.legend = FALSE
  ) +
  scale_x_discrete(expand = expansion(mult = c(0.05, 0.05))) +
  theme_bw() + ylim(0,0.5)+
  labs(
    x = "Gene",
    y = "pNpS"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

ggsave(
  "/scratch/rjp5nc/UK2022_2024/NA1_Dobtusa/allsites_mito/snpeff/ABCvOtherpNpS_comps_nogene.png",
  p_pos_nonvssyn4,
  width = 11,
  height = 11,
  dpi = 300
)



ggsave(
  "/scratch/rjp5nc/UK2022_2024/NA1_Dobtusa/allsites_mito/snpeff/ABCvOtherpNpS_comps_nogene.pdf",
  p_pos_nonvssyn4,
  width = 11,
  height = 4,
  dpi = 300
)







p_pos_nonvssyn4 <- ggplot(merged4, aes(x = comparison, y = pNpS)) +
  geom_point()+
  geom_text(
    aes(label = paste0("N=", numbernonsyn, "  S=", numbersyn)),
    vjust = -0.6,
    size = 3,
    show.legend = FALSE
  ) +
  scale_x_discrete(expand = expansion(mult = c(0.05, 0.05))) +
  theme_bw() + ylim(0,5)+
  labs(
    x = "Gene",
    y = "pNpS"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

ggsave(
  "/scratch/rjp5nc/UK2022_2024/NA1_Dobtusa/allsites_mito/snpeff/ABCvOtherpNpS_comps_nogene.png",
  p_pos_nonvssyn4,
  width = 11,
  height = 11,
  dpi = 300
)










# classify comparisons into the 3 categories
merged4_class <- merged4 %>%
  mutate(
    a = str_extract(comparison, "^[A-Z]+"),
    b = str_extract(comparison, "[A-Z]+$"),
    group3 = case_when(
      a %in% c("A","B","C") & b %in% c("A","B","C") ~ "Within NA2 (A,B,C)",
      a %in% c("D","E","F") & b %in% c("D","E","F") ~ "Within NA1 (D,E,F)",
      (a %in% c("A","B","C") & b %in% c("D","E","F")) |
        (a %in% c("D","E","F") & b %in% c("A","B","C")) ~ "Between NA2 (ABC) and NA1 (DEF)",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(group3)) %>%
  mutate(group3 = factor(
    group3,
    levels = c("Within NA2 (A,B,C)", "Within NA1 (D,E,F)", "Between NA2 (ABC) and NA1 (DEF)")
  ))


library(patchwork)

 p_within_NA2 <-  ggplot(subset(merged4_class, group3 == "Within NA2 (A,B,C)"), aes(x = comparison, y = pNpS)) +
    geom_point() +
    geom_text(
      aes(label = paste0("N=", numbernonsyn, "  S=", numbersyn)),
      vjust = -0.6,
      size = 3,
      check_overlap = TRUE,
      show.legend = FALSE
    ) +
    scale_x_discrete(expand = expansion(mult = c(0.15, 0.15))) +
    coord_cartesian(ylim = c(0, 0.5)) +
    theme_bw() +
    labs(x = "Comparison", y = "pNpS") +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      strip.text = element_text(face = "bold")
    )  + ggtitle("Within NA2 (A,B,C)")


 p_within_NA1 <-  ggplot(subset(merged4_class, group3 == "Within NA1 (D,E,F)"), aes(x = comparison, y = pNpS)) +
    geom_point() +
    geom_text(
      aes(label = paste0("N=", numbernonsyn, "  S=", numbersyn)),
      vjust = -0.6,
      size = 3,
      check_overlap = TRUE,
      show.legend = FALSE
    ) +
    scale_x_discrete(expand = expansion(mult = c(0.15, 0.15))) +
    coord_cartesian(ylim = c(0, 0.5)) +
    theme_bw() +
    labs(x = "Comparison", y = "pNpS") +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      strip.text = element_text(face = "bold")
    )  + ggtitle("Within NA1 (D,E,F)")


 p_between <-  ggplot(subset(merged4_class, group3 == "Between NA2 (ABC) and NA1 (DEF)"), aes(x = comparison, y = pNpS)) +
    geom_point() +
    geom_text(
      aes(label = paste0("N=", numbernonsyn, "  S=", numbersyn)),
      vjust = -0.6,
      size = 3,
      check_overlap = TRUE,
      show.legend = FALSE
    ) +
    scale_x_discrete(expand = expansion(mult = c(0.08, 0.08))) +
    coord_cartesian(ylim = c(0, 0.5)) +
    theme_bw() +
    labs(x = "Comparison", y = "pNpS") +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      strip.text = element_text(face = "bold")
    ) + ggtitle("Between NA2 (ABC) and NA1 (DEF)")



p_pos_nonvssyn_faceted <- 
  (p_within_NA2 | p_within_NA1) /
  p_between +
  plot_layout(heights = c(1, 1.2)) +
  plot_annotation(tag_levels = "A")




ggsave(
  file.path("/scratch/rjp5nc/UK2022_2024/NA1_Dobtusa/allsites_mito/snpeff/pNpS_comps_faceted.png"),
  p_pos_nonvssyn_faceted,
  width = 11,
  height = 6,
  dpi = 300
)

ggsave(
  file.path("/scratch/rjp5nc/UK2022_2024/NA1_Dobtusa/allsites_mito/snpeff/pNpS_comps_faceted.pdf"),
  p_pos_nonvssyn_faceted,
  width = 11,
  height = 6
)
































suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(readr)
  library(Biostrings)
  library(rtracklayer)
})

# -----------------------
# Inputs you must provide
# -----------------------

REF_FASTA <- "/scratch/rjp5nc/Reference_genomes/mito_reference/usdobtusa_mito.fasta"
CDS_GFF   <- "/scratch/rjp5nc/UK2022_2024/NA1_Dobtusa/allsites_mito/snpeff/genes.gff"   # must contain CDS features with gene IDs matching all_snps$gene


# Genetic code:
# Daphnia mitochondria is typically INVERTEBRATE mitochondrial code (table 5).
make_genetic_code_5 <- function() {
  # Standard code (NCBI table 1)
  code1 <- c(
    TTT="F",TTC="F",TTA="L",TTG="L",
    TCT="S",TCC="S",TCA="S",TCG="S",
    TAT="Y",TAC="Y",TAA="*",TAG="*",
    TGT="C",TGC="C",TGA="*",TGG="W",
    CTT="L",CTC="L",CTA="L",CTG="L",
    CCT="P",CCC="P",CCA="P",CCG="P",
    CAT="H",CAC="H",CAA="Q",CAG="Q",
    CGT="R",CGC="R",CGA="R",CGG="R",
    ATT="I",ATC="I",ATA="I",ATG="M",
    ACT="T",ACC="T",ACA="T",ACG="T",
    AAT="N",AAC="N",AAA="K",AAG="K",
    AGT="S",AGC="S",AGA="R",AGG="R",
    GTT="V",GTC="V",GTA="V",GTG="V",
    GCT="A",GCC="A",GCA="A",GCG="A",
    GAT="D",GAC="D",GAA="E",GAG="E",
    GGT="G",GGC="G",GGA="G",GGG="G"
  )

  # Modify to invertebrate mitochondrial (table 5)
  code5 <- code1
  code5["ATA"] <- "M"  # ATA: I -> M
  code5["TGA"] <- "W"  # TGA: stop -> W
  code5["AGA"] <- "S"  # AGA: R -> S
  code5["AGG"] <- "S"  # AGG: R -> S
  code5
}

GENCODE <- make_genetic_code_5()

# sanity checks (should print M and W)
GENCODE["ATA"]
GENCODE["TGA"]































































































































suppressPackageStartupMessages({
  library(vcfR)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(readr)
  library(ggplot2)
  library(Biostrings)
  library(rtracklayer)
})

# ============================================================
# pN/pS from VCF + mito_types + CDS GFF + reference FASTA
# - Builds syn/nonsyn variant sets from snpEff ANN (biallelic only)
# - Computes synonymous/nonsynonymous site opportunity counts per gene (Nei–Gojobori)
#   using the invertebrate mitochondrial genetic code (NCBI table 5; hard-coded)
# - Computes pN = N/N_sites, pS = S/S_sites, pN/pS = (pN)/(pS)
# - Outputs:
#   (1) merged SNP table: all_snps
#   (2) pN/pS table per gene per comparison/class
# ============================================================

# -----------------------
# Paths (edit as needed)
# -----------------------
VCF_IN   <- "/scratch/rjp5nc/UK2022_2024/NA1_Dobtusa/allsites_mito/snpeff/output.ann.vcf"
MITO_TSV <- "/scratch/rjp5nc/UK2022_2024/NA1_Dobtusa/allsites_mito/mito_types.csv"

REF_FASTA <- "/scratch/rjp5nc/Reference_genomes/mito_reference/usdobtusa_mito.fasta"
CDS_GFF   <- "/scratch/rjp5nc/UK2022_2024/NA1_Dobtusa/allsites_mito/snpeff/genes.gff"

OUT_DIR  <- "/scratch/rjp5nc/UK2022_2024/NA1_Dobtusa/allsites_mito/snpeff"
PREFIX   <- "biallelic.snp_lists"

GROUP1 <- c("A","B","C")  # merged group ABC
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# -----------------------
# Outputs
# -----------------------
OUT_WITHIN_MITO_CSV <- file.path(OUT_DIR, paste0(PREFIX, ".within_mitotypes.polymorphic.csv"))
OUT_PAIR_FIXED_CSV  <- file.path(OUT_DIR, paste0(PREFIX, ".between_mitotypes.fixed_differences.csv"))
OUT_GROUP_FIXED_CSV <- file.path(OUT_DIR, paste0(PREFIX, ".between_groups.ABC_vs_Other.fixed_differences.csv"))

OUT_MERGED_CSV      <- file.path(OUT_DIR, paste0(PREFIX, ".ALL_SNP_LISTS.merged.csv"))
OUT_POS_PNG         <- file.path(OUT_DIR, paste0(PREFIX, ".ALL_SNP_LISTS.position.png"))
OUT_POS_PDF         <- sub("\\.png$", ".pdf", OUT_POS_PNG)

OUT_PNPS_CSV        <- file.path(OUT_DIR, paste0(PREFIX, ".pN_pS_pNpS.by_gene_class_comparison.csv"))
OUT_PNPS_GENE_PNG   <- file.path(OUT_DIR, paste0(PREFIX, ".pNpS.by_gene.png"))
OUT_PNPS_GENE_PDF   <- sub("\\.png$", ".pdf", OUT_PNPS_GENE_PNG)

# ============================================================
# Genetic code: Invertebrate mitochondrial (NCBI table 5)
# ============================================================
make_genetic_code_5 <- function() {
  # Standard code (NCBI table 1)
  code1 <- c(
    TTT="F",TTC="F",TTA="L",TTG="L",
    TCT="S",TCC="S",TCA="S",TCG="S",
    TAT="Y",TAC="Y",TAA="*",TAG="*",
    TGT="C",TGC="C",TGA="*",TGG="W",
    CTT="L",CTC="L",CTA="L",CTG="L",
    CCT="P",CCC="P",CCA="P",CCG="P",
    CAT="H",CAC="H",CAA="Q",CAG="Q",
    CGT="R",CGC="R",CGA="R",CGG="R",
    ATT="I",ATC="I",ATA="I",ATG="M",
    ACT="T",ACC="T",ACA="T",ACG="T",
    AAT="N",AAC="N",AAA="K",AAG="K",
    AGT="S",AGC="S",AGA="R",AGG="R",
    GTT="V",GTC="V",GTA="V",GTG="V",
    GCT="A",GCC="A",GCA="A",GCG="A",
    GAT="D",GAC="D",GAA="E",GAG="E",
    GGT="G",GGC="G",GGA="G",GGG="G"
  )
  # Table 5 modifications
  code5 <- code1
  code5["ATA"] <- "M"
  code5["TGA"] <- "W"
  code5["AGA"] <- "S"
  code5["AGG"] <- "S"
  code5
}
GENCODE <- make_genetic_code_5()

aa_of <- function(codon, gencode) {
  codon <- toupper(codon)
  if (nchar(codon) != 3 || grepl("N", codon)) return(NA_character_)
  unname(gencode[[codon]])
}

# Nei–Gojobori-style site counting for a CDS sequence:
# For each codon, evaluate all 9 single-nucleotide changes.
# Syn sites += (# synonymous changes)/3 ; Nonsyn sites += (# nonsyn changes)/3
count_sites_cds <- function(cds_seq, genetic_code) {
  # accept DNAString OR character
  s <- if (is.character(cds_seq)) cds_seq else as.character(cds_seq)
  s <- toupper(s)

  n <- nchar(s)
  if (n %% 3 != 0) stop("CDS length not multiple of 3")

  codons <- substring(s, seq(1, n, 3), seq(3, n, 3))
  bases <- c("A","C","G","T")

  S_sites <- 0
  N_sites <- 0

  for (codon in codons) {
    if (nchar(codon) != 3) next
    if (grepl("[^ACGT]", codon)) next

    aa0 <- genetic_code[[codon]]
    if (is.null(aa0) || aa0 == "*") next

    syn <- 0
    non <- 0

    for (pos in 1:3) {
      orig <- substr(codon, pos, pos)
      for (b in bases) {
        if (b == orig) next
        mut <- codon
        substr(mut, pos, pos) <- b
        aa1 <- genetic_code[[mut]]
        if (is.null(aa1) || aa1 == "*") next
        if (aa1 == aa0) syn <- syn + 1 else non <- non + 1
      }
    }

    S_sites <- S_sites + syn / 3
    N_sites <- N_sites + non / 3
  }

  tibble(S_sites = S_sites, N_sites = N_sites)
}

# ============================================================
# (1) Load mitotype map
# ============================================================
mito_df_raw <- suppressMessages(read_delim(
  MITO_TSV,
  delim = ifelse(grepl("\\.csv$", MITO_TSV, ignore.case = TRUE), ",", "\t"),
  show_col_types = FALSE
))

if (!all(c("sample","mitotype") %in% names(mito_df_raw))) {
  if (ncol(mito_df_raw) < 2) stop("MITO_TSV must have >= 2 columns.")
  mito_df_raw <- mito_df_raw[, 1:2]
  names(mito_df_raw) <- c("sample","mitotype")
}

mito_df <- mito_df_raw %>%
  transmute(sample = as.character(sample),
            mitotype = as.character(mitotype)) %>%
  filter(!is.na(sample), !is.na(mitotype)) %>%
  distinct() %>%
  mutate(group = ifelse(mitotype %in% GROUP1, "ABC", "Other"))

# ============================================================
# (2) Read VCF, subset biallelic, subset samples
# ============================================================
vcf     <- read.vcfR(VCF_IN, verbose = FALSE)
gt_all  <- extract.gt(vcf, element = "GT")   # variants x samples
fix_all <- as.data.frame(vcf@fix, stringsAsFactors = FALSE)

bial_mask <- !is.na(fix_all$ALT) & !str_detect(fix_all$ALT, ",")
fix_bi <- fix_all[bial_mask, , drop = FALSE]
gt_bi  <- gt_all[bial_mask, , drop = FALSE]
info_bi <- getINFO(vcf)[bial_mask]

keep_samples <- intersect(colnames(gt_bi), mito_df$sample)
if (length(keep_samples) < 2) stop("Too few VCF samples match mitotype map.")
gt_bi <- gt_bi[, keep_samples, drop = FALSE]
mito_df <- mito_df %>% filter(sample %in% keep_samples)

# ============================================================
# (3) Parse ANN -> gene + effect (syn/nonsyn)
# NOTE: this keeps only synonymous and missense (nonsyn) records.
#       If you want to include stop gained/lost etc, you must decide how to classify them.
# ============================================================
parse_ann <- function(info) {
  if (is.na(info) || !str_detect(info, "ANN=")) return(c(NA_character_, NA_character_))
  ann <- str_replace(info, "^.*ANN=", "")
  ann <- str_split(ann, ";", n = 2, simplify = TRUE)[1]
  entries <- str_split(ann, ",")[[1]]

  gene_syn <- NA_character_
  gene_nonsyn <- NA_character_

  for (e in entries) {
    f <- str_split(e, "\\|", simplify = TRUE)
    if (ncol(f) < 5) next
    eff  <- f[1,2]
    gene <- f[1,4]
    if (is.na(gene) || gene == "") next

    if (str_detect(eff, "missense_variant")) gene_nonsyn <- gene
    if (str_detect(eff, "synonymous_variant") && is.na(gene_syn)) gene_syn <- gene
  }

  if (!is.na(gene_nonsyn)) return(c(gene_nonsyn, "nonsyn"))
  if (!is.na(gene_syn))    return(c(gene_syn, "syn"))
  c(NA_character_, NA_character_)
}

anno_mat <- t(vapply(info_bi, parse_ann, FUN.VALUE = character(2)))
fix_bi$gene   <- anno_mat[,1]
fix_bi$effect <- anno_mat[,2]

keep_eff <- !is.na(fix_bi$gene) & fix_bi$effect %in% c("syn","nonsyn")
fix2 <- fix_bi[keep_eff, , drop = FALSE]
gt2  <- gt_bi[keep_eff, , drop = FALSE]

if (nrow(fix2) == 0) stop("No syn/nonsyn biallelic records after ANN parsing.")

# ============================================================
# (4) GT -> allele index (STRICT)
# - Haploid calls like "0" or "1" supported
# - Diploid calls: require homozygous; heterozygotes become NA
# ============================================================
gt_to_allele_strict <- function(x) {
  if (is.na(x) || x %in% c(".", "./.", ".|.")) return(NA_integer_)
  parts <- str_split(x, "[/|]", simplify = TRUE)
  a1 <- parts[1]
  a2 <- if (ncol(parts) >= 2) parts[2] else NA_character_
  if (is.na(a1) || a1 == "") return(NA_integer_)

  # haploid (single allele)
  if (is.na(a2) || a2 == "") return(suppressWarnings(as.integer(a1)))

  # diploid-like: require homozygous
  if (a1 != a2) return(NA_integer_)
  suppressWarnings(as.integer(a1))
}

allele_mat <- apply(gt2, c(1,2), gt_to_allele_strict)

# ============================================================
# (5) Variant annotation table
# ============================================================
var_tbl <- tibble(
  variant_index = seq_len(nrow(fix2)),
  CHROM = fix2$CHROM,
  POS   = as.integer(fix2$POS),
  REF   = fix2$REF,
  ALT   = fix2$ALT,
  variant_id = paste(fix2$CHROM, fix2$POS, fix2$REF, fix2$ALT, sep=":"),
  gene  = fix2$gene,
  effect = fix2$effect
)

# ============================================================
# Helpers: fixed allele and polymorphic flag
# ============================================================
fixed_allele_vec <- function(mat, samples) {
  if (length(samples) < 1) return(rep(NA_integer_, nrow(mat)))
  sub <- mat[, samples, drop = FALSE]
  apply(sub, 1, function(v) {
    vv <- v[!is.na(v)]
    if (length(vv) == 0) return(NA_integer_)
    u <- unique(vv)
    if (length(u) == 1) u[1] else NA_integer_
  })
}

is_poly_vec <- function(mat, samples) {
  if (length(samples) < 2) return(rep(FALSE, nrow(mat)))
  sub <- mat[, samples, drop = FALSE]
  apply(sub, 1, function(v) {
    vv <- v[!is.na(v)]
    length(unique(vv)) > 1
  })
}

# ============================================================
# (7A) Polymorphic within each mitotype
# ============================================================
mito_levels <- sort(unique(mito_df$mitotype))
mito_to_samples <- split(mito_df$sample, mito_df$mitotype)

within_list <- lapply(mito_levels, function(m) {
  s <- mito_to_samples[[m]]
  if (length(s) < 2) return(NULL)
  idx <- which(is_poly_vec(allele_mat, s))
  if (length(idx) == 0) return(NULL)

  var_tbl[idx, ] %>%
    mutate(mitotype = m) %>%
    select(mitotype, variant_id, CHROM, POS, REF, ALT, gene, effect)
})
within_mito_snps <- bind_rows(within_list)
write_csv(within_mito_snps, OUT_WITHIN_MITO_CSV)

# ============================================================
# (8B) Fixed differences between each mitotype pair
# ============================================================
fixed_by_mito <- matrix(NA_integer_, nrow = nrow(allele_mat), ncol = length(mito_levels),
                        dimnames = list(NULL, mito_levels))
for (m in mito_levels) {
  fixed_by_mito[, m] <- fixed_allele_vec(allele_mat, mito_to_samples[[m]])
}

pair_mat <- t(combn(mito_levels, 2))
pair_df <- tibble(mitoA = pair_mat[,1], mitoB = pair_mat[,2]) %>%
  mutate(pair = paste0(mitoA, " vs ", mitoB))

pair_rows <- vector("list", nrow(pair_df))
for (k in seq_len(nrow(pair_df))) {
  a <- pair_df$mitoA[k]; b <- pair_df$mitoB[k]
  fa <- fixed_by_mito[, a]
  fb <- fixed_by_mito[, b]
  idx <- which(!is.na(fa) & !is.na(fb) & fa != fb)
  if (length(idx) == 0) next

  pair_rows[[k]] <- var_tbl[idx, ] %>%
    mutate(
      mitoA = a, mitoB = b,
      pair = pair_df$pair[k],
      alleleA = fa[idx],
      alleleB = fb[idx]
    ) %>%
    select(pair, mitoA, mitoB, variant_id, CHROM, POS, REF, ALT, gene, effect, alleleA, alleleB)
}
pair_fixed_snps <- bind_rows(pair_rows)
write_csv(pair_fixed_snps, OUT_PAIR_FIXED_CSV)

# ============================================================
# (9C) Fixed differences between groups ABC vs Other
# ============================================================
group_levels <- c("ABC","Other")
group_to_samples <- split(mito_df$sample, mito_df$group)[group_levels]

fa_g <- fixed_allele_vec(allele_mat, group_to_samples[["ABC"]])
fb_g <- fixed_allele_vec(allele_mat, group_to_samples[["Other"]])
idx_g <- which(!is.na(fa_g) & !is.na(fb_g) & fa_g != fb_g)

group_fixed_snps <- var_tbl[idx_g, ] %>%
  mutate(
    groupA = "ABC",
    groupB = "Other",
    comparison = "ABC vs Other",
    alleleA = fa_g[idx_g],
    alleleB = fb_g[idx_g]
  ) %>%
  select(comparison, groupA, groupB, variant_id, CHROM, POS, REF, ALT, gene, effect, alleleA, alleleB)
write_csv(group_fixed_snps, OUT_GROUP_FIXED_CSV)

message("Wrote SNP list CSVs:\n",
        OUT_WITHIN_MITO_CSV, "\n",
        OUT_PAIR_FIXED_CSV, "\n",
        OUT_GROUP_FIXED_CSV)

# ============================================================
# Build merged all_snps table (like your earlier merged output)
# ============================================================
var_meta <- var_tbl %>%
  select(variant_index, CHROM, POS, REF, ALT, gene, effect)

# (1) Within mitotype polymorphic
df_within_mito <- lapply(mito_levels, function(m) {
  s <- mito_to_samples[[m]]
  if (length(s) < 2) return(NULL)
  idx <- which(is_poly_vec(allele_mat, s))
  if (length(idx) == 0) return(NULL)
  tibble(variant_index = idx,
         class = "within_mitotype_polymorphic",
         comparison = m)
}) %>%
  bind_rows() %>%
  left_join(var_meta, by = "variant_index")

# (2) Pairwise fixed
pair_hits <- vector("list", nrow(pair_df))
for (k in seq_len(nrow(pair_df))) {
  a <- pair_df$mitoA[k]; b <- pair_df$mitoB[k]
  fa <- fixed_by_mito[, a]
  fb <- fixed_by_mito[, b]
  idx <- which(!is.na(fa) & !is.na(fb) & fa != fb)
  if (length(idx) == 0) next
  pair_hits[[k]] <- tibble(variant_index = idx,
                           class = "between_mitotypes_fixed",
                           comparison = pair_df$pair[k])
}
df_between_pairs <- bind_rows(pair_hits) %>%
  left_join(var_meta, by = "variant_index")

# (3) Group fixed
df_between_groups <- tibble(
  variant_index = idx_g,
  class = "between_groups_fixed",
  comparison = "ABC vs Other"
) %>%
  left_join(var_meta, by = "variant_index")

all_snps <- bind_rows(df_within_mito, df_between_pairs, df_between_groups) %>%
  filter(!is.na(gene), effect %in% c("syn","nonsyn")) %>%
  mutate(
    effect = recode(effect, syn = "Synonymous", nonsyn = "Nonsynonymous"),
    class  = factor(class, levels = c("within_mitotype_polymorphic",
                                     "between_mitotypes_fixed",
                                     "between_groups_fixed"))
  ) %>%
  arrange(CHROM, POS, gene, class, comparison)

write_csv(all_snps, OUT_MERGED_CSV)
message("Wrote merged SNP table: ", OUT_MERGED_CSV)

# ============================================================
# Plot SNP positions
# ============================================================
p_pos <- ggplot(all_snps, aes(x = POS, y = class, color = effect)) +
  geom_point(alpha = 0.65, size = 1.4, position = position_jitter(height = 0.12, width = 0)) +
  facet_wrap(~ gene, scales = "free_x", ncol = 2) +
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    strip.text = element_text(size = 9)
  ) +
  labs(
    x = "Genomic position (POS)",
    y = "SNP class",
    color = "Effect",
    title = "Synonymous vs nonsynonymous SNPs by position",
    subtitle = "Merged table: within-mitotype polymorphism, pairwise fixed differences, and ABC vs Other fixed differences (biallelic)"
  )

ggsave(OUT_POS_PNG, p_pos, width = 20, height = 15, dpi = 300)
ggsave(OUT_POS_PDF, p_pos, width = 20, height = 15, device = cairo_pdf)
message("Wrote position plot:\n", OUT_POS_PNG, "\n", OUT_POS_PDF)

# ============================================================
# Compute N_sites and S_sites per gene from CDS + reference FASTA
# ============================================================

# Read reference (expects CHROM names matching CDS_GFF seqnames)
genome <- readDNAStringSet(REF_FASTA)
names(genome) <- as.character(names(genome))

# ============================================================
# REPLACEMENT for the rtracklayer GFF import + pN/pS block
# (no rtracklayer; base-R GFF3 parser; avoids count(name=...) )
# ============================================================

# ---- read reference FASTA (expects contig names match GFF seqid) ----
genome <- Biostrings::readDNAStringSet(REF_FASTA)
names(genome) <- as.character(names(genome))







# ============================================================
# pN/pS from SnpEff transcript IDs + FASTA (no GFF/rtracklayer)
# ============================================================

suppressPackageStartupMessages({
  library(Biostrings)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(readr)
})

# Patch table 5 differences for invertebrate mitochondria:
# Invertebrate mito: ATA=M, TGA=W, AGA=Ser, AGG=Ser
# ============================================================
# pN/pS from SnpEff transcript IDs + FASTA (no GFF/rtracklayer)
# Replace from: "Load reference FASTA" onward
# ============================================================

# ---- genetic code (invertebrate mito = NCBI table 5) ----
GENCODE <- Biostrings::GENETIC_CODE
GENCODE["ATA"] <- "M"
GENCODE["TGA"] <- "W"
GENCODE["AGA"] <- "S"
GENCODE["AGG"] <- "S"

# ---- robust site counter (expects character OR DNAString) ----
count_sites_cds <- function(cds_seq, genetic_code) {
  s <- if (is.character(cds_seq)) cds_seq else as.character(cds_seq)
  s <- toupper(s)

  n <- nchar(s)
  if (n %% 3 != 0) stop("CDS length not multiple of 3")

  codons <- substring(s, seq(1, n, 3), seq(3, n, 3))
  bases <- c("A","C","G","T")

  S_sites <- 0
  N_sites <- 0

  for (codon in codons) {
    if (nchar(codon) != 3) next
    if (grepl("[^ACGT]", codon)) next

    aa0 <- genetic_code[[codon]]
    if (is.null(aa0) || aa0 == "*") next

    syn <- 0
    non <- 0

    for (pos in 1:3) {
      orig <- substr(codon, pos, pos)
      for (b in bases) {
        if (b == orig) next
        mut <- codon
        substr(mut, pos, pos) <- b
        aa1 <- genetic_code[[mut]]
        if (is.null(aa1) || aa1 == "*") next
        if (aa1 == aa0) syn <- syn + 1 else non <- non + 1
      }
    }

    S_sites <- S_sites + syn / 3
    N_sites <- N_sites + non / 3
  }

  tibble(S_sites = S_sites, N_sites = N_sites)
}

# ---- parse coords from SnpEff transcript IDs ----
# expects gene like cds_transcript_nad2_198_914
gene_coords <- all_snps %>%
  distinct(gene) %>%
  mutate(gene = as.character(gene)) %>%
  mutate(
    gene_name = stringr::str_match(gene, "^cds_transcript_(.+)_([0-9]+)_([0-9]+)$")[,2],
    start     = as.integer(stringr::str_match(gene, "^cds_transcript_(.+)_([0-9]+)_([0-9]+)$")[,3]),
    end       = as.integer(stringr::str_match(gene, "^cds_transcript_(.+)_([0-9]+)_([0-9]+)$")[,4])
  ) %>%
  select(gene, gene_name, start, end)

if (any(is.na(gene_coords$start))) {
  stop(
    "Some gene IDs did not match cds_transcript_<name>_<start>_<end>. Examples:\n",
    paste(head(gene_coords$gene[is.na(gene_coords$start)], 10), collapse = "\n")
  )
}

# ---- Load reference FASTA (use first contig) ----
genome <- Biostrings::readDNAStringSet(REF_FASTA)
if (length(genome) != 1) {
  message("REF_FASTA has ", length(genome), " contigs. Using the first contig by default: ", names(genome)[1])
}
ref_seq <- genome[[1]]

# ---- strand: default "+" for all genes (override later if you find strand info) ----
gene_coords$strand <- "+"

# ---- compute S_sites and N_sites per gene WITHOUT list-columns ----
cds_len <- gene_coords$end - gene_coords$start + 1L
bad_len <- which(cds_len %% 3 != 0)
if (length(bad_len) > 0) {
  warning(
    "Dropping genes with CDS length not multiple of 3 (check coords/strand):\n",
    paste(gene_coords$gene[bad_len], collapse = ", ")
  )
  gene_coords <- gene_coords[-bad_len, , drop = FALSE]
}

get_cds_char <- function(start, end, strand = "+") {
  s <- Biostrings::subseq(ref_seq, start = start, end = end)
  if (strand == "-") s <- Biostrings::reverseComplement(s)
  as.character(s)  # <- IMPORTANT: return plain character
}

sites_list <- mapply(
  FUN = function(st, en, str) {
    cds_chr <- get_cds_char(st, en, str)
    count_sites_cds(cds_chr, GENCODE)
  },
  st  = gene_coords$start,
  en  = gene_coords$end,
  str = gene_coords$strand,
  SIMPLIFY = FALSE
)

site_tbl <- dplyr::bind_cols(
  gene_coords %>% select(gene),
  dplyr::bind_rows(sites_list)
)

# ---- Count observed N and S from all_snps ----
counts_NS <- all_snps %>%
  mutate(effect2 = case_when(
    effect == "Synonymous"    ~ "S",
    effect == "Nonsynonymous" ~ "N",
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(effect2)) %>%
  group_by(gene, class, comparison, effect2) %>%
  summarise(count = dplyr::n(), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = effect2, values_from = count, values_fill = 0) %>%
  mutate(
    N = if (!("N" %in% names(.))) 0L else N,
    S = if (!("S" %in% names(.))) 0L else S
  )

# ---- Compute pN, pS, pN/pS ----
pnps_tbl <- counts_NS %>%
  left_join(site_tbl, by = "gene") %>%
  mutate(
    pN   = ifelse(!is.na(N_sites) & N_sites > 0, N / N_sites, NA_real_),
    pS   = ifelse(!is.na(S_sites) & S_sites > 0, S / S_sites, NA_real_),
    pNpS = ifelse(!is.na(pN) & !is.na(pS) & pS > 0, pN / pS, NA_real_)
  ) %>%
  arrange(class, comparison, gene)

readr::write_csv(pnps_tbl, OUT_PNPS_CSV)
message("Wrote pN/pS table: ", OUT_PNPS_CSV)



library(dplyr)
library(ggplot2)
library(stringr)

pnps_plot_df <- pnps_tbl %>%
  mutate(
    gene_plot = str_replace(gene, "^cds_transcript_", ""),
    gene_plot = str_replace(gene_plot, "_[0-9]+_[0-9]+$", ""), # drop coords
    # keep ordering stable within each facet based on pNpS
    gene_plot = forcats::fct_reorder(gene_plot, pNpS, .fun = median, .na_rm = TRUE)
  )

p_pnps_gene <- ggplot(pnps_plot_df, aes(x = gene_plot, y = pNpS)) +
  geom_point(alpha = 0.8) +
  facet_grid(class ~ comparison, scales = "free_x", space = "free_x") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text.x = element_text(size = 8),
    strip.text.y = element_text(size = 9)
  ) +
  labs(
    x = "Gene",
    y = "pN/pS",
    title = "pN/pS per gene",
    subtitle = "Computed as (N/N_sites)/(S/S_sites)"
  )

ggsave(OUT_PNPS_GENE_PNG, p_pnps_gene, width = 18, height = 10, dpi = 300)
ggsave(OUT_PNPS_GENE_PDF, p_pnps_gene, width = 18, height = 10)




pnps_plot_df <- pnps_tbl %>%
  mutate(
    gene_plot = str_replace(gene, "^cds_transcript_", ""),
    gene_plot = str_replace(gene_plot, "_[0-9]+_[0-9]+$", ""),  # drop coords
    # classify comparison into NA1/NA2 groups (expects comparison like "A vs B" or "A")
    a = str_extract(comparison, "^[A-Z]+"),
    b = str_extract(comparison, "[A-Z]+$"),
    group3 = case_when(
      # within single mitotype (your within-mitotype rows often have comparison == "A", "B", etc.)
      !str_detect(comparison, "vs") & a %in% c("A","B","C") ~ "Within NA2 (ABC)",
      !str_detect(comparison, "vs") & a %in% c("D","E","F") ~ "Within NA1 (DEF)",

      # pairwise
      a %in% c("A","B","C") & b %in% c("A","B","C") ~ "Within NA2 (ABC)",
      a %in% c("D","E","F") & b %in% c("D","E","F") ~ "Within NA1 (DEF)",
      (a %in% c("A","B","C") & b %in% c("D","E","F")) |
        (a %in% c("D","E","F") & b %in% c("A","B","C")) ~ "Between NA2 (ABC) and NA1 (DEF)",
      TRUE ~ NA_character_
    ),
    group3 = factor(group3, levels = c("Within NA2 (ABC)", "Within NA1 (DEF)", "Between NA2 (ABC) and NA1 (DEF)")),
    comparison = as.factor(comparison)
  ) %>%
  filter(!is.na(group3))

p <- ggplot(pnps_plot_df, aes(x = comparison, y = pNpS, color = comparison, shape = group3)) +
  geom_point(alpha = 0.9, size = 2, position = position_jitter(width = 0.12, height = 0)) +
  facet_wrap(~ gene_plot, scales = "free_x", ncol = 2) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text = element_text(size = 9),
    legend.position = "right"
  ) +
  labs(
    x = "Mitotype comparison",
    y = "pN/pS",
    color = "Mitotype comparison",
    shape = "NA group",
    title = "pN/pS by gene",
    subtitle = "Color = mitotype comparison; shape = within/between NA1/NA2"
  )

ggsave(file.path(OUT_DIR, paste0(PREFIX, ".pNpS.facetByGene.colorByComparison.shapeByGroup.png")),
       p, width = 14, height = 10, dpi = 300)
ggsave(file.path(OUT_DIR, paste0(PREFIX, ".pNpS.facetByGene.colorByComparison.shapeByGroup.pdf")),
       p, width = 14, height = 10)




library(dplyr)
library(stringr)
library(ggplot2)
pnps_plot_df <- pnps_tbl %>%
  mutate(
    gene_plot = str_replace(gene, "^cds_transcript_", ""),
    gene_plot = str_replace(gene_plot, "_[0-9]+_[0-9]+$", ""),

    a = str_extract(comparison, "^[A-Z]+"),
    b = str_extract(comparison, "[A-Z]+$"),

    group3 = case_when(
      !str_detect(comparison, "vs") & a %in% c("A","B","C") ~ "Within NA2 (ABC)",
      !str_detect(comparison, "vs") & a %in% c("D","E","F") ~ "Within NA1 (DEF)",
      a %in% c("A","B","C") & b %in% c("A","B","C") ~ "Within NA2 (ABC)",
      a %in% c("D","E","F") & b %in% c("D","E","F") ~ "Within NA1 (DEF)",
      (a %in% c("A","B","C") & b %in% c("D","E","F")) |
        (a %in% c("D","E","F") & b %in% c("A","B","C")) ~ "Between NA2 and NA1",
      TRUE ~ NA_character_
    ),
    group3 = factor(group3,
                    levels = c("Within NA2 (ABC)",
                               "Within NA1 (DEF)",
                               "Between NA2 and NA1")),
    comparison = as.factor(comparison)
  ) %>%
  filter(!is.na(group3))

p_pN_pS <- ggplot(pnps_plot_df,
                  aes(x = pN, y = pS,
                      shape = group3)) +
  geom_point(size = 2, alpha = 0.9) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  facet_wrap(~ gene_plot, nrow = 2, ncol = 7) +
  theme_bw() +
  labs(
    x = "pN (N / N_sites)",
    y = "pS (S / S_sites)",
    color = "Mitotype comparison",
    shape = "NA group",
    title = "pN vs pS by gene"
  ) +
  coord_cartesian(xlim = c(0, 0.09), ylim = c(0, 0.6))+
  theme(  axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))

ggsave(file.path(OUT_DIR, paste0(PREFIX, ".pN_vs_pS.by_gene.png")),
       p_pN_pS, width = 14, height = 4, dpi = 300)

ggsave(file.path(OUT_DIR, paste0(PREFIX, ".pN_vs_pS.by_gene.pdf")),
       p_pN_pS, width = 14, height = 4)

subset(pnps_plot_df, is.na(pNpS))

# > subset(pnps_plot_df, is.na(pNpS))
# # A tibble: 7 × 14
#   gene          class comparison     N     S S_sites N_sites      pN    pS  pNpS
#   <chr>         <fct> <fct>      <int> <int>   <dbl>   <dbl>   <dbl> <dbl> <dbl>
# 1 cds_transcri… with… C              1     0   170.     526. 0.00190     0    NA
# 2 cds_transcri… with… C              1     0   116.     350. 0.00285     0    NA
# 3 cds_transcri… with… E              4     0   152.     521. 0.00767     0    NA
# 4 cds_transcri… with… F              1     0   152.     521. 0.00192     0    NA
# 5 cds_transcri… betw… A vs B         1     0    32.3    116  0.00862     0    NA
# 6 cds_transcri… betw… A vs C         2     0    32.3    116  0.0172      0    NA
# 7 cds_transcri… betw… B vs C         1     0    32.3    116  0.00862     0    NA
# # ℹ 4 more variables: gene_plot <chr>, a <chr>, b <chr>, group3 <fct>
# > subset(pnps_plot_df, is.na(pNpS))$gene
# [1] "cds_transcript_nad2_198_914"    "cds_transcript_nad6_9769_10254"
# [3] "cds_transcript_cox2_3008_3706"  "cds_transcript_cox2_3008_3706"
# [5] "cds_transcript_atp8_3835_3990"  "cds_transcript_atp8_3835_3990"
# [7] "cds_transcript_atp8_3835_3990"
# >


library(dplyr)
library(stringr)
library(ggplot2)
library(patchwork)

# ---- classify each row into within NA2, within NA1, or between ----
pnps_box_df <- pnps_tbl %>%
  mutate(
    # pull A/B/C/D/E/F from comparison strings like "A" or "A vs D"
    a = str_extract(comparison, "^[A-Z]+"),
    b = str_extract(comparison, "[A-Z]+$"),

    group3 = case_when(
      # within (single mitotype, eg "A")
      !str_detect(comparison, "vs") & a %in% c("A","B","C") ~ "Within NA2 (ABC)",
      !str_detect(comparison, "vs") & a %in% c("D","E","F") ~ "Within NA1 (DEF)",

      # within (pairwise, eg "A vs B")
      a %in% c("A","B","C") & b %in% c("A","B","C") ~ "Within NA2 (ABC)",
      a %in% c("D","E","F") & b %in% c("D","E","F") ~ "Within NA1 (DEF)",

      # between (eg "A vs D")
      (a %in% c("A","B","C") & b %in% c("D","E","F")) |
        (a %in% c("D","E","F") & b %in% c("A","B","C")) ~ "Between NA2 and NA1",
      TRUE ~ NA_character_
    ),
    group3 = factor(
      group3,
      levels = c("Within NA2 (ABC)", "Within NA1 (DEF)", "Between NA2 and NA1")
    ),
    comparison = as.factor(comparison),
    between_combined = "NA2 vs NA1"
  ) %>%
  filter(!is.na(group3), is.finite(pNpS))

# ---- plot 1: within NA2, boxplot per comparison ----
p_within_NA2_box <- ggplot(
  subset(pnps_box_df, group3 == "Within NA2 (ABC)"),
  aes(x = comparison, y = pNpS)
) +
  geom_boxplot(outlier.shape = NA) +
  theme_bw() +
  labs(x = NULL, y = "pN/pS", title = "Within NA2 (A,B,C)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) + ylim(0,0.5)

# ---- plot 2: within NA1, boxplot per comparison ----
p_within_NA1_box <- ggplot(
  subset(pnps_box_df, group3 == "Within NA1 (DEF)"),
  aes(x = comparison, y = pNpS)
) +
  geom_boxplot(outlier.shape = NA) +
  theme_bw() +
  labs(x = NULL, y = "pN/pS", title = "Within NA1 (D,E,F)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) + ylim(0,0.5)

# ---- plot 3: between NA2 and NA1, combined into ONE box ----
p_between_box <- ggplot(
  subset(pnps_box_df, group3 == "Between NA2 and NA1"),
  aes(x = between_combined, y = pNpS)
) +
  geom_boxplot(outlier.shape = NA) +
  theme_bw() +
  labs(x = NULL, y = "pN/pS", title = "Between NA2 and NA1") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) + ylim(0,0.5)

# ---- combine: widths 3,3,1 ----
p_pnps_3panel <- (p_within_NA2_box | p_within_NA1_box | p_between_box) +
  plot_layout(widths = c(3, 3, 1))

# ---- save ----
ggsave(
  file.path(OUT_DIR, paste0(PREFIX, ".pNpS.boxplots.within_within_between.png")),
  p_pnps_3panel,
  width = 14, height = 5, dpi = 300
)
ggsave(
  file.path(OUT_DIR, paste0(PREFIX, ".pNpS.boxplots.within_within_between.pdf")),
  p_pnps_3panel,
  width = 14, height = 5
)