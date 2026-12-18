# Clear environment
rm(list = ls())
# Required packages
library(tidyverse)
library(vroom)
library(ggpubr)
library(ggrepel)
library(tidygraph)
library(ggraph)
# if (require(showtext)) {
#   showtext_auto()
#   if (interactive())
#     showtext_opts(dpi = 100)
#   else
#     showtext_opts(dpi = 300)
# }

# Input
# Only take command line input if not running interactively
if (interactive()) {
  wd <- "/project2/noujdine_61/kdeweese/giant_kelp/giant_kelp_sterility"
  setwd(wd)
  # High impact variants (subset of annotated VCF)
  sub_vcf_file <-
    "high_eff_subset_raw_haploid_559_indv_on_CI_03_genome_final.ann.vcf.gz"
  # Output directory
  outdir <- "m-pyrifera-sporeless/"
} else {
  line_args <- commandArgs(trailingOnly = T)
  sub_vcf_file <- line_args[1]
  outdir <- line_args[2]
}
# Sample ID index
sample_idx_file <- "sample_idx.tsv"
# Meiosis-associated protein annotations
all_meiotic_prot_ids_file <- "all_meiotic_protein_IDs.txt"
all_meiotic_prot_annot_file <- "all_meiotic_proteins.tab"

# Output
# Parsed VCF table filenames
sub_vcf_base <-
  tools::file_path_sans_ext(basename(sub_vcf_file), compression = T)
split_sub_vcf_file <- paste0(sub_vcf_base, ".split.tsv.gz")
split_sub_col_types_file <- paste0(sub_vcf_base, ".split.col_types.tsv")
prot_split_sub_vcf_file <- paste0(sub_vcf_base, ".prot.split.tsv.gz")
prot_split_sub_col_types_file <- paste0(
  sub_vcf_base, ".prot.split.col_types.tsv"
)
# Ranked crosses
cross_table_file <- "cross_table.tsv"
cross_list_file <- "cross_list.tsv"

# Load shared functions and objects
source("m-pyrifera-sporeless/vcf_parsing_functions.R")

# Data analysis
# Read sample ID index
if (file.exists(sample_idx_file)) {
  sample_idx <- read_tsv(sample_idx_file)
}
n_indivs <- dim(sample_idx)[1]

# Read table of meiosis-associated protein annotations
if (file.exists(all_meiotic_prot_annot_file)) {
  all_meiotic_prot_annot <- read_tsv(all_meiotic_prot_annot_file)
}

# Parse subset of full annotated VCF (including genotypes)
if (!file.exists(split_sub_vcf_file)) {
  # Verify subset VCF exists
  if (!file.exists(sub_vcf_file)) {
    stop(paste("Subset", sub_vcf_file, "with subset_high_eff.sh before running."))
  }
  # # Ensure bgzip is accessible
  # if (system("bgzip --version") != 0) {
  #   stop("bgzip is not available in this environment.")
  # }
  # # Use pipe("bgzip ...") to decompress bgzipped VCF
  # sub_vcf_raw <-
  #   vroom(pipe(paste(
  #     "bgzip -@ $SLURM_CPUS_PER_TASK -d -c", sub_vcf_file
  #   )), delim = "\t", comment = "##")
  sub_vcf_raw <- vroom(sub_vcf_file, delim = "\t", comment = "##")
  sub_vcf <- sub_vcf_raw %>%
    # Remove remaining "#" in colnames
    rename_with(~ gsub("#", "", .)) %>%
    # Mark original row IDs
    mutate(ROW_ID = row_number(), .before = "CHROM") %>%
    # Drop irrelevant cols
    select(-c(ID, FILTER, FORMAT))
  print(paste("Colnames:", paste(colnames(sub_vcf), collapse = " ")))
  # Separate INFO col into columns named by regular expression (e.g., AC=##)
  sub_vcf <- sub_vcf %>%
    mutate(INFO = str_split(INFO, ";") %>%
             map(~ {
               key_vals <- str_split_fixed(.x, "=", 2)
               set_names(key_vals[, 2], key_vals[, 1])
             })) %>%
    unnest_wider(INFO, names_repair = "unique")
  print(
    paste("Colnames (INFO parsed):", paste(colnames(sub_vcf), collapse = " "))
  )
  # Strip special characters
  sub_vcf <- sub_vcf %>%
    # Remove parentheses from LOF and NMD cols
    mutate(across(c(LOF, NMD), ~ gsub("\\(|\\)", "", .))) %>%
    # Keep only protein ID numbers from "jgi.p|Macpyr2|####" for downstream
    mutate(
      ANN = gsub("jgi\\.p\\|Macpyr2\\|", "", ANN),
      LOF = gsub("jgi\\.p_Macpyr2_", "", LOF),
      NMD = gsub("jgi\\.p_Macpyr2_", "", NMD)
    )
  # Second reformat: Decompose VCF
  sub_vcf <- sub_vcf %>%
    # Separate into rows when multiple ALT per variant
    separate_longer_delim(
      cols = all_of(contains_commas(.)),
      delim = ","
    ) %>%
    # Mark index of each allele split by ","
    group_by(ROW_ID) %>%
    mutate(ALT_IDX = row_number(), .after = ALT) %>%
    ungroup()
  # Third reformat: Split ANN col
  split_sub_vcf <- sub_vcf %>%
    # Separate into rows when multiple ANN per variant
    separate_longer_delim(ANN, delim = ",") %>%
    # Split ANN into named columns
    separate_wider_delim(ANN, delim = "|", names = ann_names) %>%
    # Keep only matching ANN annotations
    filter(ALT == Allele)
  # Fourth reformat: Split LOF & NMD cols
  lof_df <- sub_vcf %>%
    filter(!is.na(LOF)) %>%
    select(CHROM, POS, ALT, LOF) %>%
    # Separate into additional rows when multiple per variant
    separate_longer_delim(LOF, delim = ",") %>%
    # Split LOF into named columns
    separate_wider_delim(LOF, delim = "|", names = lof_names)
  nmd_df <- sub_vcf %>%
    filter(!is.na(NMD)) %>%
    select(CHROM, POS, ALT, NMD) %>%
    # Separate into additional rows when multiple per variant
    separate_longer_delim(NMD, delim = ",") %>%
    # Split NMD into named columns
    separate_wider_delim(NMD, delim = "|", names = nmd_names)
  # Join LOF and NMD back to sub_vcf using Gene_ID and Protein_ID
  split_sub_vcf <- split_sub_vcf %>%
    left_join(
      lof_df, by = c("CHROM", "POS", "ALT", "Gene_ID", "Protein_ID")
    ) %>%
    left_join(
      nmd_df, by = c("CHROM", "POS", "ALT", "Gene_ID", "Protein_ID")
    )
  # Keep LOF & NMD col info only on matching rows
  split_sub_vcf <- split_sub_vcf %>%
    mutate(
      isLOF = case_when(
        !is.na(Total_Transcripts_LOF) &
          !is.na(HGVS.c) &
          # # Filter out 3' UTR LOF hits
          # !grepl("c\\.\\*", HGVS.c) &
          # Keep LOF based on Effect criteria
          grepl(paste(lof_nmd_effs, collapse = "|"), Effect) ~ T,
        .default = F
      ),
      isNMD = case_when(
        !is.na(Total_Transcripts_NMD) &
          !is.na(HGVS.c) &
          # Filter out 3' UTR NMD hits!grepl("c\\.\\*", HGVS.c) &
          # Keep NMD baesd on Effect criteria
          grepl(paste(lof_nmd_effs, collapse = "|"), Effect) ~ T,
        .default = F
      ),
      LOF = ifelse(isLOF, LOF, NA),
      Total_Transcripts_LOF = ifelse(isLOF, Total_Transcripts_LOF, NA),
      Percent_Transcripts_LOF = ifelse(isLOF, Percent_Transcripts_LOF, NA),
      NMD = ifelse(isNMD, NMD, NA),
      Total_Transcripts_NMD = ifelse(isNMD, Total_Transcripts_NMD, NA),
      Percent_Transcripts_NMD = ifelse(isNMD, Percent_Transcripts_NMD, NA)
    )
  # Guess types for newly split character columns with readr::parse_guess
  split_sub_vcf <- split_sub_vcf %>%
    mutate(across(.cols = where(is.character), .fns = parse_guess))
  # Annotate variant types (e.g., SNP, INDEL)
  split_sub_vcf <- split_sub_vcf %>%
    mutate(
      Variant_Type = case_when(
        ALT == "*" ~ "INDEL",
        nchar(REF) != nchar(ALT) ~ "INDEL",
        .default = "SNP"
      ),
      .after = ALT_IDX
    )
  split_sub_vcf <- split_sub_vcf %>%
    select(!starts_with("Debug")) %>%
    distinct()
  # Parse genotype columns for each sample
  split_sub_vcf <- split_sub_vcf %>%
    # Separate "FORMAT" specified IDs
    separate_wider_delim(
      cols = all_of(matches("^\\d+$")),
      delim = ":",
      names = format_names,
      names_sep = "_"
    ) %>%
    # Sub missing (.) with NA
    mutate(
      across(ends_with(c("_GT", "_PL", "_DP_S", "_GQ")), ~ gsub("\\.", NA, .))
    ) %>%
    # Coerce genotype (GT), sample read depth (DP_S), and genotype quality (GQ)
    # to integers
    mutate(across(ends_with(c("_GT", "_DP_S", "_GQ")), as.integer)) %>%
    # Guess types for newly split character columns with readr::parse_guess
    mutate(across(where(is.character), parse_guess)) %>%
    rowwise() %>%
    mutate(
      # Check for ALT_IDX == GT to sum number of genotypes with given allele
      N_ALT_GTS = sum(c_across(ends_with("_GT")) == ALT_IDX, na.rm = T),
      N_CALLS = sum(!is.na(c_across(ends_with("_GT")))),
      .after = ALT_IDX
    ) %>%
    ungroup() %>%
    # Mark number of possible ALT genotypes (N_ALT_ALLELES) per site
    mutate(
      N_ALT_ALLELES = n(),
      `N_ALT_GTS:REF>ALT` = paste(
        N_ALT_GTS,
        paste(REF, ALT, sep = ">"),
        sep = ":",
        collapse = ", "
      ),
      .by = c(CHROM, POS)
    )
  # Parse columns with REF and ALT, matching GT to ALT_IDX
  split_sub_vcf <- split_sub_vcf %>%
    parseRefAlt()
  # Filter for only HIGH impact variants following VCF decomposition
  split_sub_vcf <- split_sub_vcf %>%
    filter(Impact == "HIGH")
  # Save split table column types
  split_sub_col_types <- sapply(split_sub_vcf, function(x) class(x)[1])
  split_sub_col_types <- data.frame(column = names(split_sub_col_types),
                                    type = unname(split_sub_col_types))
  write.table(
    split_sub_col_types,
    split_sub_col_types_file,
    sep = "\t",
    row.names = F,
    quote = F
  )
  # Save parsed table
  vroom_write(split_sub_vcf, split_sub_vcf_file, delim = "\t")
} else {
  # Load col type metadata
  split_sub_col_types <- read.delim(
    split_sub_col_types_file,
    stringsAsFactors = F
  )
  # Create a `col_types` specification for vroom
  vroom_col_types <- do.call(
    cols, setNames(lapply(split_sub_col_types$type, function(t)
      switch(
        t,
        character = col_character(),
        numeric   = col_double(),
        integer   = col_integer(),
        logical   = col_logical(),
        factor    = col_factor(),
        Date      = col_date(),
        col_guess()  # fallback
      )), split_sub_col_types$column)
  )
  split_sub_vcf <- vroom(
    split_sub_vcf_file,
    delim = "\t",
    col_types = vroom_col_types
  )
}

# Add protein annotation to table and rank by variant severity and relevance
if (!file.exists(prot_split_sub_vcf_file)) {
  # Annotate split subset VCF lines with protein information
  prot_split_sub_vcf <- split_sub_vcf %>%
    mutate(Protein_ID = as.numeric(Protein_ID)) %>%
    left_join(
      filter(all_meiotic_prot_annot, Type == "gene")
    ) %>%
    relocate(
      all_of(matches(setdiff(
        colnames(all_meiotic_prot_annot),
        colnames(split_sub_vcf))
      )),
      .after = Gene_ID
    )
  
  # Sort variants for analysis
  prot_split_sub_vcf <- prot_split_sub_vcf %>%
    rowwise() %>%
    # Rank variant effects by severity
    mutate(
      Effect_Rank = str_split(Effect, "&"),
      Effect_Rank = min(severity_rank[Effect_Rank], na.rm = T),
      .before = 1
    ) %>%
    # Collapse all protein annotation columns into one string
    mutate(Annotations = paste(na.omit(unique(unlist(
      str_split(c_across(c(
        IPR, KEGG, GO, KOG, Protein_Product
      )), ";")
    ))), collapse = ";"),
    .after = Protein_Product) %>%
    # Rank protein annotations by significance to meiosis
    mutate(
      # Find which meiotic search terms match annotations in each row
      Meiotic_Terms = list(
        sapply(
          names(meiotic_rank), function(term) {
            str_detect(Annotations, fixed(term, ignore_case = T))
          }
        )
      ),
      Meiotic_Terms = list(names(meiotic_rank)[unlist(Meiotic_Terms)]),
      Annot_Rank = list(meiotic_rank[Meiotic_Terms]),
      # Assign min rank among matching meiotic terms (no match = lowest rank)
      Annot_Rank = if (length(Annot_Rank) > 0)
        min(Annot_Rank)
      else
        max(meiotic_rank) + 1,
      Meiotic_Terms = paste(Meiotic_Terms, collapse = ", "),
      Meiotic_Terms = case_when(Meiotic_Terms == "" ~ NA,
                                .default = Meiotic_Terms),
      .after = Effect_Rank
    ) %>%
    ungroup() %>%
    # Filter out singletons
    filter(N_ALT_GTS > 1)
  # Rank by effect severity, then annotation relevance, then allele rarity
  prot_split_sub_vcf <- prot_split_sub_vcf %>%
    mutate(
      Comb_Rank = Effect_Rank + Annot_Rank,
      .before = Effect_Rank
    ) %>%
    arrange(
      Comb_Rank,
      AF,
      N_ALT_ALLELES
    )
  # Save split table column types
  prot_split_sub_col_types <- sapply(prot_split_sub_vcf, function(x) class(x)[1])
  prot_split_sub_col_types <- data.frame(column = names(prot_split_sub_col_types),
                                    type = unname(prot_split_sub_col_types))
  write.table(
    prot_split_sub_col_types,
    prot_split_sub_col_types_file,
    sep = "\t",
    row.names = F,
    quote = F
  )
  # Save parsed table
  vroom_write(prot_split_sub_vcf, prot_split_sub_vcf_file, delim = "\t")
} else {
  # Load col type metadata
  prot_split_sub_col_types <- read.delim(
    prot_split_sub_col_types_file,
    stringsAsFactors = F
  )
  # Create a `col_types` specification for vroom
  vroom_col_types <- do.call(
    cols, setNames(lapply(prot_split_sub_col_types$type, function(t)
      switch(
        t,
        character = col_character(),
        numeric   = col_double(),
        integer   = col_integer(),
        logical   = col_logical(),
        factor    = col_factor(),
        Date      = col_date(),
        col_guess()  # fallback
      )), prot_split_sub_col_types$column)
  )
  prot_split_sub_vcf <- vroom(
    prot_split_sub_vcf_file,
    delim = "\t",
    col_types = vroom_col_types
  )
}

# Reframe data to rank crosses by variant rank
if (!file.exists(cross_table_file) & !file.exists(cross_list_file)){
  # Pivot variant table to per-sample orientation
  per_sample_variants <- prot_split_sub_vcf %>%
    # Drop old stat columns not split on REF/ALT
    select(-ends_with(c("_PL", "_AD"))) %>%
    pivot_longer(
      # Select columns that start with a number, underscore, then a field name
      cols = matches("^\\d+_"),
      # ".value" means keep field name as column
      names_to = c("SampleID", ".value"),
      names_pattern = "^(\\d+)_(.*)$",
      names_transform = list(SampleID = as.integer)
    ) %>%
    relocate(SampleID:last_col(), .after = Annot_Rank) %>%
    # Merge with sample ID index
    left_join(sample_idx, relationship = "many-to-one") %>%
    relocate(matches(colnames(sample_idx)), .after = SampleID)
  
  # Quality-filter samples
  filt_samp <- per_sample_variants %>%
    filter(
      # Keep only ALT variants
      GT == ALT_IDX,
      # Filter for rare minor alleles
      AF <= 0.15,
      # Filter out variants with high missingness
      N_CALLS/n_indivs >= 0.8,
      # Minimum coverage
      DP_S >= 10,
      # Minimum genotype quality
      GQ >= 20
    ) %>%
    # Keep only variants where at least one female and male pair exist
    filter(length(unique(Sex)) == 2, .by = c(CHROM, POS, REF, ALT)) %>%
    # Keep top 2 samples of each sex for each variant
    group_by(CHROM, POS, REF, ALT, Sex) %>%
    arrange(
      Comb_Rank,
      N_ALT_GTS,
      AF,
      desc(GQ),
      desc(DP_S),
      desc(AD_ALT),
      .by_group = T
    ) %>%
    slice_head(n = 2) %>%
    ungroup() %>%
    arrange(
      Comb_Rank,
      N_ALT_GTS,
      AF,
      desc(GQ),
      desc(DP_S),
      desc(AD_ALT)
    )
  
  # Generate ranked crosses from gametophyte codes
  cross_df <- filt_samp %>%
    reframe(
      expand.grid(
        F_ID = GametophyteCode[Sex == "F"],
        M_ID = GametophyteCode[Sex == "M"]
      ),
      .by = -c(SampleID:PL_ALT)
    ) %>%
    mutate(Cross = paste(F_ID, M_ID, sep = " x "),
           across(c(F_ID, M_ID, Cross), as.character)) %>%
    relocate(F_ID:last_col(), .before = 1)
  # Create simple list of ranked crosses
  cross_list <- cross_df %>%
    distinct(Cross, F_ID, M_ID) %>%
    rowid_to_column("Rank")
  
  # Save detailed dataframe of crosses
  write_tsv(cross_df, cross_table_file)
  # Save basic list of crosses
  write_tsv(cross_list, cross_list_file)
} else {
  # Read dataframe of crosses
  cross_df <- read_tsv(cross_table_file)
}

perf_crosses_csv <- "performed_crosses.csv"
perf_df <- read_csv(perf_crosses_csv, col_names = c("Rank", "Cross"))
perf_df <- perf_df %>%
  mutate(NotEnough = case_when(grepl('\\*', Rank) ~ T, .default = F),
         Rank = as.integer(str_remove(Rank, '\\*')))

plot_df <- perf_df %>%
  left_join(cross_df, by = join_by(Cross))

# Plots
# plot_dir <- "cross_plots"
n_labels <- 12  # Highest-priority alleles to label in the first plot.

allele_key <- c("CHROM", "POS", "REF", "ALT")

# One representative annotation per allele for the allele-level plots.
# If an allele has several annotations, retain the one with the best rank.
allele_df <- plot_df %>%
  arrange(Comb_Rank, Effect_Rank, Annot_Rank, Gene_ID) %>%
  distinct(across(all_of(allele_key)), .keep_all = TRUE) %>%
  mutate(Allele_ID = paste(CHROM, POS, REF, ALT, sep = ":"))

# Labels follow severity_rank in vcf_parsing_functions.R.
effect_labels <- c(
  "Stop gained", "Frameshift", "Stop lost", "Start lost",
  "Splice acceptor", "Splice donor", "Exon loss", "Splice region",
  "In-frame deletion", "In-frame insertion", "5' UTR", "3' UTR", "Intron"
)

allele_df <- allele_df %>%
  mutate(
    Priority_Effect = factor(
      effect_labels[Effect_Rank],
      levels = effect_labels
    )
  )

# One record per cross-allele association, irrespective of transcript repeats.
cross_allele_df <- plot_df %>%
  arrange(Comb_Rank) %>%
  distinct(across(all_of(c("F_ID", "M_ID", allele_key))), .keep_all = TRUE)

pair_df <- cross_allele_df %>%
  group_by(F_ID, M_ID) %>%
  summarise(
    best_rank = min(Comb_Rank),
    n_alleles = n(),
    .groups = "drop"
  )

plot_theme <- theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title.position = "plot",
    plot.title = element_text(face = "bold"),
    plot.caption = element_text(hjust = 0),
    legend.position = "bottom"
  )

# 1. Candidate priority: one point per allele -------------------------------
label_df <- allele_df %>%
  arrange(Comb_Rank, AF, Allele_ID) %>%
  slice_head(n = n_labels)

p_candidates <- ggplot(
  allele_df,
  aes(AF, Comb_Rank, color = Priority_Effect, size = N_ALT_GTS)
) +
  geom_point(alpha = 0.85) +
  geom_text_repel(
    data = label_df,
    aes(label = Gene_ID),
    size = 3,
    color = "black",
    seed = 1,
    max.overlaps = Inf,
    min.segment.length = 0,
    show.legend = FALSE
  ) +
  scale_x_continuous(labels = function(x) paste0(round(100 * x, 1), "%")) +
  scale_y_reverse(breaks = sort(unique(allele_df$Comb_Rank))) +
  scale_color_viridis_d(option = "D", end = 0.85) +
  scale_size_continuous(range = c(2.5, 7)) +
  labs(
    title = "Candidate allele priority and frequency",
    subtitle = paste(nrow(allele_df), "distinct alleles; higher-priority scores at the top"),
    x = "Alternate-allele frequency",
    y = "Combined rank score (lower = higher priority)",
    color = "Highest-priority effect",
    size = "Cohort carriers",
    caption = paste("Gene labels identify the top", nrow(label_df), "alleles.")
  ) +
  plot_theme

# 2. Crossing matrix: one cell per unique female-male pair ------------------
female_order <- pair_df %>%
  group_by(F_ID) %>%
  summarise(best_rank = min(best_rank), n_partners = n(), .groups = "drop") %>%
  arrange(best_rank, desc(n_partners), F_ID) %>%
  pull(F_ID)

male_order <- pair_df %>%
  group_by(M_ID) %>%
  summarise(best_rank = min(best_rank), n_partners = n(), .groups = "drop") %>%
  arrange(best_rank, desc(n_partners), M_ID) %>%
  pull(M_ID)

matrix_df <- pair_df %>%
  mutate(
    label_color = if_else(
      best_rank > min(best_rank) + 0.65 * diff(range(best_rank)),
      "white", "black"
    ),
    F_ID = factor(F_ID, levels = rev(female_order)),
    M_ID = factor(M_ID, levels = male_order)
  )

p_crosses <- ggplot(matrix_df, aes(M_ID, F_ID)) +
  geom_tile(aes(fill = best_rank), width = 0.95, height = 0.95) +
  geom_text(
    data = filter(matrix_df, n_alleles > 1),
    aes(label = n_alleles, color = label_color),
    size = 2.5,
    fontface = "bold"
  ) +
  scale_color_identity(guide = "none") +
  scale_fill_viridis_c(
    option = "D", begin = 0.3, end = 0.95, direction = -1,
    breaks = sort(unique(pair_df$best_rank))
  ) +
  scale_x_discrete(drop = FALSE, expand = expansion(add = 0.5)) +
  scale_y_discrete(drop = FALSE, expand = expansion(add = 0.5)) +
  labs(
    title = "Proposed crossing matrix",
    subtitle = paste(
      nrow(pair_df), "unique crosses involving",
      length(female_order), "females and", length(male_order), "males"
    ),
    x = "Male gametophyte",
    y = "Female gametophyte",
    fill = "Best associated\ncombined rank",
    caption = paste(
      "Numbers mark pairs associated with multiple distinct candidate alleles.",
      "Blank cells have no proposed cross in this table.", sep = "\n"
    )
  ) +
  plot_theme +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7),
    axis.text.y = element_text(size = 7)
  )

# 3. Parent use: count distinct partners, not cross-allele rows -------------
parent_use <- pair_df %>%
  select(F_ID, M_ID) %>%
  pivot_longer(everything(), names_to = "Sex", values_to = "Parent") %>%
  count(Sex, Parent, name = "n_partners") %>%
  mutate(
    Sex = factor(Sex, levels = c("F_ID", "M_ID"), labels = c("Female", "Male")),
    Parent = fct_reorder(Parent, n_partners)
  )

p_parent_use <- ggplot(parent_use, aes(n_partners, Parent, fill = Sex)) +
  geom_col(width = 0.75, show.legend = FALSE) +
  geom_text(aes(label = n_partners), hjust = -0.2, size = 3) +
  facet_wrap(vars(Sex), scales = "free_y", nrow = 1) +
  scale_fill_manual(values = c(Female = "#B05A85", Male = "#287C8E")) +
  scale_x_continuous(
    breaks = seq(0, max(parent_use$n_partners)),
    expand = expansion(mult = c(0, 0.12))
  ) +
  labs(
    title = "Use of each parent in the proposed crossing plan",
    x = "Number of distinct proposed partners",
    y = NULL,
    caption = "Each female-male pair is counted once, even if it is associated with several alleles."
  ) +
  plot_theme +
  theme(axis.text.y = element_text(size = 8))

# 4. Gene-effect bubbles: count distinct allele-gene-effect associations ----
# Compound effects are split; one allele can appear in several columns.
gene_effect_df <- plot_df %>%
  select(all_of(allele_key), Gene_ID, Effect, Comb_Rank) %>%
  separate_longer_delim(Effect, delim = "&") %>%
  arrange(Comb_Rank) %>%
  distinct(across(all_of(c(allele_key, "Gene_ID", "Effect"))), .keep_all = TRUE) %>%
  group_by(Gene_ID, Effect) %>%
  summarise(
    n_alleles = n(),
    best_rank = min(Comb_Rank),
    .groups = "drop"
  )

gene_order <- plot_df %>%
  group_by(Gene_ID) %>%
  summarise(best_rank = min(Comb_Rank), .groups = "drop") %>%
  arrange(best_rank, Gene_ID) %>%
  pull(Gene_ID)

gene_effect_df <- gene_effect_df %>%
  mutate(
    Gene_ID = factor(Gene_ID, levels = rev(gene_order)),
    Effect = str_replace_all(str_remove(Effect, "_variant$"), "_", " "),
    Effect = fct_reorder(Effect, n_alleles, .fun = sum, .desc = TRUE)
  )

p_gene_effects <- ggplot(gene_effect_df, aes(Effect, Gene_ID)) +
  geom_point(aes(size = n_alleles, color = best_rank)) +
  scale_size_continuous(range = c(3, 8), breaks = sort(unique(gene_effect_df$n_alleles))) +
  scale_color_viridis_c(option = "D", begin = 0.15, end = 0.85, direction = -1) +
  labs(
    title = "Candidate alleles by gene and predicted effect",
    x = NULL,
    y = "Gene",
    size = "Distinct alleles",
    color = "Best combined rank",
    caption = paste(
      "Compound effect labels are shown separately, so columns overlap.",
      "Intron/splice-region labels may accompany a more severe effect.", sep = "\n"
    )
  ) +
  plot_theme +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.text.y = element_text(size = 8)
  )

# 5. LOF/NMD flags: exclusive categories, one count per allele --------------
# Combine flags across annotations if an allele has more than one annotation.
flag_df <- plot_df %>%
  group_by(across(all_of(allele_key))) %>%
  summarise(
    isLOF = any(isLOF %in% TRUE),
    isNMD = any(isNMD %in% TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    Status = case_when(
      isLOF & isNMD ~ "LOF + NMD",
      isLOF ~ "LOF only",
      isNMD ~ "NMD only",
      TRUE ~ "Neither flag"
    ),
    Status = factor(Status, levels = c("Neither flag", "LOF only", "NMD only", "LOF + NMD"))
  ) %>%
  count(Status, name = "n_alleles", .drop = FALSE)

p_flags <- ggplot(flag_df, aes(Status, n_alleles, fill = Status)) +
  geom_col(width = 0.7, show.legend = FALSE) +
  geom_text(aes(label = n_alleles), vjust = -0.4) +
  scale_fill_manual(values = c(
    "Neither flag" = "#BDBDBD", "LOF only" = "#287C8E",
    "NMD only" = "#D18B36", "LOF + NMD" = "#7B5AA6"
  )) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(
    title = "Predicted loss-of-function and nonsense-mediated-decay flags",
    x = NULL,
    y = "Number of distinct candidate alleles",
    caption = "Each allele is counted once. These are predicted annotation flags, not measured outcomes."
  ) +
  plot_theme

# Keep the plots available for viewing or modification ---------------------
cross_plots <- list(
  candidate_priority = p_candidates,
  crossing_matrix = p_crosses,
  parent_use = p_parent_use,
  gene_effects = p_gene_effects,
  lof_nmd_flags = p_flags
)

# Display an individual plot with, for example:
# cross_plots$candidate_priority

# # Save all five plots -----------------------------------------------------
# dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
# 
# plot_widths <- c(
#   candidate_priority = 10,
#   crossing_matrix = max(10, length(male_order) * 0.22 + 3),
#   parent_use = 12,
#   gene_effects = 10,
#   lof_nmd_flags = 9
# )
# 
# plot_heights <- c(
#   candidate_priority = 7,
#   crossing_matrix = max(7, length(female_order) * 0.20 + 3),
#   parent_use = max(6, max(count(parent_use, Sex)$n) * 0.22 + 2.5),
#   gene_effects = max(6, length(gene_order) * 0.22 + 3),
#   lof_nmd_flags = 6
# )
# 
# for (plot_name in names(cross_plots)) {
#   ggsave(
#     filename = file.path(plot_dir, paste0(plot_name, ".png")),
#     plot = cross_plots[[plot_name]],
#     width = plot_widths[[plot_name]],
#     height = plot_heights[[plot_name]],
#     units = "in", dpi = 300, bg = "white"
#   )
# }
# 
# # A single PDF with one plot per page.
# pdf(file.path(plot_dir, "cross_plots.pdf"), width = 12, height = 10)
# for (p in cross_plots) print(p)
# dev.off()

allele_key <- c("CHROM", "POS", "REF", "ALT")

# Select 40 distinct CROSS PAIRS first, retaining all their allele associations.
# In the supplied table rank 8 has two targets, so the top 40 crosses have 41 rows.
selected_crosses <- plot_df %>%
  group_by(Cross, F_ID, M_ID) %>%
  summarise(
    Rank = min(Rank),
    NotEnough = any(NotEnough %in% TRUE),
    .groups = "drop"
  ) %>%
  arrange(Rank, Cross) %>%
  slice_head(n = 40)

top40 <- plot_df %>%
  semi_join(selected_crosses, by = "Cross") %>%
  select(-Rank, -NotEnough) %>%
  left_join(select(selected_crosses, Cross, Rank, NotEnough), by = "Cross") %>%
  mutate(Allele_ID = paste(CHROM, POS, REF, ALT, sep = ":"))

# Concise, manually reviewed labels from the supplied GO/IPR/KEGG/KOG/product fields.
# These are annotation hypotheses, not validated functions or measured ablation.
# Mixed annotations are retained explicitly in labels/notes rather than resolved.
functional_labels <- tribble(
  ~Gene_ID, ~Functional_Group, ~Function_Label, ~Support_Fields, ~Interpretation_Note,
  "gene_15471", "Mismatch repair / MSH5-like", "MutS / MSH5-like mismatch repair", "KOG, GO, IPR, product", "MSH5 is a homology annotation, not experimentally validated.",
  "gene_1543", "Anoctamin / meiotic segregation annotation", "Anoctamin; KOG meiotic segregation", "KOG, IPR, product", "KOG suggests meiotic segregation; product/IPR describe an anoctamin/channel family.",
  "gene_7156", "Anoctamin / meiotic segregation annotation", "Anoctamin; KOG meiotic segregation", "KOG, IPR, product", "KOG suggests meiotic segregation; product/IPR describe an anoctamin/channel family.",
  "gene_24476", "XRN-like exonuclease / RNA turnover", "XRN-like exonuclease / RNA turnover", "KOG, GO, IPR, KEGG, product", "Broad exonuclease label retained; GO includes opposing direction annotations.",
  "gene_27847", "Ubiquitin-related annotations", "WD40/U3 snoRNP; ubiquitin annotation", "KOG, GO, IPR, KEGG, product", "Mixed annotations: product/KOG indicate U3 snoRNP/WD40; GO/KEGG indicate ubiquitin ligase.",
  "gene_22352", "Ubiquitin-related annotations", "U-box / E4 ubiquitination", "KOG, GO, IPR, KEGG, product", "GO includes regulation during meiotic cell cycle.",
  "gene_10223", "Ubiquitin-related annotations", "RING-type E3 ubiquitin ligase", "KOG, GO, IPR, KEGG", "GO includes regulation during meiotic cell cycle; product is hypothetical.",
  "gene_1905", "Recombination / DNA integration", "Integrase-like recombination", "GO, IPR", "Also includes HSF-type DNA-binding domains; does not establish a meiosis-specific role.",
  "gene_377", "Protein kinase: CDC7/CK2 annotations", "Ser/Thr kinase; CDC7/CK2 annotations", "KOG, GO, IPR, product", "KOG suggests CDC7 while GO includes CK2; subtype unresolved.",
  "gene_29967", "XPG/PIN nuclease / DNA repair", "XPG/PIN nuclease: DNA repair", "KOG, GO, IPR, product", "Nuclease/DNA-repair annotations do not establish reproductive specificity.",
  "gene_29547", "XPG/PIN nuclease / DNA repair", "XPG/PIN nuclease: DNA repair", "KOG, GO, IPR, product", "Nuclease/DNA-repair annotations do not establish reproductive specificity.",
  "gene_29504", "XPG/PIN nuclease / DNA repair", "XPG/PIN nuclease: mismatch repair", "KOG, GO, IPR", "GO includes T/G mismatch-specific endonuclease activity.",
  "gene_29924", "XPG/PIN nuclease / DNA repair", "XPG/PIN nuclease: mismatch repair", "KOG, GO, IPR, KEGG, product", "GO includes T/G mismatch-specific endonuclease activity.",
  "gene_29567", "XPG/PIN nuclease / DNA repair", "XPG/PIN nuclease: mismatch repair", "KOG, GO, IPR, KEGG", "GO includes T/G mismatch-specific endonuclease activity.",
  "gene_28447", "DNA-dependent kinase / Ku annotations", "DNA-PK-like kinase; FAT domain", "KOG, IPR", "Kinase family annotation is not direct evidence of activity.",
  "gene_11142", "DNA-dependent kinase / Ku annotations", "Ku-like DNA-binding / repair protein", "KOG, IPR", "KOG suggests Ku70; IPR supports Ku70/Ku80 family.",
  "gene_5583", "Recombination / DNA integration", "RecA-like recombination / repair", "IPR", "RecA-family annotation alone does not establish a meiotic function."
)


top40 <- top40 %>%
  left_join(functional_labels, by = "Gene_ID") %>%
  mutate(
    Functional_Group = coalesce(Functional_Group, "Other annotated function"),
    Function_Label = coalesce(Function_Label, Protein_Product, Gene_ID)
  )

# Keep original annotation evidence beside the curated figure labels.
annotation_evidence <- top40 %>%
  distinct(Gene_ID, Protein_Product, GO, IPR, KEGG, KOG,
           Functional_Group, Function_Label, Support_Fields, Interpretation_Note)

# Count each allele once, using its highest-priority annotation as its label.
alleles <- top40 %>%
  arrange(Rank, Comb_Rank) %>%
  distinct(Allele_ID, .keep_all = TRUE) %>%
  mutate(
    Primary_Effect = case_when(
      Effect_Rank == 1 ~ "Premature stop",
      Effect_Rank == 2 ~ "Frameshift",
      Effect_Rank == 5 ~ "Splice acceptor",
      Effect_Rank == 6 ~ "Splice donor",
      TRUE ~ "Other HIGH effect"
    ),
    Primary_Effect = factor(Primary_Effect, levels = c(
      "Premature stop", "Frameshift", "Splice acceptor", "Splice donor", "Other HIGH effect"
    )),
    Protein_Position = as.numeric(str_extract(`Protein_position/Protein_len`, "^\\d+")),
    Protein_Length = as.numeric(str_extract(`Protein_position/Protein_len`, "\\d+$")),
    Protein_Fraction = Protein_Position / Protein_Length,
    Mutation_Label = coalesce(HGVS.p, "splice acceptor; no protein coordinate"),
    Target_Label = paste0(Function_Label, "\n", Gene_ID, " | ", Mutation_Label)
  )

coverage <- top40 %>%
  group_by(Allele_ID) %>%
  summarise(
    n_planned = n_distinct(Cross),
    n_remaining = n_distinct(Cross[!NotEnough]),
    first_rank = min(Rank),
    .groups = "drop"
  )
alleles <- alleles %>% left_join(coverage, by = "Allele_ID")

n_crosses <- nrow(selected_crosses)
n_remaining <- sum(!selected_crosses$NotEnough)
n_alleles <- nrow(alleles)
n_genes <- n_distinct(alleles$Gene_ID)
n_single <- sum(alleles$n_remaining == 1)

mutation_colors <- c(
  "Premature stop" = "#BF5B3D", "Frameshift" = "#35769A",
  "Splice acceptor" = "#82709B", "Splice donor" = "#82709B",
  "Other HIGH effect" = "#7A858D"
)
plot_theme <- theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    plot.title.position = "plot",
    plot.title = element_text(face = "bold", size = 17, color = "#1F3440"),
    plot.subtitle = element_text(color = "#46525E", margin = margin(b = 18)),
    plot.caption = element_text(hjust = 0, size = 9, color = "#52616A", margin = margin(t = 12)),
    legend.position = "bottom"
  )

# 1. Which annotated functions are targeted, and by what type of mutation? --
function_totals <- alleles %>%
  group_by(Functional_Group) %>%
  summarise(n_alleles = n(), n_genes = n_distinct(Gene_ID), .groups = "drop") %>%
  arrange(desc(n_alleles), Functional_Group) %>%
  mutate(
    Summary = paste0(
      n_alleles, if_else(n_alleles == 1, " allele / ", " alleles / "),
      n_genes, if_else(n_genes == 1, " gene", " genes")
    )
  )
function_order <- rev(function_totals$Functional_Group)
function_counts <- alleles %>%
  count(Functional_Group, Primary_Effect, name = "n_alleles") %>%
  mutate(Functional_Group = factor(Functional_Group, levels = function_order))
function_totals <- function_totals %>%
  mutate(Functional_Group = factor(Functional_Group, levels = function_order))

p_functions <- ggplot(function_counts, aes(n_alleles, Functional_Group, fill = Primary_Effect)) +
  geom_col(width = 0.62) +
  geom_text(aes(label = n_alleles), position = position_stack(vjust = 0.5),
            color = "white", fontface = "bold", size = 3.7) +
  # geom_text(data = function_totals,
  #           aes(x = n_alleles + 0.15, y = Functional_Group, label = Summary),
  #           inherit.aes = FALSE, hjust = 0, size = 3.3, color = "#46525E") +
  scale_y_discrete(labels = function(x) str_wrap(x, 35)) +
  scale_x_continuous(breaks = 0:max(function_totals$n_alleles),
                     expand = expansion(mult = c(0, 0.32))) +
  # scale_fill_manual(values = mutation_colors, drop = TRUE) +
  labs(
    title = "Annotated functions potentially affected by the selected crosses",
    subtitle = paste(n_crosses, "proposed crosses |", n_alleles, "alleles in", n_genes, "genes"),
    x = "Distinct candidate alleles", y = NULL, fill = "Predicted effect"
  )

# 2. Where is each predicted change within its reference protein? ----------
position_df <- alleles %>%
  arrange(is.na(Protein_Fraction), Protein_Fraction, first_rank) %>%
  mutate(Row = row_number())
positioned <- filter(position_df, !is.na(Protein_Fraction))
flag_points <- position_df %>%
  select(Row, isLOF, isNMD) %>%
  pivot_longer(c(isLOF, isNMD), names_to = "Flag", values_to = "Present") %>%
  mutate(X = if_else(Flag == "isLOF", 1.10, 1.24))

p_positions <- ggplot(position_df) +
  geom_segment(aes(x = 0, xend = 1, y = Row, yend = Row),
               color = "#DFE5E8", linewidth = 1.3) +
  geom_segment(data = positioned,
               aes(x = Protein_Fraction, xend = 1, y = Row, yend = Row, color = Primary_Effect),
               linewidth = 0.7, linetype = "dashed", alpha = 0.7) +
  geom_point(data = positioned,
             aes(Protein_Fraction, Row, color = Primary_Effect), size = 3) +
  geom_text(data = positioned,
            aes(Protein_Fraction, Row - 0.22,
                label = paste0(round(100 * Protein_Fraction), "%"), color = Primary_Effect),
            size = 2.7, show.legend = FALSE) +
  geom_text(data = filter(position_df, is.na(Protein_Fraction)),
            aes(x = 0.02, y = Row), label = "Splice-site effect",
            hjust = 0, color = mutation_colors[["Splice acceptor"]], size = 3) +
  geom_point(data = filter(flag_points, Present %in% TRUE),
             aes(X, Row), color = "#344E5C", size = 2.2) +
  geom_text(data = filter(flag_points, !Present %in% TRUE),
            aes(X, Row), label = "-", color = "#9BA6AD", size = 3) +
  geom_vline(xintercept = 1.04, color = "#E0E5E8") +
  annotate("text", x = c(1.10, 1.24), y = 0.1, label = c("LOF", "NMD"),
           fontface = "bold", size = 3) +
  scale_y_reverse(breaks = position_df$Row, labels = position_df$Target_Label,
                  expand = expansion(add = c(0.4, 0.7))) +
  scale_x_continuous(limits = c(0, 1.31), breaks = seq(0, 1, 0.25),
                     labels = function(x) paste0(100 * x, "%")) +
  # scale_color_manual(values = mutation_colors, drop = TRUE) +
  labs(
    x = "Position within reference protein", y = NULL, color = "Predicted effect",
    caption = paste(
      "Dashed segments show downstream reference sequence.",
      "LOF = predicted loss of function; NMD = predicted nonsense-mediated decay.",
      sep = "\n"
    )
  ) + plot_theme +
  theme(axis.text.y = element_text(size = 8.2), panel.grid.major.y = element_blank())

# 3. Which alleles lose parental combinations because biomass was limiting? -
coverage_df <- alleles %>% arrange(first_rank, Allele_ID) %>% mutate(Row = row_number())
coverage_points <- coverage_df %>%
  select(Row, n_planned, n_remaining) %>%
  pivot_longer(c(n_planned, n_remaining), names_to = "Status", values_to = "N") %>%
  mutate(Status = factor(Status, levels = c("n_planned", "n_remaining"),
                         labels = c("Planned", "No biomass shortfall flagged")))

p_biomass <- ggplot(coverage_df) +
  geom_segment(aes(x = n_remaining, xend = n_planned, y = Row, yend = Row),
               color = "#C3CDD2", linewidth = 1.3) +
  geom_segment(data = filter(coverage_df, n_remaining < n_planned),
               aes(x = n_remaining, xend = n_planned, y = Row, yend = Row),
               color = "#CE7058", linewidth = 1.3) +
  geom_point(data = coverage_points, aes(N, Row, shape = Status, color = Status),
             size = 3.3, stroke = 1) +
  geom_text(aes(x = max(n_planned) + 0.35, y = Row,
                label = paste(n_remaining, n_planned, sep = " / ")),
            hjust = 0, color = "#1D413F", size = 3) +
  annotate("text", x = max(coverage_df$n_planned) + 0.35, y = 0.1,
           label = "Remaining / planned", hjust = 0, fontface = "bold", size = 2.8) +
  scale_y_reverse(breaks = coverage_df$Row, labels = coverage_df$Target_Label,
                  expand = expansion(add = c(0.4, 0.7))) +
  scale_x_continuous(breaks = seq_len(max(coverage_df$n_planned)),
                     limits = c(0.55, max(coverage_df$n_planned) + 1.0)) +
  scale_shape_manual(values = c("Planned" = 1, "No biomass shortfall flagged" = 16)) +
  scale_color_manual(values = c("Planned" = "#7E8F99", "No biomass shortfall flagged" = "#197F77")) +
  labs(
    title = "Biomass shortfalls reduce the number of parental combinations per target",
    subtitle = paste0(
      n_remaining, " of ", n_crosses, " crosses have no biomass-shortfall flag. ",
      n_single, " alleles have only one remaining combination."
    ),
    x = "Distinct parental combinations associated with each allele", y = NULL,
    shape = NULL, color = NULL,
    caption = paste(
      "Each cross-allele association is counted once; a cross with two targets contributes to both.",
      "Different parental combinations are distinct genetic backgrounds, not automatically biological replicates.",
      "Absence of a biomass-shortfall flag does not establish successful cross production.", sep = "\n"
    )
  ) + plot_theme + theme(axis.text.y = element_text(size = 8.2))

# Save plots and the data supporting the comparisons. ----------------------
top40_plots <- list(functions = p_functions, protein_positions = p_positions, biomass_coverage = p_biomass)


# Map genes to functional categories
func_map <- tribble(
  ~Gene_ID,       ~Function,
  "gene_15471",   "Meiotic segregation & crossover",
  "gene_1543",    "Meiotic segregation & crossover",
  "gene_7156",    "Meiotic segregation & crossover",
  "gene_27847",   "Ubiquitin ligase machinery",
  "gene_22352",   "Ubiquitin ligase machinery",
  "gene_10223",   "Ubiquitin ligase machinery",
  "gene_377",     "Recombination & DNA repair",
  "gene_1905",    "Recombination & DNA repair",
  "gene_28447",   "Recombination & DNA repair",
  "gene_11142",   "Recombination & DNA repair",
  "gene_5583",    "Recombination & DNA repair",
  "gene_24476",   "Nucleases",
  "gene_29967",   "Nucleases",
  "gene_29547",   "Nucleases",
  "gene_29504",   "Nucleases",
  "gene_29924",   "Nucleases",
  "gene_29567",   "Nucleases"
)

summary_df <- plot_df %>%
  left_join(func_map, by = "Gene_ID") %>%
  group_by(Function) %>%
  summarise(Genes = n_distinct(Gene_ID),
            Crosses = n_distinct(Cross)) %>%
  pivot_longer(c(Genes, Crosses), names_to = "Metric", values_to = "Count") %>%
  mutate(Function = reorder(Function, Count, FUN = max))

ggplot(summary_df, aes(Function, Count, fill = Metric)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_text(aes(label = Count),
            position = position_dodge(width = 0.8), hjust = -0.2, size = 3.5) +
  coord_flip() +
  labs(x = NULL, y = "Count", fill = NULL,
       title = "Targeted genes and crosses by functional category") +
  theme_minimal(base_size = 12)




# Link each cross row to its functional group / effect
plot_cross_df <- plot_df %>%
  mutate(Allele_ID = paste(CHROM, POS, ALT, sep = ":"),
         Status = if_else(NotEnough, "Planned, not performed", "Performed")) %>%
  left_join(
    alleles %>%
      mutate(Allele_ID = paste(CHROM, POS, ALT, sep = ":")) %>%
      select(Allele_ID, Functional_Group, Primary_Effect),
    by = "Allele_ID"
  ) %>%
  mutate(Functional_Group = factor(Functional_Group, levels = function_order))

# 1) Same bar concept, but unique crosses split by performed status
cross_counts <- plot_cross_df %>%
  group_by(Functional_Group, Status) %>%
  summarise(n_crosses = n_distinct(Cross), .groups = "drop")

p_crosses <- ggplot(cross_counts, aes(n_crosses, Functional_Group, fill = Status)) +
  geom_col(width = 0.62) +
  geom_text(aes(label = n_crosses), position = position_stack(vjust = 0.5),
            color = "white", fontface = "bold", size = 3.7) +
  scale_y_discrete(labels = function(x) str_wrap(x, 35)) +
  scale_fill_manual(values = c("Performed" = "#4C78A8",
                               "Planned, not performed" = "#BAB0AC")) +
  labs(title = "Crosses targeting each annotated function",
       x = "Unique crosses", y = NULL, fill = NULL)

# 2) Different plot type: one dot per allele
allele_df <- plot_cross_df %>%
  group_by(Allele_ID, Gene_ID, Functional_Group, Primary_Effect) %>%
  summarise(n_crosses = n_distinct(Cross), AF = first(AF), .groups = "drop")

p_dots <- ggplot(allele_df, aes(n_crosses, Functional_Group,
                                color = Primary_Effect, size = AF)) +
  geom_point(position = position_jitter(width = 0, height = 0.15, seed = 1),
             alpha = 0.85) +
  scale_y_discrete(labels = function(x) str_wrap(x, 35)) +
  scale_x_continuous(breaks = 1:max(allele_df$n_crosses)) +
  scale_color_manual(values = mutation_colors, drop = TRUE) +
  scale_size_continuous(range = c(2.5, 8), name = "Allele frequency") +
  labs(title = "Candidate alleles by function, replication and frequency",
       x = "Crosses carrying the allele", y = NULL, color = "Predicted effect")

p_crosses
p_dots

allele_stats <- plot_cross_df %>%
  group_by(Allele_ID, Gene_ID, Functional_Group, Primary_Effect) %>%
  summarise(
    Crosses                  = n_distinct(Cross),
    `Allele frequency`       = first(AF),
    `Carrier genotypes`      = first(N_ALT_GTS),
    `Relative CDS position`  = {
      p <- suppressWarnings(as.numeric(strsplit(first(`CDS_position/CDS_len`), "/")[[1]]))
      p[1] / p[2]
    },
    `Call quality (QD)`      = first(QD),
    `Strand bias (FS)`       = first(FS),
    NMD                      = first(isNMD),
    .groups = "drop"
  ) %>%
  mutate(NMD = case_when(NMD == "TRUE"  ~ "NMD predicted",
                         NMD == "FALSE" ~ "No NMD",
                         TRUE           ~ "Not assessed"))

stat_order <- c("Crosses", "Allele frequency", "Carrier genotypes",
                "Relative CDS position", "Call quality (QD)", "Strand bias (FS)")

allele_long <- allele_stats %>%
  pivot_longer(all_of(stat_order), names_to = "Stat", values_to = "Value") %>%
  mutate(Stat = factor(Stat, levels = stat_order))

p_multi <- ggplot(allele_long, aes(Value, Functional_Group,
                                   color = Primary_Effect, shape = NMD)) +
  geom_point(size = 3, alpha = 0.85,
             position = position_jitter(width = 0, height = 0.15, seed = 1)) +
  facet_grid(. ~ Stat, scales = "free_x") +
  scale_y_discrete(labels = function(x) str_wrap(x, 30)) +
  scale_color_manual(values = mutation_colors, drop = TRUE) +
  scale_shape_manual(values = c("NMD predicted" = 16, "No NMD" = 17, "Not assessed" = 4)) +
  labs(title = "Candidate alleles by function: replication, frequency and confidence",
       x = NULL, y = NULL, color = "Predicted effect", shape = "NMD") +
  theme_bw(base_size = 11) +
  theme(strip.background = element_rect(fill = "grey92"),
        panel.grid.minor = element_blank(),
        axis.text.x = element_text(size = 8))

p_multi

p_hist <- ggplot(allele_df, aes(AF)) +
  geom_histogram(binwidth = 0.02, boundary = 0, closed = "right",
                 fill = "grey80", color = "black") +
  scale_x_continuous(breaks = seq(0, 0.15, 0.05)) +
  scale_y_continuous(breaks = 0:5, expand = expansion(mult = c(0, 0.05))) +
  labs(title = "Histogram of allele frequency",
       x = "Allele frequency (AF)", y = "Frequency") +
  theme_classic(base_size = 14)
p_hist

af_raw <- read_lines("raw_haploid_559_indv_on_CI_03_genome_final.stats") %>%
  str_subset("^AF\t")
af_stats <- read_tsv(I(af_raw), col_names = FALSE,
                     col_types = cols(.default = "c")) %>%
  filter(!str_detect(X3, "allele frequency")) %>%
  transmute(AF = as.numeric(X3), SNPs = as.numeric(X4), INDELs = as.numeric(X7)) %>%
  pivot_longer(c(SNPs, INDELs), names_to = "Type", values_to = "n")
# p_genome_af <- ggplot(af_stats, aes(AF, n, fill = Type)) +
p_genome_af <- ggplot(af_stats, aes(AF, n)) +
  geom_col(width = 0.0017, position = "stack") +
  scale_x_continuous(breaks = seq(0, 1, 0.1), expand = expansion(mult = c(0.01, 0.01))) +
  # scale_y_log10(labels = scales::label_comma(), expand = expansion(mult = c(0, 0.05))) +
  labs(title = "Genome-wide allele frequency spectrum",
       x = "Allele frequency (AF)", y = "Number of variants", fill = NULL) +
  theme_classic(base_size = 14)
p_genome_af
