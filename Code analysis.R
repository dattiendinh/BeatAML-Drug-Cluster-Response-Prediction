# ==============================================================================
# BeatAML Drug-Group Response Prediction Pipeline
# ------------------------------------------------------------------------------
# Manuscript: "A Computational Framework for Exploring Ex Vivo Drug-Group 
#              Response in Acute Myeloid Leukemia"
# Authors:    Dinh Tien Dat, Pham The Hai, et al.
# License:    MIT
# ------------------------------------------------------------------------------
# Requirements:
#   - R >= 4.5.2
#   - Packages: readxl, tidyr, dplyr, tibble, proxy, glmnet, caret, 
#               xgboost, impute, foreach, doParallel, openxlsx, 
#               clusterProfiler, org.Hs.eg.db, fgsea, msigdbr, nnls, 
#               randomForest, httr
#   - Data files (place in data/):
#       * 41586_2018_623_MOESM3_ESM.xlsx (BeatAML supplementary tables)
#       * drug_target_raw.xlsx (ChEMBL drug-target pairs)
# Usage:
#   Rscript BeatAML_pipeline.R
# ==============================================================================
suppressPackageStartupMessages({
  library(readxl)
  library(tidyr)
  library(dplyr)
  library(tibble)
  library(proxy)
  library(glmnet)
  library(caret)
  library(xgboost)
  library(impute)
  library(foreach)
  library(doParallel)
  library(openxlsx)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(fgsea)
  library(msigdbr)
  library(nnls)
  library(randomForest)
  library(httr)
})

select    <- dplyr::select
filter    <- dplyr::filter
mutate    <- dplyr::mutate
summarise <- dplyr::summarise
rename    <- dplyr::rename

`%||%` <- function(a, b) if (!is.null(a)) a else b

xlsx_path   <- Sys.getenv("BEATAML_XLSX",     unset = "data/41586_2018_623_MOESM3_ESM.xlsx")
target_path <- Sys.getenv("DRUG_TARGET_XLSX", unset = "data/drug_target_raw.xlsx")
stopifnot(file.exists(xlsx_path), file.exists(target_path))

SEED       <- 42
SPLIT_PROP <- c(train = 0.70, test = 0.20, holdout = 0.10)

NA_PATIENT_MAX        <- 0.20
NA_DRUG_MAX           <- 0.50
MAX_CLUSTER_SIZE      <- 4
PHENO_ALPHA_SEARCH    <- 0.05
MIN_TARGET_JACCARD    <- 0.25
LOO_COR_MIN           <- 0.25
MIN_DRUGS_PER_CLUSTER <- 2
COHERENCE_THRESHOLD   <- 0.5
WINSOR_Z              <- 3
WINSOR_SD             <- 3
MIN_R2_KEEP           <- 0.10
TIER_HIGH             <- 0.30

MIN_CPM     <- 1
MIN_FRAC    <- 0.20
MIN_COV_BIN <- 10

N_VAR_GENES   <- 8000
XGB_MAX_GENES <- 400
RF_MAX_GENES  <- 400
ALPHA_GRID    <- c(0.05, 0.2, 0.5)
RF_NTREE      <- 200
N_REPEATS     <- 5
N_OUTER_FOLDS <- 5
USE_RF        <- TRUE

N_HUB_GENES       <- 100
N_TOP_PER_CLUSTER <- 15
P_NOMINAL         <- 0.05
MIN_TERM_COUNT    <- 2
STRING_SCORE      <- 400
MAX_DRUG_FREQ     <- 5
DDI_MOD           <- 0.10
DDI_HIGH          <- 0.30
STAB_N_SPLIT      <- 3
STAB_MIN          <- 0.10
STAB_NPERM        <- 100

XGB_PARAMS <- list(
  objective = "reg:squarederror", eval_metric = "rmse",
  max_depth = 4, eta = 0.05, subsample = 0.8, colsample_bytree = 0.6,
  min_child_weight = 3, reg_lambda = 1, reg_alpha = 0.01, nthread = 1
)
XGB_PARAMS_FINAL <- XGB_PARAMS
XGB_PARAMS_FINAL$nthread <- max(1, parallel::detectCores() - 2)

set.seed(SEED)
RNGkind("L'Ecuyer-CMRG")
set.seed(SEED)

clean_drug <- function(x) {
  x <- tolower(trimws(x))
  x <- gsub("\\..*", "", x)
  x <- gsub("\\(.*?\\)", "", x)
  x <- gsub("-", "", x)
  x <- gsub(" ", "", x)
  gsub("[^a-z0-9]", "", x)
}

calc_metrics <- function(y, p, base) {
  data.frame(
    R2       = 1 - sum((y - p)^2) / sum((y - base)^2),
    RMSE     = sqrt(mean((y - p)^2)),
    MAE      = mean(abs(y - p)),
    Pearson  = suppressWarnings(cor(y, p)),
    Spearman = suppressWarnings(cor(y, p, method = "spearman"))
  )
}

boot_r2_ci <- function(y, p, base, B = 1000) {
  set.seed(SEED)
  n <- length(y)
  r <- replicate(B, {
    i <- sample(n, n, TRUE)
    1 - sum((y[i] - p[i])^2) / sum((y[i] - base)^2)
  })
  quantile(r, c(0.025, 0.975), na.rm = TRUE)
}

cl_num <- function(x) as.integer(sub("Cluster_", "", x))

knn_impute_new <- function(ref, new, k = 10) {
  out <- new
  for (i in seq_len(nrow(new))) {
    miss <- is.na(new[i, ])
    if (!any(miss)) next
    obs <- which(!miss)
    if (length(obs) == 0) {
      out[i, ] <- colMeans(ref, na.rm = TRUE)
      next
    }
    d  <- sqrt(rowMeans((sweep(ref[, obs, drop = FALSE], 2, new[i, obs], "-"))^2))
    nn <- order(d)[seq_len(min(k, nrow(ref)))]
    out[i, miss] <- colMeans(ref[nn, miss, drop = FALSE])
  }
  out
}

permutation_test_similarity <- function(sim_matrix, cluster_drugs, all_drugs,
                                        n_perm = 1000, valid_drugs = NULL) {
  set.seed(SEED)
  cluster_drugs <- intersect(cluster_drugs, rownames(sim_matrix))
  if (length(cluster_drugs) < 2) return(list(obs_mean = NA_real_, p_value = NA_real_))

  sub_obs  <- sim_matrix[cluster_drugs, cluster_drugs, drop = FALSE]
  obs_mean <- mean(sub_obs[upper.tri(sub_obs)], na.rm = TRUE)
  if (is.na(obs_mean) || is.nan(obs_mean)) return(list(obs_mean = NA_real_, p_value = NA_real_))

  if (is.null(valid_drugs)) {
    valid_drugs <- intersect(all_drugs, rownames(sim_matrix))
    na_rows <- which(rowSums(is.na(sim_matrix)) > 0)
    if (length(na_rows)) valid_drugs <- setdiff(valid_drugs, rownames(sim_matrix)[na_rows])
  }

  n <- length(cluster_drugs)
  if (length(valid_drugs) < n) return(list(obs_mean = obs_mean, p_value = NA_real_))

  idx_mat <- matrix(sample(valid_drugs, n * n_perm, replace = TRUE), nrow = n, ncol = n_perm)
  perm_means <- apply(idx_mat, 2, function(rd) {
    sub <- sim_matrix[rd, rd, drop = FALSE]
    mean(sub[upper.tri(sub)], na.rm = TRUE)
  })
  list(obs_mean = obs_mean,
       p_value  = (sum(perm_means >= obs_mean, na.rm = TRUE) + 1) / (n_perm + 1))
}

target_overlap_rate <- function(cluster_drugs, binary_matrix) {
  cluster_drugs <- intersect(cluster_drugs, rownames(binary_matrix))
  if (length(cluster_drugs) < 2) return(NA_real_)
  sub   <- as.matrix(binary_matrix[cluster_drugs, , drop = FALSE])
  pairs <- combn(nrow(sub), 2)
  mean(apply(pairs, 2, function(idx) any(sub[idx[1], ] == 1 & sub[idx[2], ] == 1)))
}

target_ok <- function(obs_mean, p, alpha = 0.05) {
  if (is.na(obs_mean)) return(TRUE)
  (!is.na(p) && p < alpha) || obs_mean > MIN_TARGET_JACCARD
}

is_pair_interchangeable <- function(pheno_test, target_test) {
  !is.na(pheno_test$p_value) && pheno_test$p_value < PHENO_ALPHA_SEARCH &&
    target_ok(target_test$obs_mean, target_test$p_value)
}

build_interchangeable_clusters <- function(sim_matrix, target_sim_matrix,
                                           n_perm_search = 300, max_iter = 5000,
                                           max_cluster_size = MAX_CLUSTER_SIZE) {
  set.seed(SEED)
  drugs      <- rownames(sim_matrix)
  cluster_of <- setNames(seq_along(drugs), drugs)
  forbidden  <- new.env()

  valid_drugs_pheno <- drugs
  na_rows_p <- which(rowSums(is.na(sim_matrix)) > 0)
  if (length(na_rows_p)) valid_drugs_pheno <- setdiff(valid_drugs_pheno, rownames(sim_matrix)[na_rows_p])

  valid_drugs_tgt <- intersect(drugs, rownames(target_sim_matrix))
  na_rows_t <- which(rowSums(is.na(target_sim_matrix)) > 0)
  if (length(na_rows_t)) valid_drugs_tgt <- setdiff(valid_drugs_tgt, rownames(target_sim_matrix)[na_rows_t])

  iter <- 0
  repeat {
    iter <- iter + 1
    if (iter > max_iter) { warning("build_interchangeable_clusters: reached max_iter"); break }

    cl_ids <- unique(cluster_of)
    if (length(cl_ids) < 2) break

    best_pair  <- NULL
    best_score <- -Inf
    for (i in seq_len(length(cl_ids) - 1)) for (j in (i + 1):length(cl_ids)) {
      ci <- cl_ids[i]; cj <- cl_ids[j]
      if (!is.null(forbidden[[paste(min(ci, cj), max(ci, cj))]])) next
      di <- names(cluster_of)[cluster_of == ci]
      dj <- names(cluster_of)[cluster_of == cj]
      if (length(di) + length(dj) > max_cluster_size) next
      min_sim <- min(sim_matrix[di, dj, drop = FALSE], na.rm = TRUE)
      if (is.finite(min_sim) && min_sim > best_score) {
        best_score <- min_sim
        best_pair  <- c(ci, cj)
      }
    }
    if (is.null(best_pair)) break

    ci <- best_pair[1]; cj <- best_pair[2]
    merged <- c(names(cluster_of)[cluster_of == ci], names(cluster_of)[cluster_of == cj])
    pt <- permutation_test_similarity(sim_matrix, merged, drugs, n_perm_search, valid_drugs_pheno)
    tt <- permutation_test_similarity(target_sim_matrix, merged, drugs, n_perm_search, valid_drugs_tgt)

    if (is_pair_interchangeable(pt, tt)) {
      cluster_of[merged] <- ci
      keys <- ls(forbidden)
      drop <- keys[grepl(paste0("(^|\\s)", ci, "(\\s|$)"), keys) |
                   grepl(paste0("(^|\\s)", cj, "(\\s|$)"), keys)]
      if (length(drop)) rm(list = drop, envir = forbidden)
    } else {
      forbidden[[paste(min(ci, cj), max(ci, cj))]] <- TRUE
    }
  }
  relabeled <- as.integer(factor(cluster_of))
  names(relabeled) <- names(cluster_of)
  relabeled
}

coherence <- function(M) {
  if (ncol(M) < 2) return(NA_real_)
  cc <- cor(M)
  mean(cc[upper.tri(cc)])
}

# STEP 1: Data preprocessing

auc_df <- read_excel(xlsx_path, sheet = "Table S10-Drug Responses") %>%
  select(lab_id, inhibitor, auc) %>%
  pivot_wider(names_from = inhibitor, values_from = auc,
              values_fn = function(x) mean(x, na.rm = TRUE))

auc_matrix <- as.matrix(auc_df[, -1])
auc_matrix[is.nan(auc_matrix)] <- NA
rownames(auc_matrix) <- auc_df$lab_id
colnames(auc_matrix) <- clean_drug(colnames(auc_matrix))
stopifnot(!anyDuplicated(colnames(auc_matrix)))
auc_matrix <- auc_matrix[rowMeans(is.na(auc_matrix)) < NA_PATIENT_MAX, , drop = FALSE]

data_gene   <- read_excel(xlsx_path, sheet = "Table S9-Gene Counts CPM")
rna_cpm_all <- as.matrix(as.data.frame(data_gene[, -(1:2)]))
mode(rna_cpm_all) <- "numeric"
rownames(rna_cpm_all) <- data_gene$Gene
rna_cpm_all <- rna_cpm_all[!duplicated(rownames(rna_cpm_all)), ]
rm(data_gene); gc(reset = TRUE)

common_pts <- intersect(rownames(auc_matrix), colnames(rna_cpm_all))

ov_strat <- rowMeans(auc_matrix[common_pts, , drop = FALSE], na.rm = TRUE)
if (any(is.na(ov_strat))) ov_strat[is.na(ov_strat)] <- median(ov_strat, na.rm = TRUE)

set.seed(SEED)
i_tr <- createDataPartition(ov_strat, p = SPLIT_PROP[["train"]], list = FALSE)[, 1]
rest <- setdiff(seq_along(common_pts), i_tr)
i_te <- rest[createDataPartition(ov_strat[rest],
                                 p = SPLIT_PROP[["test"]] / (SPLIT_PROP[["test"]] + SPLIT_PROP[["holdout"]]),
                                 list = FALSE)[, 1]]
i_ho <- setdiff(rest, i_te)

train_ids   <- common_pts[i_tr]
test_ids    <- common_pts[i_te]
holdout_ids <- common_pts[i_ho]
heldout_ids <- c(test_ids, holdout_ids)

keep_drug <- colMeans(is.na(auc_matrix[train_ids, , drop = FALSE])) < NA_DRUG_MAX
auc_k     <- auc_matrix[common_pts, keep_drug, drop = FALSE]
set.seed(SEED)
imp_tr    <- impute.knn(auc_k[train_ids, , drop = FALSE], k = 10)$data
imp_ho    <- knn_impute_new(imp_tr, auc_k[heldout_ids, , drop = FALSE])
drug_raw  <- rbind(imp_tr, imp_ho)[common_pts, , drop = FALSE]

mu_tr <- colMeans(drug_raw[train_ids, ])
sd_tr <- apply(drug_raw[train_ids, ], 2, sd)
sd_tr[sd_tr == 0] <- 1
drug_matrix  <- sweep(sweep(drug_raw, 2, mu_tr, "-"), 2, sd_tr, "/")
drug_order   <- colnames(drug_matrix)
n_drugs      <- length(drug_order)
overall_resp <- rowMeans(drug_matrix)
cluster_ids  <- train_ids

# STEP 2: Phenotype and target similarity, drug clustering

phenotype_sim <- cor(drug_matrix[cluster_ids, ], use = "pairwise.complete.obs")
diag(phenotype_sim) <- 1
phenotype_sim[is.na(phenotype_sim)] <- 0

drug_translation <- tibble(
  molecule_chembl_id = c(
    "CHEMBL941", "CHEMBL1336", "CHEMBL535", "CHEMBL5416410", "CHEMBL601719",
    "CHEMBL255863", "CHEMBL553", "CHEMBL939", "CHEMBL24828", "CHEMBL1289926",
    "CHEMBL477772", "CHEMBL554", "CHEMBL413", "CHEMBL1789941", "CHEMBL1171837",
    "CHEMBL2103875", "CHEMBL576982", "CHEMBL325041", "CHEMBL2105728", "CHEMBL191003",
    "CHEMBL91829", "CHEMBL379218", "CHEMBL14762", "CHEMBL2105734", "CHEMBL440084",
    "CHEMBL483158", "CHEMBL288441", "CHEMBL3545097", "CHEMBL296468", "CHEMBL572878",
    "CHEMBL119385", "CHEMBL450786", "CHEMBL1173655", "CHEMBL105442", "CHEMBL1078178",
    "CHEMBL522892", "CHEMBL386051", "CHEMBL1182777", "CHEMBL221959", "CHEMBL249697",
    "CHEMBL415049", "CHEMBL491473", "CHEMBL428690", "CHEMBL5728800", "CHEMBL180022",
    "CHEMBL1614701", "CHEMBL103667", "CHEMBL223360", "CHEMBL573339", "CHEMBL1241674",
    "CHEMBL101253", "CHEMBL31965", "CHEMBL525191", "CHEMBL509032", "CHEMBL607707",
    "CHEMBL1230609", "CHEMBL1628233", "CHEMBL572881", "CHEMBL1236107", "CHEMBL2216870",
    "CHEMBL1908397", "CHEMBL608154", "CHEMBL1231124", "CHEMBL412142", "CHEMBL464552",
    "CHEMBL502835", "CHEMBL558752", "CHEMBL259084", "CHEMBL230011", "CHEMBL222102",
    "CHEMBL1908391", "CHEMBL2177736", "CHEMBL466397", "CHEMBL494089", "CHEMBL2133806",
    "CHEMBL1879463", "CHEMBL608533", "CHEMBL1946170", "CHEMBL473417", "CHEMBL217092",
    "CHEMBL1086580", "CHEMBL109480", "CHEMBL2105717", "CHEMBL3989914", "CHEMBL1289494",
    "CHEMBL445813", "CHEMBL376408", "CHEMBL256381", "CHEMBL421236", "CHEMBL1200645",
    "CHEMBL3545230", "CHEMBL1213492", "CHEMBL1088757", "CHEMBL1873475", "CHEMBL2105754",
    "CHEMBL1957266", "CHEMBL1289601", "CHEMBL2103841", "CHEMBL4303492", "CHEMBL3544938",
    "CHEMBL254142", "CHEMBL2105773", "CHEMBL2093882", "CHEMBL483254", "CHEMBL453267",
    "CHEMBL495244", "CHEMBL1229517", "CHEMBL3137309", "CHEMBL2103825"
  ),
  clean_drug_name = c(
    "imatinib", "sorafenib", "sunitinib", "dasatinib", "crizotinib",
    "nilotinib", "erlotinib", "gefitinib", "vandetanib", "axitinib",
    "pazopanib", "lapatinib", "rapamycin", "ruxolitinib", "ponatinib",
    "trametinib", "quizartinib", "bortezomib", "crenolanib", "jnj7706621",
    "ly333531", "a674563", "roscovitine", "ym155", "sb431542",
    "alisertib", "bosutinib", "ink128", "sns032", "tozasertib",
    "vx745", "pha665752", "afatinib", "ci1040", "cyt387",
    "dovitinib", "pd173955", "sto609", "tofacitinib", "bms345541",
    "barasertib", "cediranib", "flavopiridol", "jakinhibitori", "neratinib",
    "selumetinib", "doramapimod", "linifanib", "pi103", "pp242",
    "vatalanib", "canertinib", "gdc0879", "nvptae684", "pelitinib",
    "foretinib", "ki20227", "motesanib", "sgx523", "idelalisib",
    "kw2449", "mln120b", "azd1480", "chir99021", "gsk1838705a",
    "vargetef", "raf265", "mln8054", "tg100115", "ku55933",
    "masitinib", "prt062607", "gsk1904529a", "gsk690693", "jnj38877605",
    "bez235", "midostaurin", "regorafenib", "vismodegib", "saracatinib",
    "xav939", "17aag", "cabozantinib", "mgcd265", "tivozanib",
    "at7519", "abt737", "bay117085", "dbz", "elesclomol",
    "entospletinib", "gdc0941", "gw2580", "ibrutinib", "jnj28312141",
    "jq1", "lenvatinib", "mk2206", "nfkbactivationinhibitor", "nvpadw742",
    "nutlin3a", "pht427", "palbociclib", "panobinostat", "s31201",
    "su11274", "vemurafenib", "venetoclax", "volasertib"
  )
)

noise_rx_target <- paste0(
  "(?i)HEK293|SW-?480|Malme|MDA-?MB|SK-?MEL|Raji|HeLa|HCT-?116|A549|Jurkat|MCF-?7|K-?562|",
  "staphylococcus|aureus|escherichia|saccharomyces|plasmodium|mycobacterium|mus musculus|rattus|",
  "lymphoma|melanoma|carcinoma|cell line|\\bcells?\\b|tissue|organism|microsomes|",
  "^Unchecked$|^Receptor$|^No relevant target$"
)

raw_target_df <- read_excel(target_path)
cleaned_target_pairs <- raw_target_df %>%
  inner_join(drug_translation, by = "molecule_chembl_id") %>%
  filter(!is.na(target_pref_name), target_pref_name != "") %>%
  mutate(target_clean = trimws(target_pref_name)) %>%
  filter(!grepl(noise_rx_target, target_clean, perl = TRUE)) %>%
  distinct(clean_drug_name, target_clean)

binary_target_df <- cleaned_target_pairs %>%
  mutate(present = 1) %>%
  pivot_wider(names_from = target_clean, values_from = present, values_fill = 0) %>%
  as.data.frame()
rownames(binary_target_df) <- binary_target_df$clean_drug_name
binary_target_matrix <- binary_target_df[, -1]

target_sim_raw <- 1 - as.matrix(proxy::dist(as.matrix(binary_target_matrix), method = "Jaccard"))
target_sim <- matrix(0, n_drugs, n_drugs, dimnames = list(drug_order, drug_order))
common_target_drugs <- intersect(drug_order, rownames(target_sim_raw))
target_sim[common_target_drugs, common_target_drugs] <- target_sim_raw[common_target_drugs, common_target_drugs]
diag(target_sim) <- 1

target_sim_eval <- target_sim
no_target_data  <- setdiff(drug_order, common_target_drugs)
if (length(no_target_data) > 0) {
  target_sim_eval[no_target_data, ] <- NA
  target_sim_eval[, no_target_data] <- NA
}

set.seed(SEED)
final_membership <- build_interchangeable_clusters(phenotype_sim, target_sim_eval)
drug_cluster <- data.frame(drug = names(final_membership),
                           cluster = as.integer(final_membership),
                           stringsAsFactors = FALSE)

Zsrc <- drug_matrix
if (WINSOR_Z > 0) {
  Zsrc[Zsrc >  WINSOR_Z] <-  WINSOR_Z
  Zsrc[Zsrc < -WINSOR_Z] <- -WINSOR_Z
}
Ztr <- Zsrc[cluster_ids, , drop = FALSE]

cl_ids_orig    <- sort(unique(drug_cluster$cluster))
cluster_names  <- paste0("Cluster_", seq_along(cl_ids_orig))
cluster_matrix <- matrix(NA_real_, nrow(Zsrc), length(cl_ids_orig),
                         dimnames = list(rownames(Zsrc), cluster_names))
kept_drugs <- list()

for (i in seq_along(cl_ids_orig)) {
  keep <- intersect(drug_cluster$drug[drug_cluster$cluster == cl_ids_orig[i]], colnames(Zsrc))

  repeat {
    if (length(keep) <= MIN_DRUGS_PER_CLUSTER) break
    loo <- sapply(keep, function(d) {
      others <- setdiff(keep, d)
      cor(Ztr[, d], rowMeans(Ztr[, others, drop = FALSE]))
    })
    worst <- which.min(loo)
    if (is.na(loo[worst]) || loo[worst] >= LOO_COR_MIN) break
    keep <- keep[-worst]
  }

  coh <- if (length(keep) > 0) coherence(drug_matrix[train_ids, keep, drop = FALSE]) else NA_real_
  use_median <- length(keep) > 2 && !is.na(coh) && coh < COHERENCE_THRESHOLD

  cluster_matrix[, i] <- if (length(keep) == 0) {
    NA_real_
  } else if (use_median) {
    apply(Zsrc[, keep, drop = FALSE], 1, median, na.rm = TRUE)
  } else {
    rowMeans(Zsrc[, keep, drop = FALSE])
  }
  kept_drugs[[cluster_names[i]]] <- keep
}

valid_clusters     <- names(kept_drugs)[lengths(kept_drugs) >= MIN_DRUGS_PER_CLUSTER]
cluster_matrix     <- cluster_matrix[, valid_clusters, drop = FALSE]
kept_drugs         <- kept_drugs[valid_clusters]
drug_cluster_names <- colnames(cluster_matrix)
K <- length(drug_cluster_names)
stopifnot(K > 0)

drug_targets_txt <- cleaned_target_pairs %>%
  group_by(clean_drug_name) %>%
  summarise(Targets = paste(sort(unique(target_clean)), collapse = "; "), .groups = "drop")

drug_cluster_long <- do.call(rbind, lapply(names(kept_drugs), function(cl)
  data.frame(Cluster = cl, Drug = kept_drugs[[cl]], stringsAsFactors = FALSE)))
drug_cluster_long <- left_join(drug_cluster_long, drug_targets_txt,
                               by = c("Drug" = "clean_drug_name"))
drug_cluster_long <- drug_cluster_long[!is.na(drug_cluster_long$Cluster), ]
# STEP 3: Clinical covariates, gene expression matrix, cluster targets

s5_sheet <- grep("S5", excel_sheets(xlsx_path), value = TRUE)[1]
clin <- as.data.frame(read_excel(xlsx_path, sheet = s5_sheet))
clin <- clin[!is.na(clin$LabId) & !duplicated(clin$LabId), ]
rownames(clin) <- clin$LabId

to_bin <- function(x) as.integer(tolower(trimws(as.character(x))) %in%
                                   c("positive", "pos", "yes", "y", "true", "1", "mutated", "present"))
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
mut_bin <- function(x) {
  s <- tolower(trimws(as.character(x)))
  as.integer(!is.na(s) & s != "" &
               !grepl("^(negative|neg|no|none|wt|wild|unknown|not tested|not done|na|n/a)\\b", s))
}

cov_list <- list()

first_mut <- which(names(clin) == "FLT3-ITD")
last_mut  <- which(names(clin) == "ZRSR2")
stopifnot(length(first_mut) == 1, length(last_mut) == 1)
for (g in names(clin)[first_mut:last_mut])
  cov_list[[paste0("COV_", g)]] <- mut_bin(clin[[g]])

num_cols <- c(age = "ageAtSpecimenAcquisition", blast_BM = "%.Blasts.in.BM",
              blast_PB = "%.Blasts.in.PB", mono_PB = "%.Monocytes.in.PB", hemoglobin = "Hemoglobin")
for (nm in names(num_cols))
  if (num_cols[[nm]] %in% names(clin)) cov_list[[paste0("COV_", nm)]] <- num(clin[[num_cols[[nm]]]])

for (nm in c("WBC.Count", "Platelet.Count"))
  if (nm %in% names(clin)) cov_list[[paste0("COV_log_", nm)]] <- log1p(pmax(num(clin[[nm]]), 0))

lab_cols <- c("%.Neutrophils.in.PB", "%.Lymphocytes.in.PB", "%.Immature.Granulocytes.in.PB",
              "LDH", "Albumin", "Creatinine", "ALT", "AST", "MCV", "Hematocrit",
              "Total.Protein", "ageAtDiagnosis")
log_cols <- c("LDH", "Creatinine", "ALT", "AST")
for (nm in intersect(lab_cols, names(clin))) {
  v <- num(clin[[nm]])
  if (mean(is.na(v)) > 0.5) next
  if (nm %in% log_cols) v <- log1p(pmax(v, 0))
  cov_list[[paste0("COV_", make.names(nm))]] <- v
}

cov_list[["COV_specimen_PB"]] <- as.integer(grepl("peripheral", tolower(as.character(clin$specimenType))))
cov_list[["COV_female"]]      <- as.integer(tolower(as.character(clin$consensus_sex)) == "female")

for (nm in c("isRelapse", "isDenovo", "isTransformed", "priorMDS", "priorMPN",
             "priorMDSMPN", "priorMalignancyNonMyeloid", "CEBPA_Biallelic"))
  if (nm %in% names(clin)) cov_list[[paste0("COV_", nm)]] <- to_bin(clin[[nm]])

cov_all_raw <- do.call(cbind, cov_list)
rownames(cov_all_raw) <- rownames(clin)

keep_gene <- rowMeans(rna_cpm_all[, train_ids] > MIN_CPM, na.rm = TRUE) >= MIN_FRAC
X_genes   <- t(log2(rna_cpm_all[keep_gene, common_pts, drop = FALSE] + 1))
rm(rna_cpm_all); gc(reset = TRUE)

gene_cols_all <- colnames(X_genes)
is_ensembl    <- mean(grepl("^ENSG", head(gene_cols_all, 200))) > 0.5
id_clean      <- function(x) if (is_ensembl) sub("\\..*$", "", x) else x
keytype       <- if (is_ensembl) "ENSEMBL" else "SYMBOL"

sym_all <- if (is_ensembl) {
  s <- suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db, keys = id_clean(gene_cols_all),
                                              column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first"))
  s <- unname(s); s[is.na(s)] <- gene_cols_all[is.na(s)]; s
} else gene_cols_all
names(sym_all) <- gene_cols_all
id_to_symbol <- function(ids) {
  out <- unname(sym_all[ids]); out[is.na(out)] <- ids[is.na(out)]; out
}

gene_info <- tryCatch(
  suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = id_clean(gene_cols_all),
                                         keytype = keytype, columns = "GENETYPE")),
  error = function(e) NULL)

if (!is.null(gene_info) && "GENETYPE" %in% names(gene_info)) {
  type_map     <- setNames(gene_info$GENETYPE, gene_info[[keytype]])
  gene_types   <- type_map[id_clean(gene_cols_all)]
  keep_protein <- is.na(gene_types) | gene_types == "protein-coding"
  X_genes      <- X_genes[, keep_protein, drop = FALSE]
  sym_all      <- sym_all[colnames(X_genes)]
} else {
  warning("Could not retrieve GENETYPE; keeping all genes.")
}

cov_use <- cov_all_raw[match(common_pts, rownames(cov_all_raw)), , drop = FALSE]
rownames(cov_use) <- common_pts
cov_tr <- cov_use[train_ids, , drop = FALSE]

is_bin   <- apply(cov_tr, 2, function(v) all(v[!is.na(v)] %in% c(0, 1)))
n_pos    <- colSums(cov_tr, na.rm = TRUE)
n_obs    <- colSums(!is.na(cov_tr))
keep_cov <- ifelse(is_bin,
                   n_pos >= MIN_COV_BIN & (n_obs - n_pos) >= MIN_COV_BIN,
                   apply(cov_tr, 2, sd, na.rm = TRUE) > 0)
keep_cov[is.na(keep_cov)] <- FALSE

cov_mat <- as.matrix(cov_use[, keep_cov, drop = FALSE])
for (j in seq_len(ncol(cov_mat))) {
  v_tr  <- cov_mat[train_ids, j]
  fillv <- if (all(v_tr[!is.na(v_tr)] %in% c(0, 1)))
             as.numeric(names(sort(table(v_tr), decreasing = TRUE))[1])
           else median(v_tr, na.rm = TRUE)
  cov_mat[is.na(cov_mat[, j]), j] <- fillv
}

X_all <- cbind(X_genes, cov_mat)

Y_all <- sapply(drug_cluster_names, function(cl) as.numeric(cluster_matrix[common_pts, cl]))
rownames(Y_all) <- common_pts
colnames(Y_all) <- drug_cluster_names

X_train <- X_all[train_ids, , drop = FALSE]
Y_train <- Y_all[train_ids, , drop = FALSE]

# STEP 4: Model fitting functions (EN, XGBoost, RF)

fit_xgb_cv <- function(X_tr, y_tr, cols, params = XGB_PARAMS) {
  tryCatch({
    cols <- intersect(cols, colnames(X_tr))
    if (length(cols) < 2) return(NULL)
    dtr <- xgb.DMatrix(X_tr[, cols, drop = FALSE], label = y_tr)
    cvx <- xgb.cv(params = params, data = dtr, nrounds = 2000, nfold = 3,
                  early_stopping_rounds = 40, verbose = 0)
    best_n <- max(20, which.min(as.data.frame(cvx$evaluation_log)$test_rmse_mean))
    xgb.train(params = params, data = dtr, nrounds = best_n, verbose = 0)
  }, error = function(e) NULL)
}

fit_rf_cv <- function(X_tr, y_tr, cols, ntree = RF_NTREE) {
  tryCatch({
    cols <- intersect(cols, colnames(X_tr))
    if (length(cols) < 2) return(NULL)
    randomForest(x = X_tr[, cols, drop = FALSE], y = y_tr,
                 ntree = ntree, mtry = max(1, floor(sqrt(length(cols)))),
                 nodesize = 5, importance = FALSE)
  }, error = function(e) NULL)
}

select_cluster_features <- function(X_tr, y_tr, seed = 1) {
  set.seed(seed)
  if (!is.null(WINSOR_SD)) {
    m <- mean(y_tr); s <- sd(y_tr)
    y_tr <- pmin(pmax(y_tr, m - WINSOR_SD * s), m + WINSOR_SD * s)
  }
  cov_cols  <- grep("^COV_", colnames(X_tr), value = TRUE)
  gene_cols <- setdiff(colnames(X_tr), cov_cols)

  y_rank <- rank(y_tr)
  X_rank <- apply(X_tr[, gene_cols, drop = FALSE], 2, rank)
  rho    <- suppressWarnings(abs(cor(X_rank, y_rank)))[, 1]
  rho[is.na(rho)] <- 0
  gene_keep <- names(sort(rho, decreasing = TRUE))[seq_len(min(N_VAR_GENES, length(rho)))]

  gene_sd   <- apply(X_tr[, gene_keep, drop = FALSE], 2, sd, na.rm = TRUE)
  gene_keep <- gene_keep[gene_sd > 0]

  feats   <- c(gene_keep, cov_cols)
  X_en    <- X_tr[, feats, drop = FALSE]
  foldid  <- sample(rep(seq_len(5), length.out = nrow(X_en)))
  en_fits <- lapply(ALPHA_GRID, function(a)
    cv.glmnet(X_en, y_tr, alpha = a, foldid = foldid, standardize = TRUE))
  best_i  <- which.min(sapply(en_fits, function(f) min(f$cvm)))
  en_fit  <- en_fits[[best_i]]

  beta   <- as.matrix(coef(en_fit, s = "lambda.min"))[-1, 1]
  beta   <- beta[beta != 0]
  en_sel <- names(sort(abs(beta), decreasing = TRUE))
  if (length(en_sel) < 20) {
    r <- suppressWarnings(abs(cor(X_en, y_tr)))[, 1]; r[is.na(r)] <- 0
    en_sel <- names(sort(r, decreasing = TRUE))[1:50]
  }
  en_sel <- head(en_sel, XGB_MAX_GENES)
  rf_sel <- head(c(en_sel, cov_cols), RF_MAX_GENES + length(cov_cols))

  list(en = en_fit, alpha = ALPHA_GRID[best_i], feats = feats,
       en_genes = setdiff(names(beta), cov_cols),
       xgb_genes = en_sel, rf_genes = rf_sel)
}

fit_cluster_models <- function(X_tr, y_tr, seed = 1, xgb_params = XGB_PARAMS) {
  sel   <- select_cluster_features(X_tr, y_tr, seed = seed)
  xgb_m <- fit_xgb_cv(X_tr, y_tr, sel$xgb_genes, params = xgb_params)
  rf_m  <- if (USE_RF) fit_rf_cv(X_tr, y_tr, sel$rf_genes) else NULL
  c(sel, list(xgb = xgb_m, xgb_failed = is.null(xgb_m),
              rf = rf_m, rf_failed = is.null(rf_m)))
}

predict_cluster_models <- function(fit, X_new, w = NULL) {
  feats_en <- intersect(fit$feats, colnames(X_new))
  p_en <- as.numeric(predict(fit$en, newx = X_new[, feats_en, drop = FALSE], s = "lambda.min"))

  xgb_genes_ok <- intersect(fit$xgb_genes, colnames(X_new))
  p_xgb <- if (is.null(fit$xgb) || length(xgb_genes_ok) < 2) p_en else
    as.numeric(predict(fit$xgb, xgb.DMatrix(X_new[, xgb_genes_ok, drop = FALSE])))

  out <- data.frame(EN = p_en, XGB = p_xgb, ENS = NA_real_, RF = NA_real_)

  if (isTRUE(USE_RF) && !is.null(fit$rf)) {
    rf_genes_ok <- intersect(fit$rf_genes, colnames(X_new))
    p_rf <- if (length(rf_genes_ok) < 2) p_en else
      as.numeric(predict(fit$rf, X_new[, rf_genes_ok, drop = FALSE]))
    out$RF <- p_rf
    if (is.null(w)) w <- c(EN = 1/3, XGB = 1/3, RF = 1/3)
    out$ENS <- w[["EN"]] * p_en + w[["XGB"]] * p_xgb + w[["RF"]] * p_rf
  } else {
    if (is.null(w)) w <- c(EN = 0.7, XGB = 0.3)
    out$ENS <- w[["EN"]] * p_en + w[["XGB"]] * p_xgb
  }
  out
}

# STEP 5: Repeated CV on training set, NNLS stacking

n_tr <- nrow(X_train)
folds_list <- lapply(seq_len(N_REPEATS), function(r) {
  set.seed(1000 + r)
  createFolds(seq_len(n_tr), k = N_OUTER_FOLDS)
})
tasks   <- expand.grid(cluster = drug_cluster_names, rep = seq_len(N_REPEATS),
                       fold = seq_len(N_OUTER_FOLDS), stringsAsFactors = FALSE)
n_tasks <- nrow(tasks)

N_CORES <- max(1, min(parallel::detectCores() - 1, 8))
par_cl  <- parallel::makeCluster(N_CORES)
doParallel::registerDoParallel(par_cl)

export_objs <- c("XGB_PARAMS", "ALPHA_GRID", "N_VAR_GENES", "XGB_MAX_GENES", "RF_MAX_GENES",
                 "RF_NTREE", "WINSOR_SD", "USE_RF", "SEED",
                 "fit_xgb_cv", "fit_rf_cv", "select_cluster_features",
                 "fit_cluster_models", "predict_cluster_models")

res_all <- foreach(i = seq_len(n_tasks), .packages = c("glmnet", "xgboost", "randomForest"),
                   .export = export_objs) %dopar% {
  set.seed(SEED + i)
  cl  <- tasks$cluster[i]; r <- tasks$rep[i]; k <- tasks$fold[i]
  y   <- Y_train[, cl]
  te  <- folds_list[[r]][[k]]
  tr  <- setdiff(seq_len(nrow(X_train)), te)
  fit <- fit_cluster_models(X_train[tr, , drop = FALSE], y[tr], seed = r * 100 + k)
  pr  <- predict_cluster_models(fit, X_train[te, , drop = FALSE])
  list(pred = data.frame(Cluster = cl, Repeat = r, Fold = k, y = as.numeric(y[te]),
                         base = mean(y[tr]), pr, stringsAsFactors = FALSE),
       genes = fit$en_genes, xgb_failed = fit$xgb_failed, rf_failed = fit$rf_failed)
}
parallel::stopCluster(par_cl)
registerDoSEQ()

pred_df <- do.call(rbind, lapply(res_all, `[[`, "pred"))
nested_selected_genes <- lapply(setNames(drug_cluster_names, drug_cluster_names), function(cl)
  unlist(lapply(res_all[tasks$cluster == cl], `[[`, "genes")))

model_cols <- c("EN", "XGB", if (USE_RF) "RF")
weights_df <- do.call(rbind, lapply(drug_cluster_names, function(cl) {
  d <- pred_df[pred_df$Cluster == cl, ]
  if (nrow(d) < 10) {
    w <- setNames(rep(1 / length(model_cols), length(model_cols)), model_cols)
    return(data.frame(Cluster = cl, t(w), stringsAsFactors = FALSE))
  }
  X  <- as.matrix(d[, model_cols]); y <- d$y
  ok <- complete.cases(X) & is.finite(y)
  fit_nnls <- tryCatch(nnls(X[ok, , drop = FALSE], y[ok]), error = function(e) NULL)
  w <- if (!is.null(fit_nnls)) as.numeric(coef(fit_nnls)) else rep(1, length(model_cols))
  if (sum(w) == 0 || any(!is.finite(w))) w <- rep(1, length(model_cols))
  w <- w / sum(w)
  names(w) <- model_cols
  data.frame(Cluster = cl, t(w), stringsAsFactors = FALSE)
}))

for (cl in drug_cluster_names) {
  w_row <- as.numeric(weights_df[weights_df$Cluster == cl, model_cols])
  idx   <- pred_df$Cluster == cl
  pred_df$ENS[idx] <- as.numeric(as.matrix(pred_df[idx, model_cols]) %*% w_row)
}

cv_rows <- list()
for (cl in drug_cluster_names) for (r in seq_len(N_REPEATS)) {
  d <- pred_df[pred_df$Cluster == cl & pred_df$Repeat == r, ]
  for (m in c("EN", "XGB", "RF", "ENS"))
    cv_rows[[length(cv_rows) + 1]] <- cbind(Cluster = cl, Repeat = r, Model = m,
                                            calc_metrics(d$y, d[[m]], d$base))
}
nested_cv_results <- do.call(rbind, cv_rows)
perf_cv <- aggregate(cbind(R2, RMSE, MAE, Pearson, Spearman) ~ Cluster + Model,
                     data = nested_cv_results, FUN = mean, na.action = na.pass)
perf_cv$R2_sd <- aggregate(R2 ~ Cluster + Model, data = nested_cv_results,
                           FUN = sd, na.action = na.pass)$R2

weak_clusters <- perf_cv$Cluster[perf_cv$Model == "ENS" & perf_cv$R2 < MIN_R2_KEEP]
if (length(weak_clusters) > 0) {
  valid_clusters     <- setdiff(drug_cluster_names, weak_clusters)
  old_names          <- valid_clusters[order(cl_num(valid_clusters))]
  new_names          <- paste0("Cluster_", seq_along(old_names))
  name_map           <- setNames(new_names, old_names)

  drug_cluster_names <- new_names
  K                  <- length(new_names)

  Y_all   <- Y_all[, old_names, drop = FALSE];   colnames(Y_all)   <- new_names
  Y_train <- Y_train[, old_names, drop = FALSE]; colnames(Y_train) <- new_names

  cluster_matrix <- cluster_matrix[, old_names, drop = FALSE]; colnames(cluster_matrix) <- new_names
  kept_drugs     <- kept_drugs[old_names];                     names(kept_drugs) <- new_names

  pred_df$Cluster   <- name_map[pred_df$Cluster]
  weights_df        <- weights_df[weights_df$Cluster %in% old_names, ]
  weights_df$Cluster <- name_map[weights_df$Cluster]
  weights_df        <- weights_df[order(cl_num(weights_df$Cluster)), ]

  nested_cv_results$Cluster <- name_map[nested_cv_results$Cluster]
  nested_cv_results <- nested_cv_results[nested_cv_results$Cluster %in% new_names, ]
  perf_cv           <- perf_cv[perf_cv$Cluster %in% names(name_map), ]
  perf_cv$Cluster   <- name_map[perf_cv$Cluster]

  drug_cluster_long <- do.call(rbind, lapply(new_names, function(nm)
    data.frame(Cluster = nm, Drug = kept_drugs[[nm]], stringsAsFactors = FALSE))) %>%
    left_join(drug_targets_txt, by = c("Drug" = "clean_drug_name"))

  nested_selected_genes <- setNames(nested_selected_genes[old_names], new_names)
}

# STEP 6: Final model fitting, evaluation on test (20%) and holdout (10%)

trained_final_models <- list()
for (cl in drug_cluster_names) {
  fit_final <- fit_cluster_models(X_train, Y_train[, cl], seed = 2026, xgb_params = XGB_PARAMS_FINAL)
  trained_final_models[[cl]] <- list(
    fit = fit_final,
    w   = as.numeric(weights_df[weights_df$Cluster == cl, model_cols])
  )
}

eval_split <- function(ids) {
  rows <- list(); preds <- list()
  for (cl in drug_cluster_names) {
    pr   <- predict_cluster_models(trained_final_models[[cl]]$fit, X_all[ids, , drop = FALSE],
                                   w = trained_final_models[[cl]]$w)
    y    <- as.numeric(Y_all[ids, cl])
    base <- mean(Y_all[train_ids, cl])
    for (m in c("EN", "XGB", "RF", "ENS")) {
      p <- pr[[m]]
      if (is.null(p) || all(is.na(p))) next
      mt <- calc_metrics(y, p, base)
      if (m == "ENS") {
        ci <- boot_r2_ci(y, p, base)
        mt$R2_CI_low <- ci[[1]]; mt$R2_CI_high <- ci[[2]]
      } else {
        mt$R2_CI_low <- NA; mt$R2_CI_high <- NA
      }
      rows[[length(rows) + 1]] <- cbind(Cluster = cl, Model = m, mt)
    }
    preds[[cl]] <- data.frame(Patient = ids, Cluster = cl, Observed = y, pr, row.names = NULL)
  }
  list(metrics = do.call(rbind, rows), preds = do.call(rbind, preds))
}

res_test <- eval_split(test_ids)
res_hold <- eval_split(holdout_ids)

patient_mean_baseline <- function(pred_df, train_ids, Y_all) {
  global_train_mean <- mean(rowMeans(Y_all[train_ids, , drop = FALSE], na.rm = TRUE), na.rm = TRUE)
  pred_wide <- pred_df %>%
    select(Patient, Cluster, Observed) %>%
    pivot_wider(names_from = Cluster, values_from = Observed)
  sapply(setdiff(names(pred_wide), "Patient"), function(cl) {
    obs <- pred_wide[[cl]]
    pm  <- rep(global_train_mean, length(obs))
    ok  <- !is.na(obs)
    1 - sum((obs[ok] - pm[ok])^2) / sum((obs[ok] - mean(obs[ok]))^2)
  })
}
baseline_test <- patient_mean_baseline(res_test$preds, train_ids, Y_all)
baseline_hold <- patient_mean_baseline(res_hold$preds, train_ids, Y_all)

perf_test_ens <- res_test$metrics[res_test$metrics$Model == "ENS", ]
perf_hold_ens <- res_hold$metrics[res_hold$metrics$Model == "ENS", ]
perf_cv_ens   <- perf_cv[perf_cv$Model == "ENS", ]

reliability <- data.frame(
  Cluster          = drug_cluster_names,
  N_Drugs          = lengths(kept_drugs[drug_cluster_names]),
  CV_R2            = perf_cv_ens$R2[match(drug_cluster_names, perf_cv_ens$Cluster)],
  Test_R2          = perf_test_ens$R2[match(drug_cluster_names, perf_test_ens$Cluster)],
  Holdout_R2       = perf_hold_ens$R2[match(drug_cluster_names, perf_hold_ens$Cluster)],
  Baseline_Test    = baseline_test[drug_cluster_names],
  Baseline_Holdout = baseline_hold[drug_cluster_names],
  stringsAsFactors = FALSE
)
reliability$Reliability_Tier <- ifelse(reliability$CV_R2 >= TIER_HIGH, "High", "Moderate")
reliability$Test_Confirms    <- !is.na(reliability$Test_R2)    & reliability$Test_R2    > 0
reliability$Holdout_Confirms <- !is.na(reliability$Holdout_R2) & reliability$Holdout_R2 > 0

# STEP 7: Feature importance (EN + XGBoost SHAP + RF) and hub genes

shap_contrib <- function(model, X) {
  dm <- xgb.DMatrix(X)
  sc <- tryCatch(predict(model, dm, predcontrib = TRUE),
                 error = function(e) predict(model, dm, type = "contrib"))
  sc <- as.matrix(sc)
  sc <- if ("BIAS" %in% colnames(sc)) sc[, colnames(sc) != "BIAS", drop = FALSE]
        else sc[, -ncol(sc), drop = FALSE]
  if (is.null(colnames(sc))) colnames(sc) <- colnames(X)
  rownames(sc) <- rownames(X)
  sc
}

getv <- function(v, f) {
  o <- if (length(v)) v[f] else rep(NA_real_, length(f))
  o[is.na(o)] <- 0
  as.numeric(o)
}

all_imp_list <- list()
for (cl in drug_cluster_names) {
  fit <- trained_final_models[[cl]]$fit
  w   <- setNames(trained_final_models[[cl]]$w, model_cols)

  beta   <- as.matrix(coef(fit$en, s = "lambda.min"))[-1, 1]
  beta   <- beta[beta != 0]
  en_imp <- if (length(beta)) abs(beta) * apply(X_train[, names(beta), drop = FALSE], 2, sd) else numeric(0)

  sh_x <- numeric(0)
  if (!is.null(fit$xgb)) {
    S_x  <- shap_contrib(fit$xgb, X_train[, fit$xgb_genes, drop = FALSE])
    sh_x <- colMeans(abs(S_x))
  }

  rf_imp <- numeric(0)
  if (isTRUE(USE_RF) && !is.null(fit$rf)) {
    rf_imp <- fit$rf$importance[, 1]
    names(rf_imp) <- rownames(fit$rf$importance)
    rf_imp <- rf_imp[rf_imp > 0]
  }

  feats <- unique(c(names(en_imp), names(sh_x), names(rf_imp)))
  imp <- data.frame(
    Feature_ID        = feats,
    Type              = ifelse(grepl("^COV_", feats), "Covariate", "Gene"),
    EN_Std_Coef       = getv(en_imp, feats),
    Mean_Abs_SHAP_XGB = getv(sh_x, feats),
    RF_Importance     = getv(rf_imp, feats),
    stringsAsFactors  = FALSE
  )

  nrm <- function(x) ave(x, imp$Type, FUN = function(z) z / max(z, 1e-12))
  imp$Norm_EN       <- nrm(imp$EN_Std_Coef)
  imp$Norm_SHAP_XGB <- nrm(imp$Mean_Abs_SHAP_XGB)
  imp$Norm_RF       <- nrm(imp$RF_Importance)
  imp$Norm_RF[is.na(imp$Norm_RF)] <- 0

  w_en  <- if ("EN"  %in% names(w)) w[["EN"]]  else 0
  w_xgb <- if ("XGB" %in% names(w)) w[["XGB"]] else 0
  w_rf  <- if ("RF"  %in% names(w)) w[["RF"]]  else 0
  if (sum(c(w_en, w_xgb, w_rf)) == 0) w_en <- 1
  imp$ENS_Importance <- w_en * imp$Norm_EN + w_xgb * imp$Norm_SHAP_XGB + w_rf * imp$Norm_RF

  imp$Symbol <- ifelse(imp$Type == "Covariate", imp$Feature_ID, id_to_symbol(imp$Feature_ID))
  imp$Marginal_Spearman <- ifelse(imp$Type == "Gene",
    suppressWarnings(sapply(imp$Feature_ID, function(f)
      cor(X_all[train_ids, f], Y_train[, cl], method = "spearman"))), NA)
  imp$Marginal_Direction <- ifelse(is.na(imp$Marginal_Spearman), NA,
    ifelse(imp$Marginal_Spearman > 0, "High expression ~ higher AUC (resistant)",
                                      "High expression ~ lower AUC (sensitive)"))

  imp <- imp[order(-imp$ENS_Importance), ]
  imp$Rank_Overall <- seq_len(nrow(imp))
  imp$Cluster      <- cl
  all_imp_list[[cl]] <- imp
}

top15_long <- do.call(rbind, lapply(all_imp_list, function(d) {
  g <- head(d[d$Type == "Gene", ], N_TOP_PER_CLUSTER)
  if (nrow(g) == 0) return(NULL)
  g$Rank <- seq_len(nrow(g))
  g
}))

gene_union <- unique(unlist(lapply(all_imp_list, function(d) d$Feature_ID[d$Type == "Gene"])))
imp_mat <- vapply(drug_cluster_names, function(cl) {
  d <- all_imp_list[[cl]]
  v <- d$ENS_Importance[match(gene_union, d$Feature_ID)]
  v[is.na(v)] <- 0
  v
}, numeric(length(gene_union)))
imp_mat <- matrix(imp_mat, nrow = length(gene_union),
                  dimnames = list(gene_union, drug_cluster_names))

cor_mat <- suppressWarnings(cor(X_all[train_ids, gene_union, drop = FALSE], Y_train, method = "spearman"))
cor_mat[is.na(cor_mat)] <- 0

cv_r2 <- perf_cv_ens$R2; names(cv_r2) <- perf_cv_ens$Cluster
w_rel <- pmax(cv_r2[drug_cluster_names], 0); w_rel[is.na(w_rel)] <- 0
rel_score <- if (sum(w_rel) > 0) as.numeric(imp_mat %*% w_rel) / sum(w_rel) else rep(NA_real_, length(gene_union))

n_present     <- rowSums(imp_mat > 0)
mean_marginal <- ifelse(n_present > 0, rowSums(cor_mat * (imp_mat > 0)) / pmax(n_present, 1), NA_real_)

overall_shap <- data.frame(
  Feature_ID                 = gene_union,
  Symbol                     = id_to_symbol(gene_union),
  Overall_Score              = rowMeans(imp_mat),
  Reliability_Weighted_Score = rel_score,
  N_Clusters_Selected        = n_present,
  Best_Cluster               = colnames(imp_mat)[max.col(imp_mat, ties.method = "first")],
  Mean_Marginal_Spearman     = mean_marginal,
  stringsAsFactors = FALSE
)
overall_shap$Type <- ifelse(overall_shap$N_Clusters_Selected >= 2,
                            "Shared (multi-cluster)", "Cluster-specific")
overall_shap <- overall_shap[order(-overall_shap$Overall_Score), ]
overall_shap$Rank <- seq_len(nrow(overall_shap))
hub100 <- head(overall_shap, N_HUB_GENES)

# STEP 8: Protein-protein interaction network (STRING) from hub genes

hub_syms <- unique(hub100$Symbol[!grepl("^ENSG", hub100$Symbol)])

get_string_network <- function(symbols, score = STRING_SCORE, species = 9606, batch = 50) {
  chunks  <- split(symbols, ceiling(seq_along(symbols) / batch))
  all_net <- list()
  for (ch in chunks) {
    ids <- paste(ch, collapse = "%0d")
    res <- tryCatch(
      httr::POST("https://string-db.org/api/tsv/network",
                 body = list(identifiers = ids, species = as.character(species),
                             required_score = as.character(score),
                             caller_identity = "beataml_pipeline"),
                 encode = "form", httr::timeout(60)),
      error = function(e) NULL)
    if (!is.null(res) && httr::status_code(res) == 200) {
      txt <- httr::content(res, as = "text", encoding = "UTF-8")
      df  <- tryCatch(read.delim(text = txt, stringsAsFactors = FALSE), error = function(e) NULL)
      if (!is.null(df) && nrow(df) > 0) all_net[[length(all_net) + 1]] <- df
    }
  }
  if (!length(all_net)) return(NULL)
  do.call(rbind, all_net)
}

string_net <- get_string_network(hub_syms)
if (!is.null(string_net) && nrow(string_net) > 0) {
  ppi_edges <- string_net %>%
    transmute(Source = preferredName_A, Target = preferredName_B, Score = score) %>%
    mutate(k = paste(pmin(Source, Target), pmax(Source, Target))) %>%
    distinct(k, .keep_all = TRUE) %>%
    select(-k)
  ppi_degree <- table(c(ppi_edges$Source, ppi_edges$Target))
  ppi_nodes  <- hub100 %>%
    transmute(Symbol, Rank, Overall_Score, N_Clusters_Selected, Best_Cluster) %>%
    mutate(PPI_Degree = as.integer(ppi_degree[Symbol]),
           PPI_Degree = ifelse(is.na(PPI_Degree), 0L, PPI_Degree)) %>%
    arrange(desc(PPI_Degree))
} else {
  warning("Could not retrieve network from STRING.")
  ppi_edges <- data.frame(); ppi_nodes <- data.frame()
}

# STEP 9: Enrichment (GO-BP, KEGG, Hallmark ORA) and Hallmark GSEA

hallmark_sets <- tryCatch(msigdbr(species = "Homo sapiens", collection = "H"),
                          error = function(e) NULL)
id_col <- if (is_ensembl) "ensembl_gene" else "gene_symbol"
hallmark_list <- NULL
if (!is.null(hallmark_sets)) {
  hallmark_list <- split(hallmark_sets[[id_col]], hallmark_sets$gs_name)
  hallmark_list <- lapply(hallmark_list, function(g) unique(g[!is.na(g) & g != ""]))
  hallmark_list <- hallmark_list[lengths(hallmark_list) > 0]
}

from_type <- if (is_ensembl) "ENSEMBL" else "SYMBOL"
to_entrez <- function(ids, min_ok = 3) {
  g <- unique(id_clean(ids))
  g <- g[!is.na(g) & nzchar(g)]
  if (is_ensembl) g <- g[grepl("^ENSG", g)]
  if (length(g) == 0) return(character(0))
  conv <- tryCatch(suppressWarnings(suppressMessages(
    bitr(g, fromType = from_type, toType = "ENTREZID", OrgDb = org.Hs.eg.db))),
    error = function(e) NULL)
  if (is.null(conv) || nrow(conv) == 0) return(character(0))
  out <- unique(conv$ENTREZID)
  out <- out[!is.na(out) & nzchar(out)]
  if (length(out) < min_ok) character(0) else out
}

universe_entrez <- to_entrez(gene_cols_all, min_ok = 10)
universe_ids    <- unique(id_clean(gene_cols_all))

keep_terms <- function(obj) {
  if (is.null(obj)) return(NULL)
  r <- obj@result
  r <- r[r$pvalue < P_NOMINAL & r$Count >= MIN_TERM_COUNT, , drop = FALSE]
  if (!nrow(r)) return(NULL)
  obj@result <- r
  obj
}

enrich_df <- function(obj, set, db) {
  if (is.null(obj)) return(NULL)
  df <- as.data.frame(obj)
  k <- as.numeric(sub("/.*", "", df$GeneRatio)); n <- as.numeric(sub(".*/", "", df$GeneRatio))
  M <- as.numeric(sub("/.*", "", df$BgRatio));   N <- as.numeric(sub(".*/", "", df$BgRatio))
  df$RichFactor       <- k / M
  df$FoldEnrichment   <- (k / n) / (M / N)
  df$minus_log10_padj <- -log10(df$p.adjust)
  df$Set      <- set
  df$Database <- db
  df
}

run_go <- function(ent) {
  if (length(ent) < 3) return(NULL)
  ego <- tryCatch(enrichGO(gene = ent, universe = universe_entrez, OrgDb = org.Hs.eg.db,
                           ont = "BP", pAdjustMethod = "BH",
                           pvalueCutoff = 1, qvalueCutoff = 1, readable = TRUE),
                  error = function(e) NULL)
  ego <- keep_terms(ego)
  if (!is.null(ego)) ego <- tryCatch(simplify(ego, cutoff = 0.6, by = "p.adjust",
                                              select_fun = min), error = function(e) ego)
  ego
}

run_kegg <- function(ent) {
  if (length(ent) < 5 || any(grepl("^ENSG", ent)) || length(universe_entrez) < 10) return(NULL)
  ek <- tryCatch(enrichKEGG(gene = ent, universe = universe_entrez, organism = "hsa",
                            pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1),
                 error = function(e) NULL)
  ek <- keep_terms(ek)
  if (!is.null(ek)) ek <- tryCatch(setReadable(ek, org.Hs.eg.db, "ENTREZID"), error = function(e) ek)
  ek
}

run_hallmark <- function(ids) {
  if (is.null(hallmark_list)) return(NULL)
  t2g <- data.frame(term = rep(names(hallmark_list), lengths(hallmark_list)),
                    gene = unlist(hallmark_list))
  eh <- tryCatch(enricher(gene = unique(id_clean(ids)), universe = universe_ids,
                          TERM2GENE = t2g, pAdjustMethod = "BH",
                          pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = 5),
                 error = function(e) NULL)
  keep_terms(eh)
}

gene_sets <- c(list(Hub100 = hub100$Feature_ID),
               split(top15_long$Feature_ID, top15_long$Cluster))

enrich_objs <- list(GO_BP = list(), KEGG = list(), Hallmark = list())
enrich_tabs <- list(GO_BP = list(), KEGG = list(), Hallmark = list())
for (s in names(gene_sets)) {
  ent <- to_entrez(gene_sets[[s]])
  enrich_objs$GO_BP[[s]]    <- run_go(ent)
  enrich_tabs$GO_BP[[s]]    <- enrich_df(enrich_objs$GO_BP[[s]], s, "GO_BP")
  enrich_objs$KEGG[[s]]     <- run_kegg(ent)
  enrich_tabs$KEGG[[s]]     <- enrich_df(enrich_objs$KEGG[[s]], s, "KEGG")
  enrich_objs$Hallmark[[s]] <- run_hallmark(gene_sets[[s]])
  enrich_tabs$Hallmark[[s]] <- enrich_df(enrich_objs$Hallmark[[s]], s, "Hallmark")
}

gsea_results <- list()
if (!is.null(hallmark_list)) {
  gene_ids_use <- id_clean(gene_cols_all)
  keep_id      <- !duplicated(gene_ids_use)
  G    <- X_genes[train_ids, , drop = FALSE]
  zov  <- overall_resp[train_ids]
  zc   <- zov - mean(zov)
  Gc   <- sweep(G, 2, colMeans(G))
  Gres <- Gc - zc %*% t(crossprod(Gc, zc) / sum(zc^2))

  partial_rank <- function(y) {
    ry <- residuals(lm(y ~ zov))
    r  <- suppressWarnings(as.numeric(cor(Gres, ry)))
    r[is.na(r)] <- 0
    names(r) <- gene_ids_use
    sort(r[keep_id], decreasing = TRUE)
  }

  for (cl in drug_cluster_names) {
    ranks <- partial_rank(as.numeric(cluster_matrix[train_ids, cl]))
    set.seed(SEED)
    fr <- tryCatch(as.data.frame(fgsea(pathways = hallmark_list, stats = ranks,
                                       minSize = 15, maxSize = 500, eps = 0, nproc = 1)),
                   error = function(e) NULL)
    if (is.null(fr) || nrow(fr) == 0) next
    fr$Cluster <- cl
    gsea_results[[cl]] <- fr[order(fr$padj), setdiff(names(fr), "leadingEdge")]
  }
}

# STEP 10: Target overlap between clusters (pharmacodynamic DDI proxy)

aml_targets_rx <- paste0(
  "(?i)\\bFLT3\\b|\\bKIT\\b|Kit$|mast/stem cell growth factor receptor|\\bJAK[123]\\b|\\bTYK2\\b|\\bBTK\\b|",
  "tyrosine-protein kinase (JAK|BTK)|\\bBCL-?2\\b|apoptosis regulator Bcl-2|isocitrate dehydrogenase|",
  "histone deacetylase|\\bHDAC|mitogen-activated protein kinase kinase|\\bMEK|\\bMAP2K|",
  "phosphatidylinositol|\\bPIK3|\\bAKT|RAC-alpha serine/threonine|mTOR|\\bMTOR\\b|proteasome|\\bPSMB"
)
pk_targets_rx <- paste0(
  "(?i)cytochrome P450|\\bCYP[0-9]|\\bABCG2\\b|\\bABCB1\\b|P-glycoprotein|multidrug resistance|",
  "ATP-binding cassette|\\bhERG\\b|potassium voltage-gated channel subfamily H member 2"
)

ddi_pairs   <- cleaned_target_pairs %>% filter(clean_drug_name %in% drug_order)
tfreq       <- table(ddi_pairs$target_clean)
promiscuous <- names(tfreq)[tfreq > MAX_DRUG_FREQ]
ddi_pairs_f <- ddi_pairs %>% filter(!target_clean %in% promiscuous)
tset        <- split(ddi_pairs_f$target_clean, ddi_pairs_f$clean_drug_name)
cl_drugs    <- split(drug_cluster_long$Drug, drug_cluster_long$Cluster)[drug_cluster_names]

ddi_label <- function(sc, n_elig) {
  if (is.na(sc) || n_elig == 0) return("NO_TARGET_DATA")
  if (sc == 0) return("NONE")
  if (sc < DDI_MOD) "LOW" else if (sc < DDI_HIGH) "MODERATE" else "HIGH"
}

cluster_pair_ddi <- function(A, B) {
  dA <- intersect(cl_drugs[[A]], names(tset))
  dB <- intersect(cl_drugs[[B]], names(tset))
  n_elig <- length(dA) * length(dB)
  ov <- 0; shared <- character(0)
  for (a in dA) for (b in dB) {
    s <- intersect(tset[[a]], tset[[b]])
    if (length(s) > 0) { ov <- ov + 1; shared <- c(shared, s) }
  }
  sc    <- if (n_elig == 0) NA_real_ else ov / n_elig
  top_t <- if (length(shared)) names(sort(table(shared), decreasing = TRUE)) else character(0)
  data.frame(Cluster_A = A, Cluster_B = B, Target_Overlap_Score = sc,
             N_Elig = n_elig, N_Overlap = ov, Label = ddi_label(sc, n_elig),
             Has_AML_Relevant_Target   = any(grepl(aml_targets_rx, top_t, perl = TRUE)),
             Has_PK_Transporter_Target = any(grepl(pk_targets_rx,  top_t, perl = TRUE)),
             Shared_Targets_Top = paste(head(top_t, 5), collapse = "; "),
             stringsAsFactors = FALSE)
}

ddi_long <- NULL
if (K >= 2) {
  ddi_long <- do.call(rbind, lapply(seq_len(K - 1), function(i)
    do.call(rbind, lapply((i + 1):K, function(j)
      cluster_pair_ddi(drug_cluster_names[i], drug_cluster_names[j])))))
}

# STEP 11: Cluster stability and permutation validation

set.seed(SEED)
split_memb <- vector("list", STAB_N_SPLIT)
for (s in seq_len(STAB_N_SPLIT)) {
  idx <- sample(cluster_ids)
  h   <- floor(length(idx) / 2)
  mk  <- function(ids) {
    ps <- cor(drug_matrix[ids, ], use = "pairwise.complete.obs")
    diag(ps) <- 1
    ps[is.na(ps)] <- 0
    build_interchangeable_clusters(ps, target_sim_eval, n_perm_search = STAB_NPERM)[drug_order]
  }
  split_memb[[s]] <- list(A = mk(idx[1:h]), B = mk(idx[(h + 1):length(idx)]))
}

cluster_stab <- sapply(drug_cluster_names, function(cl) {
  d <- kept_drugs[[cl]]
  if (length(d) < 2) return(NA_real_)
  pr <- combn(d, 2)
  mean(sapply(split_memb, function(m)
    mean(apply(pr, 2, function(p) unname(m$A[p[1]] == m$A[p[2]] && m$B[p[1]] == m$B[p[2]])))))
})

stab_df <- data.frame(
  Cluster              = drug_cluster_names,
  N_Drugs              = lengths(kept_drugs[drug_cluster_names]),
  Split_Half_Stability = round(cluster_stab, 3),
  Pass_Threshold       = cluster_stab >= STAB_MIN,
  stringsAsFactors     = FALSE
)

valid_pheno_all  <- drug_order[drug_order %in% rownames(phenotype_sim)]
valid_target_all <- drug_order[drug_order %in% rownames(target_sim_eval)]
valid_target_all <- setdiff(valid_target_all,
  rownames(target_sim_eval)[rowSums(is.na(target_sim_eval)) > 0])

perm_summary <- do.call(rbind, lapply(drug_cluster_names, function(cl) {
  d  <- kept_drugs[[cl]]
  pt <- permutation_test_similarity(phenotype_sim,   d, drug_order, STAB_NPERM, valid_pheno_all)
  tt <- permutation_test_similarity(target_sim_eval, d, drug_order, STAB_NPERM, valid_target_all)
  data.frame(Cluster = cl, N_Drugs = length(d),
             Mean_Phenotype_Sim  = pt$obs_mean, Pheno_Perm_pvalue = pt$p_value,
             Mean_Target_Jaccard = tt$obs_mean, Target_Perm_pvalue = tt$p_value,
             Target_Overlap_Rate = target_overlap_rate(d, binary_target_matrix),
             stringsAsFactors = FALSE)
}))
perm_summary$Pheno_Perm_pvalue_FDR  <- p.adjust(perm_summary$Pheno_Perm_pvalue,  "BH")
perm_summary$Target_Perm_pvalue_FDR <- p.adjust(perm_summary$Target_Perm_pvalue, "BH")

sanity <- do.call(rbind, lapply(drug_cluster_names, function(cl) {
  d            <- kept_drugs[[cl]]
  targets_list <- drug_targets_txt$Targets[match(d, drug_targets_txt$clean_drug_name)]
  all_targets  <- unique(unlist(strsplit(targets_list[!is.na(targets_list)], "; ")))
  data.frame(Cluster = cl, N_Drugs = length(d), Drugs = paste(d, collapse = "; "),
             N_Unique_Targets = length(all_targets),
             Has_AML_Target   = any(grepl(aml_targets_rx, all_targets, perl = TRUE)),
             stringsAsFactors = FALSE)
}))