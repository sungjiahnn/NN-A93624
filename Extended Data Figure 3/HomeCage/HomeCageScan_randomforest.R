rm(list=ls()) # clears the environment
if (!require("pacman")) install.packages("pacman")
pacman::p_load(pzfx,readxl,stats,rstatix,magrittr,ggpubr,ggsci,patchwork,caret,
               RColorBrewer, lubridate, data.table,ggplotify,ComplexHeatmap,tidyverse)
ncores = parallel::detectCores()/2
# set to the folder with the *_homescan.xlsx files and meta_Master_HomeScan.xlsx
data.dir <- "."
setwd(data.dir)

### Set Parameters !!!! ################################################
ztg <- 7*60*60
myBin = '5 min' # hour min
######################################################################

fileLst <- list.files(pattern = "_homescan", full.names = TRUE)
print(fileLst)
#file=fileLst[3]

infoLst <- lapply(fileLst, function(x) read_excel(x, sheet = "HCSInfo", skip = 6, .name_repair = "universal"))
dataLst <- lapply(fileLst, function(x) read_excel(x, sheet = "HCSGrpBinBoutsDuration", skip = 6, .name_repair = "universal"))


meta <- read_excel("meta_Master_HomeScan.xlsx") 
meta %<>% mutate(HomeCageScan.ID = gsub(" +","",HomeCageScan.ID),
                 date.of.trial = as.POSIXct(date.of.trial, format = "%Y-%m-%d"),
                 ui = paste(format(date.of.trial, "%d%m%y"),HomeCageScan.ID,sep="_")
)

# male Use column for duplicate exclusion
meta <- meta %>%
  mutate(Use = TRUE)

# remove noisy sessions - these two mice were taken again, we use later one with better detection param
meta <- meta %>%
  mutate(
    Use = case_when(
      ui %in% c("230426_Trial2", "230426_Trial3") ~ FALSE,
      TRUE ~ TRUE
    )
  )

# import data
big <- data.frame()
for(i in 1:length(dataLst)) {
  dd = dataLst[[i]]
  dm <- infoLst[[i]]
  dm$Trial.Start.time = as.POSIXct(unique(gsub(".*n([0-9]+).*","\\1",dm$Video.File)),format = '%y%m%d%H%M%S', tz = "EST")
  dm$Trial.End.time = dm$Trial.Start.time + as.numeric(hms(gsub(":$","",gsub("['\"$]",":",dm$Analysis.Length[1]))))
  my.replace = function(x)  gsub("\\.$","",x)
  dl <- dd %>% fill(Group.By, .direction = "down") %>% 
    dplyr::rename(behavior = Group.By) %>%
    dplyr::rename_at(vars(contains("Trial")), my.replace) %>%
    mutate(Bin.No. = as.numeric(gsub("Bin","",Bin.No.)),
           start.time = as.POSIXct(dm$Trial.Start.time[1], format = '%Y-%m-%d %H:%M:%S', tz = "EST"),
           bin.time = start.time + (Bin.No. * 5 * 60),
           ztg.time = bin.time - ztg) %>% 
    dplyr::filter(bin.time <= dm$Trial.End.time[1],
                  between(bin.time, start.time + 600, start.time + 600 + (24*60*60))) %>%
    group_by(behavior) %>% arrange(Bin.No.) %>% 
    mutate(ztg.hour = round(as.numeric(difftime(ztg.time,ztg.time[1L], units = "hours")) + hour(ztg.time[1L]),10),
           ztg.hour = case_when(ztg.hour >= 24 ~ ztg.hour - 24,
                                TRUE ~ ztg.hour),
           active = case_when((ztg.hour >= 12 & ztg.hour < 24) | 
                                (ztg.hour >= 36 & ztg.hour < 48) |
                                (ztg.hour >= 60 & ztg.hour < 72) ~ "act",
                              TRUE ~ "inact")) %>% 
    group_by(behavior) %>% arrange(ztg.hour) %>% 
    mutate(Bin.No. = row_number()) %>% ungroup() %>%
    pivot_longer(cols = contains("Trial"), names_to = c("Trial.ID","type"), names_sep = "\\.") %>%
    dplyr::filter(!is.na(value)) %>%
    mutate(value = as.numeric(value),
           ui = paste(format(dm$Trial.Start.time[1], "%d%m%y"),Trial.ID,sep="_")) 
  big <- rbind(big, dl)
}

# Join with metadata
all(sort(unique(big$ui)) %in% sort(unique(meta$ui)))

bigm = big %>% dplyr::filter(ui %in% meta$ui)
identical(sort(unique(meta$ui)),sort(unique(bigm$ui)))

bigm <- left_join(bigm, meta, by = "ui")
# # Remove trials that are not in the metadata
bigm %<>% dplyr::filter(Use)

table(bigm$genotype)

# combine different behaviors
dls.raw <- bigm %>%
  mutate(behavior = case_when(
    grepl("^Eat",  behavior)                        ~ "Eat",
    grepl("^Drnk", behavior)                        ~ "Drnk",
    behavior %in% c("ComeDown","CDfromPR","CDtoPR") ~ "ComeDown",
    behavior %in% c("RearUp","RUfromPR","RUtoPR","RemainRU","RemainPR") ~ "RearUp",
    behavior %in% c("HVfromHC","HVfromRU","RemainHV")        ~ "HangVert",
    behavior %in% c("HangCudl","RemainHC")                   ~ "HangCudl",
    behavior %in% c("WalkLeft","WalkRight","WalkSlow")       ~ "Walk",
    behavior == "RemainLw"                          ~ "RemainLow",
    TRUE ~ behavior)) %>%
  group_by(ui,mouse.ID,behavior,type,ztg.hour,active,genotype) %>%
  dplyr::summarise(value = sum(value)) %>%
  ungroup() %>%
  mutate(identifier = paste(ui,mouse.ID,behavior,type,ztg.hour, sep = "_"))


# Remove behaviors with low calls
unique(dls.raw$behavior)
discard = c("Pause","Stationa","NoData","Unknown","ReptJump","Dig","Forage")
dls.raw <- dls.raw %>% filter(!grepl(paste0(discard, collapse = "|"),behavior))

# Remove behaviors with no counts
dls <- dls.raw %>% group_by(behavior,type) %>%
  dplyr::mutate(col.sum = sum(value)) %>% dplyr::filter(col.sum > 0) %>% 
  dplyr::select(!col.sum) %>% ungroup() 

unique(dls$behavior)

out.strg = "NR_HomeCageScan_outlier_removed"
outs <- dls %>% filter(value > 0) %>%
  group_by(behavior,type,active,genotype,ztg.hour) %>%
  identify_outliers(value) %>% filter(is.extreme)
nrow(dls)
nrow(outs)
dls <- dls[!dls$identifier %in% outs$identifier,]
table(dls$genotype)

################################################################
unique(dls$behavior)
par.type = "Times" # ("Dur" OR "Times")
par.var = "TravDist."
ds.lst <- dls %>% dplyr::filter(type == par.type, behavior == par.var) %>%
  dplyr::select(-any_of(c('Trial.ID','identifier','test.no','ui'))) %>%
  arrange(ztg.hour) %>% 
  mutate(ztg.bin=floor(ztg.hour),
         ztg.hour = as.character(round(ztg.hour, 5))) %>%
  pivot_wider(names_from = mouse.ID, values_from = value) %>%
  group_by(behavior,type,ztg.hour,genotype,active) %>%
  summarise(across(where(is.numeric), sum)) %>%
  group_by(genotype) %>%
  group_split() 

for (i in 1:length(ds.lst)) {
  ds = ds.lst[[i]] %>% mutate(ztg.hour = as.numeric(ztg.hour)) %>% arrange(ztg.hour)
  geno <- unique(ds$genotype)
  dws <- ds %>%
    dplyr::select(
      -behavior,
      -type,
      -genotype,
      -active,
      -ztg.bin
    ) %>%
    select_if(~ sum(., na.rm = TRUE) > 0) %>%
    column_to_rownames("ztg.hour")
  dws %>%
    rownames_to_column("ztg_hour") %>%
    mutate(ztg_hour = as.numeric(ztg_hour)) %>%
    arrange(ztg_hour) %>%
    rename_with(~ paste(geno, .x, sep = "_"), -ztg_hour) %>%
    write.csv(paste0("SourceData_EDFig3f_distance_", geno, ".csv"), row.names = FALSE)

  ha1 = HeatmapAnnotation(period = ds$active, col = list(period = c("inact" = "gray94", "act" = "black")), border = T)
  p1 <- as.ggplot(ComplexHeatmap::Heatmap(t(dws), cluster_rows = T, cluster_columns = F, show_column_names = F, 
                                          bottom_annotation = ha1,
                                          column_title = paste0(geno," : Heatmap of ",par.var," ",par.type), 
                                          column_title_side = "top"))
  
  p2 = as.ggplot(ComplexHeatmap::densityHeatmap(t(dws), show_quantiles = F, show_column_names = F, bottom_annotation = ha1, use_raster = T,
                                                column_title = paste0(geno, " : Density heatmap of ",par.var," ",par.type), column_title_side = "top"))
  p = p1 / p2
  plot(p)
  ggsave(paste(out.strg,par.var,par.type,names(ds.lst[i]),geno,"heatmaps.pdf", sep = "_"),p1/p2, height = 7, width = 10)
}

#####################stats
table(dls$genotype)

dls <- dls %>%
  mutate(genotype = factor(genotype, levels = c("WT", "PS19")))

dls <- dls %>%
  group_by(behavior, type) %>%
  mutate(maxv = max(value, na.rm = TRUE))

par.type.lst = c("Times","Dur")

for (par.type in par.type.lst) {
  dss <- dls %>%
    dplyr::filter(type == par.type) %>% mutate(
      ztg.bin = floor(ztg.hour),
      comb = paste0(active, genotype)
    ) %>%
    arrange(ztg.hour) %>% group_by(ui, active, genotype, behavior) %>%
    dplyr::summarise(value = sum(value), .groups = "drop") %>%
    group_by(behavior) %>% dplyr::mutate(col.sum = sum(value)) %>%
    dplyr::filter(col.sum != 0) %>%
    dplyr::select(!col.sum) %>%
    ungroup() %>%
    mutate(active = factor(ifelse(active == "act", "Dark", "Light"),
                           levels = c("Light", "Dark")))   # ZT0-12 = light, ZT12-24 = dark
  dss %>%
    left_join(meta %>% select(ui, mouse.ID), by = "ui") %>%
    select(mouse = mouse.ID, trial = ui, genotype, behavior, phase = active, value) %>%
    arrange(genotype, mouse, behavior, phase) %>%
    write.csv(paste0("SourceData_EDFig3h_", par.type, ".csv"), row.names = FALSE)
  
  stat.test <- dss %>% group_by(active, behavior) %>%
    wilcox_test(value ~ genotype) %>%
    ungroup() %>%
    adjust_pvalue(method = "BH") %>%
    add_significance("p.adj") %>%
    add_xy_position(x = "active", dodge = 0.9, fun = "max", scales = "free") %>%
    mutate(y.position = y.position * 1.1)
  treat.N <- dss %>% group_by(genotype, behavior, active) %>%
    mutate(N = n()) %>% ungroup() %>% distinct(genotype, N) %>% arrange(genotype)
  
  p <- ggplot(dss, aes(x = active, y = value, colour = genotype)) + geom_boxplot(outliers = FALSE) +
    geom_jitter(shape = 1, position = position_jitterdodge(dodge.width = 0.8, jitter.width = 0.2, jitter.height = 0)) +
    facet_wrap(~ behavior, scales = "free", ncol = 6) +
    scale_colour_manual(
      values = c(WT = "#1e62a1", PS19 = "#8c171a"),
      labels = c(paste0(treat.N$genotype[1]," (n=",treat.N$N[1],")"),
                 paste0(treat.N$genotype[2]," (n=",treat.N$N[2],")"))) + 
    scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
    ggpubr::stat_pvalue_manual(
      stat.test, label = "p.adj.signif", hide.ns = TRUE, size = 6, tip.length = 0.01) +
    cowplot::theme_cowplot() + labs(title = par.type, y = par.type) +
    theme(
      plot.title = element_text(hjust = 0.5),
      axis.ticks.x = element_blank(),
      axis.ticks.length = unit(-0.2, "cm"),
      legend.text = element_text(size = 12),
      legend.title = element_blank(),
      axis.title.x = element_blank()
    )
  
  plot(p)
  ggsave(paste(par.type,"boxplot.pdf", sep = '_'), p, height = 7, width = 15)
}

########### Random Forest starts here ######################
# ============================================================
#  Random Forest Pipeline: Behavior → Genotype Classification
#  Input:  long-format behavior data (dls-like)
#  Output: RF importance plots + ClassifyR CV performance
# ============================================================

pacman::p_load(
  randomForest, randomForestExplainer,
  patchwork, ggplotify,
  ClassifyR, BiocParallel,
  tidyverse, caret,
  corrplot, ROCR
)

# ============================================================
# 0. USER SETTINGS — edit these
# ============================================================

par.type  <- "Dur"          # "Dur" or "Times"
activity.lst <- c("all") #("act", "inact")
ncores    <- 4              # parallel cores for ClassifyR

# ============================================================
# 1. DATA PREPARATION
#    Assumes `dls` exists with columns:
#      ui, genotype, behavior, active, type, value
#    No time points / test.no needed
# ============================================================
# Initialize summary table before loops
results.summary <- data.frame()

for (activity in activity.lst) {
  
  # Open sink at top of each iteration
  txt.file <- paste("RF_console_output", par.type, activity, "Dur.txt", sep = "_")
  sink(file = txt.file, append = FALSE, split = TRUE)
  
  # Reset all loop variables
  importance.cv <- NULL
  result        <- NULL
  forest        <- NULL
  
  cat("\n\n========== Activity period:", activity, "==========\n")
  
  # --- 1a. Compute multilevel features: one row per animal (ui) ---
  # For each behavior, capture mean, sd, cv, and max across all measurements
  # This leverages all 200k+ observations while staying at the animal level
  
  dsw <- dls %>%
    filter(type == par.type) %>%          # active 필터 제거: light + dark 모두 사용
    # remove behaviors never expressed
    group_by(behavior) %>%
    mutate(col.sum = sum(value, na.rm = TRUE)) %>%
    filter(col.sum > 0) %>%
    select(!col.sum) %>%
    ungroup() %>%
    # mean only, separately for the light and the dark phase
    group_by(ui, genotype, behavior, active) %>%
    summarise(mean.val = mean(value, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(
      names_from  = c(behavior, active),
      values_from = mean.val
    )
  # dsw <- dls %>%
  #   filter(
  #     type   == par.type,
  #     active == activity
  #   ) %>%
  #   # remove behaviors never expressed
  #   group_by(behavior) %>%
  #   mutate(col.sum = sum(value, na.rm = TRUE)) %>%
  #   filter(col.sum > 0) %>%
  #   select(!col.sum) %>%
  #   ungroup() %>%
  #   # compute within-animal summary statistics per behavior
  #   group_by(ui, genotype, behavior) %>%
  #   summarise(
  #     mean.val = mean(value, na.rm = TRUE),              # average expression
  #     sd.val   = sd(value,   na.rm = TRUE),              # within-animal variability
  #     cv.val   = sd(value,   na.rm = TRUE) /
  #       mean(value, na.rm = TRUE),              # relative variability
  #     max.val  = max(value,  na.rm = TRUE),              # peak expression
  #     .groups  = "drop"
  #   ) %>%
  #   # replace NaN/Inf cv (from 0/0 or x/0) with 0
  #   mutate(cv.val = ifelse(is.nan(cv.val) | is.infinite(cv.val), 0, cv.val)) %>%
  #   pivot_wider(
  #     names_from  = behavior,
  #     values_from = c(mean.val, sd.val, cv.val, max.val)
  #   )
  
  cat("Multilevel features computed:", ncol(dsw) - 2, "features per animal\n")
  
  # --- 1b. Separate predictor matrix and response ---
  y <- factor(dsw$genotype)
  
  x <- dsw %>%
    select(-ui, -genotype) %>%
    as.data.frame()
  
  rownames(x) <- dsw$ui
  
  # Safety check
  stopifnot(length(y) == nrow(x))
  
  # --- 1c. Handle NAs ---
  na.rates <- colMeans(is.na(x))
  high.na  <- names(na.rates[na.rates > 0.3])
  if (length(high.na) > 0) {
    cat("WARNING: Features with >30% NA removed:", paste(high.na, collapse = ", "), "\n")
    x <- x %>% select(-all_of(high.na))
  }
  # Impute remaining NAs with column median
  x <- as.data.frame(lapply(x, function(col) {
    col[is.na(col)] <- median(col, na.rm = TRUE)
    col
  }))
  # Clean feature names to avoid downstream issues
  colnames(x) <- make.names(colnames(x))
  
  cat("Final feature matrix:", nrow(x), "animals x", ncol(x), "features\n")
  
  # --- 1d. Check class balance ---
  cat("Class distribution:\n")
  print(table(y))
  class.counts      <- table(y)
  balanced.sampsize <- rep(min(class.counts), nlevels(y))
  
  # ============================================================
  # 2. RANDOM FOREST — with tuned mtry
  # ============================================================
  
  rf.input <- cbind(x, genotype = y)
  
  set.seed(1234)
  
  # Tune mtry
  mtry.tune <- tuneRF(
    x, y,
    ntreeTry  = 500,
    stepFactor = 1.5,
    improve   = 0.01,
    trace     = TRUE,
    plot      = TRUE
  )
  best.m <- mtry.tune[mtry.tune[, 2] == min(mtry.tune[, 2]), 1]
  best.m <- best.m[1]   # take first if tie
  
  # Fit RF (classification, balanced sampling)
  forest <- randomForest(
    genotype ~ .,
    data      = rf.input,
    ntree     = 500,
    mtry      = best.m,
    replace   = TRUE,              # TRUE is better for small n
    importance = TRUE,
    proximity  = TRUE,
    localImp   = TRUE,
    sampsize   = balanced.sampsize, # balance classes
    strata     = y
  )
  
  print(forest)
  
  # Check ntree convergence
  plot(forest, main = paste("OOB Error vs Trees |", activity))
  
  # --- 2a. Variable importance plots ---
  varImpPlot(
    forest,
    main = paste("Variable Importance |", activity, "|", par.type)
  )
  
  # --- 2b. randomForestExplainer detailed plots ---
  importance_frame  <- measure_importance(forest)
  min_depth_frame   <- min_depth_distribution(forest)
  
  p1 <- plot_multi_way_importance(
    importance_frame,
    size_measure = "no_of_nodes",
    main = ""
  )
  p2 <- plot_multi_way_importance(
    importance_frame,
    x_measure    = "gini_decrease",      # classification: use gini, not mse
    y_measure    = "accuracy_decrease",
    size_measure = "p_value",
    no_of_labels = 8,
    main = ""
  )
  p3 <- plot_min_depth_distribution(min_depth_frame)
  
  combined.plot <- ((p1 + p2) / p3) +
    plot_annotation(
      title  = paste("RF Importance | Genotype ~", activity, "|", par.type),
      theme  = theme(plot.title = element_text(size = 16, hjust = 0.5))
    )
  print(combined.plot)
  ggsave(
    paste("genotype", activity, par.type, "RF_importance.pdf", sep = "_"),
    combined.plot, height = 10, width = 10
  )
  
  # --- 2c. MDS proximity plot ---
  MDSplot(
    forest, y,
    main = paste("Mouse clustering by behavior | ", activity)
  )
  
  # --- 2d. ROC curve (correct for classification) ---
  pred.prob <- predict(forest, type = "prob")   # matrix with class probabilities
  
  # Use the second level as the "positive" class
  pos.class <- levels(y)[2]
  pred.rocr  <- prediction(pred.prob[, pos.class], y == pos.class)
  
  auc.val <- performance(pred.rocr, "auc")@y.values[[1]]
  cat("OOB AUC:", round(auc.val, 3), "\n")
  
  roc.perf <- performance(pred.rocr, "tpr", "fpr")
  plot(
    roc.perf,
    main = paste("ROC Curve |", activity, "| AUC =", round(auc.val, 3)),
    col = 2, lwd = 2
  )
  abline(a = 0, b = 1, lwd = 2, lty = 2, col = "gray")
  
  # --- 2e. Permutation test (is accuracy above chance?) ---
  set.seed(1234)
  n.perm <- 500
  perm.acc <- replicate(n.perm, {
    shuffled.y <- sample(y)
    rf.perm <- randomForest(
      x, shuffled.y,
      ntree    = 500,
      mtry     = best.m,
      sampsize = balanced.sampsize
    )
    1 - rf.perm$err.rate[nrow(rf.perm$err.rate), "OOB"]
  })
  real.acc <- 1 - forest$err.rate[nrow(forest$err.rate), "OOB"]
  perm.pval <- mean(perm.acc >= real.acc)
  cat("Real OOB accuracy:", round(real.acc, 3),
      "| Permutation p-value:", perm.pval, "\n")
  
  hist(
    perm.acc,
    main  = paste("Permutation Test |", activity),
    xlab  = "Permuted OOB Accuracy",
    col   = "lightgrey", border = "white"
  )
  abline(v = real.acc, col = "red", lwd = 2, lty = 2)
  legend("topright",
         legend = paste0("Real acc = ", round(real.acc, 3),
                         "\np = ", perm.pval),
         col = "red", lty = 2)
  
  # ============================================================
  # 3. ClassifyR v3 — CV × 20 repeats
  # ============================================================
  
  # Build DataFrame (ClassifyR v3 native format: samples × features)
  df.input <- S4Vectors::DataFrame(as.data.frame(x))   # x is already samples × features
  df.input$genotype <- factor(as.character(dsw$genotype))
  rownames(df.input) <- dsw$ui
  
  cat("dim(df.input):", nrow(df.input), "samples x", ncol(df.input), "features\n")
  # Should show: 13 samples x 117 cols (116 features + genotype)
  
  
  set.seed(2018)
  result <- ClassifyR::crossValidate(
    measurements = df.input,
    outcome      = "genotype",     # column name as string
    classifier   = "randomForest",
    nFolds       = 5,              # auto-increases to 10-fold if n too small
    nRepeats     = 100,
    nCores       = ncores
  )
  
  # --- 3a. Performance plot ---
  # Most likely it's just "metric"
  perf.plot <- ClassifyR::performancePlot(
    result,
    metric = "Balanced Accuracy",
    title  = paste("ClassifyR CV | Genotype ~", activity, "|", par.type)
  )
  print(perf.plot)
  ggsave(
    paste("genotype", activity, par.type, "ClassifyR_performance.pdf", sep = "_"),
    perf.plot, height = 6, width = 8
  )
  
  # --- 3b. Sample prediction map (no clustering for small n) ---
  tryCatch(
    ClassifyR::samplesMetricMap(result), 
    error = function(e) cat("samplesMetricMap skipped:", conditionMessage(e), "\n")
  )
  
  # --- 3c. Feature ranking across all folds and repeats ---
  importance.cv <- result@rankedFeatures %>%
    lapply(function(fold.features) {
      data.frame(
        feature = fold.features,
        rank    = seq_along(fold.features)
      )
    }) %>%
    bind_rows() %>%
    group_by(feature) %>%
    summarise(
      mean.rank      = mean(rank, na.rm = TRUE),
      times.selected = n(),
      .groups        = "drop"
    ) %>%
    arrange(mean.rank)
  
  # Filter to features selected in >50% of folds (reliable only)
  n.folds.total     <- length(result@rankedFeatures)
  importance.stable <- importance.cv %>%
    filter(times.selected >= n.folds.total * 0.5)
  
  cat("\nTop 15 stable features (selected in >50% of folds):\n")
  print(head(importance.stable, 15))
  
  # Plot top 20 stable features, colored by statistic type
  top20.plot <- importance.stable %>%
    head(20) %>%
    mutate(
      feature   = fct_reorder(feature, -mean.rank),
      stat.type = case_when(
        grepl("^mean", feature) ~ "mean",
        grepl("^sd",   feature) ~ "sd",
        grepl("^cv",   feature) ~ "cv",
        grepl("^max",  feature) ~ "max",
        TRUE ~ "other"
      )
    ) %>%
    ggplot(aes(x = mean.rank, y = feature,
               size = times.selected, color = stat.type)) +
    geom_point(alpha = 0.8) +
    scale_color_manual(values = c(
      mean = "#2196F3", sd = "#F44336",
      cv   = "#4CAF50", max = "#FF9800"
    )) +
    theme_minimal() +
    labs(
      title    = paste("Stable Features | Genotype ~", activity, "|", par.type),
      subtitle = paste0("Selected in >50% of ", n.folds.total, " CV folds"),
      x        = "Mean Rank (lower = more important)",
      y        = "Feature",
      size     = "Times selected",
      color    = "Statistic type"
    )
  print(top20.plot)
  ggsave(
    paste("genotype", activity, par.type, "feature_ranking.pdf", sep = "_"),
    top20.plot, height = 8, width = 8
  )
  
  # ============================================================
  # 4. CORRELATION MATRIX of stable top features
  # ============================================================
  
  top.features <- head(importance.stable$feature, 20)
  x.top        <- x[, intersect(top.features, colnames(x)), drop = FALSE]
  
  if (ncol(x.top) > 2) {
    cmtx <- cor(x.top, method = "pearson", use = "pairwise.complete.obs")
    corrplot(
      cmtx,
      method      = "color",
      order       = "hclust",
      addCoef.col = "black",
      number.cex  = 0.7,
      title       = paste("Top Stable Feature Correlations |", activity),
      mar         = c(0, 0, 2, 0)
    )
  }
  # Extract ClassifyR balanced accuracy
  bal.acc <- tryCatch({
    result <- ClassifyR::calcCVperformance(result, performanceType = "Balanced Accuracy")
    ClassifyR::performance(result)[["Balanced Accuracy"]]
  }, error = function(e) NA)
  
  cv.mean  <- ifelse(all(is.na(bal.acc)), NA, mean(bal.acc, na.rm = TRUE))
  cv.pval  <- ifelse(all(is.na(bal.acc)), NA,
                     t.test(bal.acc, mu = 0.5)$p.value)
  cv.ci.lo <- ifelse(all(is.na(bal.acc)), NA, quantile(bal.acc, 0.025))
  cv.ci.hi <- ifelse(all(is.na(bal.acc)), NA, quantile(bal.acc, 0.975))
  
  # Print comparison to console (and therefore to txt file)
  cat("\n--- COMPARISON SUMMARY ---\n")
  cat(sprintf("RF  OOB accuracy : %.3f\n", real.acc))
  cat(sprintf("RF  AUC          : %.3f\n", auc.val))
  cat(sprintf("RF  perm p-value : %.4f\n", perm.pval))
  cat(sprintf("CV  bal. accuracy: %.3f (95%% CI: %.3f - %.3f)\n",
              cv.mean, cv.ci.lo, cv.ci.hi))
  cat(sprintf("CV  p-value      : %.4f\n", cv.pval))
  cat(sprintf("Interpretation   : %s\n",
              ifelse(perm.pval < 0.05 & cv.pval < 0.05,
                     "SIGNIFICANT — genotypes behaviorally separable",
                     ifelse(perm.pval < 0.1 | cv.pval < 0.1,
                            "TREND — not significant, consider more animals",
                            "NULL — no behavioral difference detected"))))
  
  # Append to summary table
  results.summary <- bind_rows(
    results.summary,
    data.frame(
      par.type    = par.type,
      activity    = activity,
      rf.accuracy = round(real.acc,  3),
      rf.auc      = round(auc.val,   3),
      rf.pval     = round(perm.pval, 4),
      cv.accuracy = round(cv.mean,   3),
      cv.pval     = round(cv.pval,   4),
      cv.ci.low   = round(cv.ci.lo,  3),
      cv.ci.high  = round(cv.ci.hi,  3)
    )
  )
  
  # Close sink at bottom of each iteration
  sink()
  cat("Console output saved to:", txt.file, "\n")
} # end activity loop

# ── Save final summary table ──────────────────────────────────
cat("\n\n=== FULL RESULTS SUMMARY ===\n")
print(results.summary)
write.csv(
  results.summary,
  "RF_ClassifyR_results_summary.csv",
  row.names = FALSE
)
cat("Summary table saved to: RF_ClassifyR_results_summary.csv\n")

# ============================================================
#  Two small panels summarizing the genotype classification
#    left  : permutation null for the random forest OOB accuracy
#    right : cross-validated balanced accuracy across repeats
#
#  Paste after the ClassifyR section of the RF pipeline, inside the
#  activity loop (or after it, if the loop runs only once).
#
#  Needs these objects, all produced earlier in that script:
#    perm.acc   permuted OOB accuracies (numeric vector)
#    real.acc   observed OOB accuracy
#    perm.pval  permutation p value
#    bal.acc    cross-validated balanced accuracy, one value per fold/repeat
#    cv.pval    p value against chance
#    par.type, activity   used only for the file name
# ============================================================

pacman::p_load(ggplot2, patchwork)

chance <- 0.5   # two genotypes

# ---- left: permutation null -------------------------------------------------
p.perm <- ggplot(data.frame(acc = perm.acc), aes(x = acc)) +
  geom_histogram(binwidth = 1/13, fill = "grey80", colour = "white") +   # 1 mouse = 1/13
  geom_vline(xintercept = real.acc, colour = "#C02626", linewidth = 1, linetype = "dashed") +
  annotate("text", x = real.acc, y = Inf, vjust = 1.6, hjust = -0.08,
           label = sprintf("observed = %.2f\nP = %.2f", real.acc, perm.pval),
           colour = "#C02626", size = 3.5, lineheight = 0.95) +
  labs(x = "OOB accuracy (label-permuted)", y = "Permutations",
       title = "Random forest permutation test") +
  cowplot::theme_cowplot(font_size = 12) +
  theme(plot.title = element_text(size = 12, hjust = 0.5))

# ---- right: cross-validated balanced accuracy -------------------------------
cv.df <- data.frame(acc = as.numeric(bal.acc))

p.cv <- ggplot(cv.df, aes(x = "", y = acc)) +
  geom_hline(yintercept = chance, linetype = "dashed", colour = "grey40") +
  geom_violin(fill = "grey90", colour = "grey60", width = 0.7) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white") +
  geom_jitter(width = 0.06, shape = 1, alpha = 0.5, size = 1.5) +
  stat_summary(fun = mean, geom = "point", size = 3, colour = "#C02626") +
  annotate("text", x = 1.42, y = chance, vjust = -0.6, hjust = 1,
           label = "chance", colour = "grey40", size = 3.2) +
  annotate("text", x = 0.55, y = max(cv.df$acc, na.rm = TRUE),
           vjust = -0.4, hjust = 0,
           label = sprintf("mean = %.2f\nP = %.2f", mean(cv.df$acc, na.rm = TRUE), cv.pval),
           colour = "#C02626", size = 3.5, lineheight = 0.95) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = NULL, y = "Balanced accuracy", title = "Cross-validation") +
  cowplot::theme_cowplot(font_size = 12) +
  theme(plot.title = element_text(size = 12, hjust = 0.5),
        axis.ticks.x = element_blank(), axis.text.x = element_blank())

# ---- combine ----------------------------------------------------------------
p.class <- p.perm + p.cv + plot_layout(widths = c(2, 1))
print(p.class)

ggsave(paste("genotype_classification", par.type, activity, "panels.pdf", sep = "_"),
       p.class, height = 3.2, width = 7.5)

# ---- Source data for the two classification panels ----

# left panel: permutation null
write.csv(
  data.frame(permutation = seq_along(perm.acc), permuted_OOB_accuracy = perm.acc),
  paste0("SourceData_EDFig3g_permutation_", par.type, ".csv"), row.names = FALSE)

# right panel: cross-validated balanced accuracy, one value per fold x repeat
write.csv(
  data.frame(index = seq_along(as.numeric(bal.acc)),
             balanced_accuracy = as.numeric(bal.acc)),
  paste0("SourceData_EDFig3g_crossvalidation_", par.type, ".csv"), row.names = FALSE)

# observed values marked on the panels
write.csv(
  data.frame(observed_OOB_accuracy = real.acc, permutation_P = perm.pval,
             mean_CV_balanced_accuracy = mean(as.numeric(bal.acc), na.rm = TRUE),
             CV_P = cv.pval, n_permutations = length(perm.acc),
             n_CV_values = length(as.numeric(bal.acc))),
  paste0("SourceData_EDFig3g_observed_", par.type, ".csv"), row.names = FALSE)

# the feature matrix the classifier was trained on
cbind(sample = rownames(x), genotype = as.character(y), x) %>%
  write.csv(paste0("SourceData_EDFig3g_features_", par.type, ".csv"), row.names = FALSE)

