#simulations

unaffected <- runif(190, min = 0, max = 200)

affected_marks <- 110/120*200
affected <- runif(10, min = 0, max = affected_marks)
avg <- vector(length = 100)
for (i in 1:100)
{
  shuffled <- sample(unaffected)
  shuffled_scale <- shuffled/120*110
  groups <- split(shuffled_scale, rep(1:19, each = 10))
  ks_p <- sapply(groups, function(g) {
    ks.test(g, affected)$p.value
  })
  est_group <- which.max(ks_p)
  avg[i] <- mean(groups[[est_group]])/110*10
}
avg
var(avg)
range(avg)

set.seed(123)



# Store results across 100 repetitions
all_avg_vars <- numeric(100)   # variance of estimated scores per iteration
all_gain_vars <- numeric(100)  # variance of gain across affected students

for (j in 1:100) {
  
  # Simulate unaffected student scores
  unaffected <- runif(190, min = 0, max = 200)
  
  # Generate affected student scores with reduced time (110 out of 120 minutes)
  affected_max <- 110 / 120 * 200
  affected <- runif(10, min = 0, max = affected_max)
  
  # Recovery potential (what they missed out on)
  affected_prop <- affected / 110 * 120 - affected
  all_gain_vars[j] <- var(affected_prop)
  
  avg <- numeric(100)
  
  for (i in 1:100) {
    # Shuffle and rescale unaffected scores to 110-minute equivalent
    shuffled <- sample(unaffected)
    shuffled_scale <- shuffled / 120 * 110
    
    # Form 19 groups of 10
    groups <- split(shuffled_scale, rep(1:19, each = 10))
    
    # Match affected group to best group via KS-test
    ks_p <- sapply(groups, function(g) ks.test(g, affected)$p.value)
    est_group <- which.max(ks_p)
    
    # Estimate gain based on matched group
    avg[i] <- mean(groups[[est_group]]) / 110 * 10
  }
  
  # Store variance of estimated scores
  all_avg_vars[j] <- var(avg)
}

# Final results
summary(all_avg_vars)
summary(all_gain_vars)


# Load required package and data
library(pisaRT)
data(pisaW)

# Remove irrelevant columns
pisaW <- pisaW[, -(26:37)]

# Compute full time and score
pisaW$t_time  <- rowSums(pisaW[, 14:25])
pisaW$t_score <- rowSums(pisaW[, 2:13])

set.seed(123)

# Number of repetitions
n_iter <- 100

# Store performance results
results_A <- data.frame(correlation = numeric(n_iter), MAE = numeric(n_iter))
results_B <- data.frame(correlation = numeric(n_iter), MAE = numeric(n_iter))

for (i in 1:n_iter) {
  # Split into training and validation
  n <- nrow(pisaW)
  train_idx <- sample(seq_len(n), size = floor(0.9 * n))
  train_set <- pisaW[train_idx, ]
  val_set   <- pisaW[-train_idx, ]  # full, complete scores
  
  # Store full scores before making incomplete
  val_set$true_score <- val_set$t_score
  
  # Make validation data incomplete (10% missing pairs)
  make_incomplete <- function(df, prop_missing = 0.1) {
    df_incomp <- df
    for (j in 1:nrow(df)) {
      to_remove <- sample(1:12, size = floor(12 * prop_missing))
      df_incomp[j, paste0("y_", to_remove)]  <- NA
      df_incomp[j, paste0("RT_", to_remove)] <- NA
    }
    return(df_incomp)
  }
  
  val_incomplete <- make_incomplete(val_set)
  
  # Recalculate scores, time, rate, etc.
  val_incomplete$t_score <- rowSums(val_incomplete[, grep("^y_", names(val_incomplete))], na.rm = TRUE)
  val_incomplete$t_time  <- rowSums(val_incomplete[, grep("^RT_", names(val_incomplete))], na.rm = TRUE)
  val_incomplete$rate    <- val_incomplete$t_score / val_incomplete$t_time
  
  val_incomplete$missing_pairs <- rowSums(is.na(val_incomplete[, grep("^y_", names(val_incomplete))]))
  val_incomplete$missing_frac  <- val_incomplete$missing_pairs / 12
  
  # Compute lost time from training set
  train_set$rate <- train_set$t_score / train_set$t_time
  max_time <- quantile(train_set$t_time, 0.95)
  val_incomplete$lost_time <- pmax(max_time - val_incomplete$t_time, 0)
  
  # Run KS test to match group
  sample_size <- nrow(val_incomplete)
  pvals <- numeric(100)
  sample_means <- numeric(100)
  for (j in 1:100) {
    group <- train_set[sample(nrow(train_set), sample_size), ]
    pvals[j] <- ks.test(group$rate, val_incomplete$rate)$p.value
    sample_means[j] <- mean(group$rate)
  }
  best <- which.max(pvals)
  best_rate <- sample_means[best]
  
  ## Method A: rate * lost_time
  val_incomplete$adjusted_A <- val_incomplete$t_score + best_rate * val_incomplete$lost_time
  
  ## Method B: rate * lost_time * missing_frac
  val_incomplete$adjusted_B <- val_incomplete$t_score + best_rate * val_incomplete$lost_time * val_incomplete$missing_frac
  
  # Evaluate
  true_scores <- val_set$true_score
  
  results_A$correlation[i] <- cor(val_incomplete$adjusted_A, true_scores, use = "complete.obs")
  results_A$MAE[i]         <- mean(abs(val_incomplete$adjusted_A - true_scores), na.rm = TRUE)
  
  results_B$correlation[i] <- cor(val_incomplete$adjusted_B, true_scores, use = "complete.obs")
  results_B$MAE[i]         <- mean(abs(val_incomplete$adjusted_B - true_scores), na.rm = TRUE)
}

# Summarize
cat("\nMethod A (rate * lost_time):\n")
cat("Avg Correlation:", round(mean(results_A$correlation), 3), "| Avg MAE:", round(mean(results_A$MAE), 2), "\n")

cat("\nMethod B (rate * lost_time * missing_frac):\n")
cat("Avg Correlation:", round(mean(results_B$correlation), 3), "| Avg MAE:", round(mean(results_B$MAE), 2), "\n")


#better above

# Refined and Modularized Code for Estimating Lost Scores Based on Incomplete Responses

library(haven)
library(dplyr)
library(ggplot2)

### --- Load and Clean Raw Dataset --- ###
data <- read_sas("C:/Users/HP/Downloads/MTH599/SAS_STU_COG/COG/cy07_msu_stu_cog.sas7bdat")
data1 <- data[data$BOOKID == 1 & data$RCORE_TEST == 1 & data$RS1_TEST == 11 & data$RS2_TEST == 21, ]
data1 <- data1[, colSums(is.na(data1)) != nrow(data1)]

### --- Extract Score-Time Pairs --- ###
final <- data1 %>% select(CNTSTUID, matches("[ST]$"))
final <- final[, c(1, 6:199)]

base <- sub("[ST]$", "", names(final))
valid_items <- base[duplicated(base) | duplicated(base, fromLast = TRUE)]
final_pairs <- final[, base %in% valid_items]
final_pairs <- cbind(CNTSTUID = final$CNTSTUID, final_pairs)

min_na <- which.min(rowSums(is.na(final_pairs)))
keep_cols <- !is.na(as.vector(final_pairs[min_na, ]))
final_ <- final_pairs[, keep_cols]

### --- Compute Aggregate Score and Time --- ###
final_$ttime <- rowSums(final_[, seq(3, ncol(final_), 2)], na.rm = TRUE)/60000
final_$tscore <- rowSums(final_[, seq(2, ncol(final_), 2)], na.rm = TRUE)

### --- Split into Complete and Incomplete Students --- ###
complete_students <- final_[rowSums(is.na(final_)) == 0, ]
incomplete_students <- final_[rowSums(is.na(final_)) > 0 & rowSums(is.na(final_)) <= 4, ]

complete_students$rate <- complete_students$tscore / complete_students$ttime
incomplete_students$rate <- incomplete_students$tscore / incomplete_students$ttime

### --- Define Time Cap and Metrics --- ###
max_time <- quantile(complete_students$ttime, 0.95)
incomplete_students$lost_time <- pmax(max_time - incomplete_students$ttime, 0)

### --- Method A: Rate × Lost Time --- ###
predict_gain <- function(inc_data, comp_data, sample_size = 10, inner_iter = 20) {
  pvals <- sample_means <- numeric(inner_iter)
  for (i in 1:inner_iter) {
    comp_sample <- comp_data[sample(nrow(comp_data), sample_size), ]
    pvals[i] <- ks.test(comp_sample$rate, inc_data$rate)$p.value
    sample_means[i] <- mean(comp_sample$rate)
  }
  best <- which.max(pvals)
  best_rate <- sample_means[best]
  return(best_rate)
}

run_simulation <- function(incomplete_df, complete_df, use_fraction = FALSE, outer_iter = 50, sample_size = 10) {
  results <- list()
  for (o in 1:outer_iter) {
    inc_sample <- incomplete_df[sample(nrow(incomplete_df), sample_size), ]
    if (use_fraction) {
      score_cols <- grep("S$", names(inc_sample), value = TRUE)
      total_pairs <- length(score_cols)
      inc_sample$missing_pairs <- rowSums(is.na(inc_sample[, score_cols]))
      inc_sample$missing_frac <- inc_sample$missing_pairs / total_pairs
    } else {
      inc_sample$missing_frac <- 1
    }
    best_rate <- predict_gain(inc_sample, complete_df, sample_size)
    inc_sample$predicted_gain <- best_rate * inc_sample$lost_time * inc_sample$missing_frac
    inc_sample$adjusted_score <- inc_sample$tscore + inc_sample$predicted_gain
    results[[o]] <- inc_sample
  }
  do.call(rbind, results)
}

### --- Run Method A (No Fraction) and B (With Fraction) --- ###
final_A <- run_simulation(incomplete_students, complete_students, use_fraction = FALSE)
final_B <- run_simulation(incomplete_students, complete_students, use_fraction = TRUE)

### --- Summarize Results --- ###
summarize_predictions <- function(df) {
  df %>% group_by(CNTSTUID) %>% summarize(
    adjusted_score = mean(adjusted_score, na.rm = TRUE),
    predicted_gain = mean(predicted_gain, na.rm = TRUE),
    tscore = first(tscore),
    lost_time = first(lost_time),
    missing_frac = first(missing_frac, na.rm = TRUE)
  ) %>% ungroup()
}

summary_A <- summarize_predictions(final_A)
summary_B <- summarize_predictions(final_B)

### --- Visual Comparison --- ###
par(mfrow = c(1, 2))
hist(summary_A$predicted_gain, main = "Predicted Gains (No Fraction)", xlab = "Gain")
hist(summary_B$predicted_gain, main = "Predicted Gains (With Fraction)", xlab = "Gain")

### --- Compare Method A and B --- ###
merged <- merge(summary_A, summary_B, by = "CNTSTUID", suffixes = c("_A", "_B"))

plot(merged$adjusted_score_A, merged$adjusted_score_B,
     xlab = "Method A", ylab = "Method B", main = "Adjusted Scores Comparison")
abline(0, 1, col = "red")


library(haven)

#load datase
data <- read_sas("C:/Users/HP/Downloads/MTH599/SAS_STU_COG/COG/cy07_msu_stu_cog.sas7bdat")

#filter a specific booklet data
data1 <- data[data$BOOKID == 1 &
                data$RCORE_TEST == 1 &
                data$RS1_TEST == 11 &
                data$RS2_TEST == 21, ]

#remove Questions and Times with all NA values
na <- colSums(is.na(data1))
data1 <- data1[, na != 568]

library(dplyr)

#Just Keep StuID and Score-Time Pairs
final <- (data1 %>%
            select(CNTSTUID, matches("[ST]$")))[,c(1, 6:199)]

cols <- names(final)
base <- sub("[ST]$", "", cols)
valid_items <- base[duplicated(base) | duplicated(base, fromLast = TRUE)]
final_pairs <- final[, base %in% valid_items]
final_pairs <- cbind(CNTSTUID = final$CNTSTUID, final_pairs)

#find a min_NA student and then keep only his questions
na1 <- rowSums(is.na(final_pairs))
min_na <- which.min(na1)

keep_cols <- !is.na(as.vector(final_pairs[min_na, ]))
final_ <- final_pairs[, keep_cols]

final_$ttime <- rowSums(final_[,seq(3,143,2)], na.rm = TRUE)/60000
final_$tscore <- rowSums(final_[,seq(2,143,2)], na.rm = TRUE)

#APPLY THE METHODOLOGY with complete students and incomplete students
complete_students <- final_[rowSums(is.na(final_)) == 0, ]

incomplete_students <- final_[rowSums(is.na(final_)) > 0 &
                                rowSums(is.na(final_)) <= 4, ]

complete_students$rate <- complete_students$tscore / complete_students$ttime
incomplete_students$rate <- incomplete_students$tscore / incomplete_students$ttime

max_time <- quantile(complete_students$ttime, 0.95)

incomplete_students$lost_time <- max_time - incomplete_students$ttime
incomplete_students$lost_time[incomplete_students$lost_time < 0] <- 0

set.seed(123)

outer_iter <- 50   # number of incomplete samples
inner_iter <- 20   # number of complete samples per comparison
sample_size <- 10  # size of fixed incomplete sample

results <- list()

for(o in 1:outer_iter)
{
  
  # STEP A: fixed sample from incomplete students
  inc_sample <- incomplete_students[sample(nrow(incomplete_students), sample_size), ]
  
  pvals <- numeric(inner_iter)
  sample_means <- numeric(inner_iter)
  
  # STEP B: compare with many complete samples
  for(i in 1:inner_iter)
  {
    
    comp_sample <- complete_students[sample(nrow(complete_students), sample_size), ]
    
    pvals[i] <- ks.test(comp_sample$rate, inc_sample$rate)$p.value
    
    sample_means[i] <- mean(comp_sample$rate)
  }
  
  # STEP C: choose best match
  best <- which.max(pvals)
  
  best_rate <- sample_means[best]
  
  # STEP D: estimate score gain
  inc_sample$predicted_gain <- best_rate * inc_sample$lost_time
  
  inc_sample$adjusted_score <- inc_sample$tscore + inc_sample$predicted_gain
  
  results[[o]] <- inc_sample
}

final_predictions <- do.call(rbind, results)

mean(final_predictions$predicted_gain)

final_single_pred <- final_predictions %>%
  group_by(CNTSTUID) %>%
  summarize(
    adjusted_score = mean(adjusted_score, na.rm = TRUE),
    predicted_gain = mean(predicted_gain, na.rm = TRUE),
    tscore = first(tscore),
    ttime = first(ttime),
    lost_time = first(lost_time),
    rate = mean(rate, na.rm = TRUE)
  ) %>%
  ungroup()

# B. Real incomplete students with fraction-based adjustment

incomplete_students$missing_pairs <- rowSums(is.na(incomplete_students[, grep("S$", names(incomplete_students))]))
total_pairs_real <- length(grep("S$", names(incomplete_students)))
incomplete_students$missing_frac <- incomplete_students$missing_pairs / total_pairs_real

results_B <- list()

for (o in 1:outer_iter) {
  inc_sample <- incomplete_students[sample(nrow(incomplete_students), sample_size), ]
  
  pvals <- numeric(inner_iter)
  sample_means <- numeric(inner_iter)
  
  for (i in 1:inner_iter) {
    comp_sample <- complete_students[sample(nrow(complete_students), sample_size), ]
    pvals[i] <- ks.test(comp_sample$rate, inc_sample$rate)$p.value
    sample_means[i] <- mean(comp_sample$rate)
  }
  
  best <- which.max(pvals)
  best_rate <- sample_means[best]
  
  inc_sample$predicted_gain <- best_rate * inc_sample$lost_time * inc_sample$missing_frac
  inc_sample$adjusted_score <- inc_sample$tscore + inc_sample$predicted_gain
  
  results_B[[o]] <- inc_sample
}

final_pred_B <- do.call(rbind, results_B)

final_single_pred_B <- final_pred_B %>%
  group_by(CNTSTUID) %>%
  summarize(
    adjusted_score = mean(adjusted_score, na.rm = TRUE),
    predicted_gain = mean(predicted_gain, na.rm = TRUE),
    tscore = first(tscore),
    ttime = first(ttime),
    lost_time = first(lost_time),
    rate = mean(rate, na.rm = TRUE),
    missing_frac = first(missing_frac)
  ) %>%
  ungroup()

# Helper: Create incomplete version of complete data
duplicate_and_mask <- function(df, prop_missing_pairs = 0.1, id_col = "CNTSTUID") {
  df_copy <- df
  all_cols <- setdiff(names(df), id_col)
  base_names <- unique(sub("[ST]$", "", all_cols))
  valid_pairs <- base_names[sapply(base_names, function(b) all(paste0(b, c("S", "T")) %in% names(df)))]
  
  for (i in 1:nrow(df_copy)) {
    remove_n <- floor(prop_missing_pairs * length(valid_pairs))
    to_remove <- sample(valid_pairs, remove_n)
    for (item in to_remove) {
      df_copy[i, paste0(item, "S")] <- NA
      df_copy[i, paste0(item, "T")] <- NA
    }
  }
  df_copy
}

# Simulated Method C1 & C2 over multiple incomplete iterations
sim_iter <- 50
cor_C1 <- numeric(sim_iter)
mae_C1 <- numeric(sim_iter)
cor_C2 <- numeric(sim_iter)
mae_C2 <- numeric(sim_iter)

set.seed(123)
for (s in 1:sim_iter) {
  n <- nrow(complete_students)
  train_idx <- sample(seq_len(n), size = floor(0.9 * n))
  train_set <- complete_students[train_idx, ]
  val_set <- complete_students[-train_idx, ]
  
  val_incomplete <- duplicate_and_mask(val_set, prop_missing_pairs = 0.1)
  
  val_incomplete$tscore <- rowSums(val_incomplete[, grep("S$", names(val_incomplete))], na.rm = TRUE)
  val_incomplete$ttime  <- rowSums(val_incomplete[, grep("T$", names(val_incomplete))], na.rm = TRUE) / 60000
  val_incomplete$rate   <- val_incomplete$tscore / val_incomplete$ttime
  
  train_set$rate <- train_set$tscore / train_set$ttime
  max_time <- quantile(train_set$ttime, 0.95)
  val_incomplete$lost_time <- pmax(max_time - val_incomplete$ttime, 0)
  
  score_cols <- grep("S$", names(val_incomplete), value = TRUE)
  total_pairs <- length(score_cols)
  val_incomplete$missing_pairs <- rowSums(is.na(val_incomplete[, score_cols]))
  val_incomplete$missing_frac  <- val_incomplete$missing_pairs / total_pairs
  # KS test to find best match
  pvals <- numeric(100)
  sample_means <- numeric(100)
  for (i in 1:100) {
    comp_sample <- train_set[sample(nrow(train_set), nrow(val_incomplete)), ]
    pvals[i] <- ks.test(comp_sample$rate, val_incomplete$rate)$p.value
    sample_means[i] <- mean(comp_sample$rate)
  }
  best_rate <- sample_means[which.max(pvals)]
  
  # Method C1: no missing_frac
  val_incomplete$pred_gain_C1 <- best_rate * val_incomplete$lost_time
  val_incomplete$adj_score_C1 <- val_incomplete$tscore + val_incomplete$pred_gain_C1
  
  # Method C2: with missing_frac
  val_incomplete$pred_gain_C2 <- best_rate * val_incomplete$lost_time * val_incomplete$missing_frac
  val_incomplete$adj_score_C2 <- val_incomplete$tscore + val_incomplete$pred_gain_C2
  
  true_scores <- rowSums(val_set[, grep("S$", names(val_set))], na.rm = TRUE)
  
  cor_C1[s] <- cor(val_incomplete$adj_score_C1, true_scores, use = "complete.obs")
  mae_C1[s] <- mean(abs(val_incomplete$adj_score_C1 - true_scores), na.rm = TRUE)
  cor_C2[s] <- cor(val_incomplete$adj_score_C2, true_scores, use = "complete.obs")
  mae_C2[s] <- mean(abs(val_incomplete$adj_score_C2 - true_scores), na.rm = TRUE)
}

cat("\nEvaluation Results (Simulated Validation over", sim_iter, "runs):\n")
cat("Method C1 — Mean Correlation:", round(mean(cor_C1), 3), ", MAE:", round(mean(mae_C1), 2), "\n")
cat("Method C2 — Mean Correlation:", round(mean(cor_C2), 3), ", MAE:", round(mean(mae_C2), 2), "\n")

# Note: You can compute similar metrics for final_A and final_B if you have true scores


# C. Simulated validation with rate * lost_time (NO missing_frac)

# Use val_incomplete as before, no changes needed up to step 5

# Redo gain calculation without missing_frac
val_incomplete$predicted_gain_C  <- best_rate * val_incomplete$lost_time
val_incomplete$adjusted_score_C  <- val_incomplete$tscore + val_incomplete$predicted_gain_C

# Evaluate
adjusted_scores_C <- val_incomplete$adjusted_score_C
true_scores_C <- val_set$tscore

correlation_C <- cor(adjusted_scores_C, true_scores_C, use = "complete.obs")
mae_C <- mean(abs(adjusted_scores_C - true_scores_C), na.rm = TRUE)

cat("🔎 Correlation (C - no missing_frac):", round(correlation_C, 3), "\n")
cat("📉 MAE (C):", round(mae_C, 2), "\n")

# 1. Split complete data into training and validation sets
set.seed(123)
n <- nrow(complete_students)
train_idx <- sample(seq_len(n), size = floor(0.9 * n))
train_set <- complete_students[train_idx, ]
val_set <- complete_students[-train_idx, ]  # full, true scores known

# 2. Make validation data incomplete (remove S–T pairs)
make_incomplete_pairs <- function(df, prop_missing_pairs = 0.1, id_col = "CNTSTUID") {
  df_incomplete <- df
  all_cols <- setdiff(names(df), id_col)
  base_names <- unique(sub("[ST]$", "", all_cols))
  pairs <- base_names[sapply(base_names, function(b) all(paste0(b, c("S", "T")) %in% names(df)))]
  for (i in 1:nrow(df_incomplete)) {
    n_remove <- floor(prop_missing_pairs * length(pairs))
    if (n_remove == 0) next
    remove_bases <- sample(pairs, n_remove)
    for (base in remove_bases) {
      df_incomplete[i, paste0(base, "S")] <- NA
      df_incomplete[i, paste0(base, "T")] <- NA
    }
  }
  return(df_incomplete)
}

val_incomplete <- make_incomplete_pairs(val_set, prop_missing_pairs = 0.1)

# 3. Recalculate tscore and ttime for incomplete data
val_incomplete$tscore <- rowSums(val_incomplete[, grep("S$", names(val_incomplete))], na.rm = TRUE)
val_incomplete$ttime  <- rowSums(val_incomplete[, grep("T$", names(val_incomplete))], na.rm = TRUE) / 60000
val_incomplete$rate   <- val_incomplete$tscore / val_incomplete$ttime

# 4. Estimate lost time
train_set$rate <- train_set$tscore / train_set$ttime
max_time <- quantile(train_set$ttime, 0.50)
val_incomplete$lost_time <- pmax(max_time - val_incomplete$ttime, 0)

# 5. Estimate how many S–T pairs were removed per student
score_cols <- grep("S$", names(val_incomplete), value = TRUE)
total_pairs <- length(score_cols)
val_incomplete$missing_pairs <- rowSums(is.na(val_incomplete[, score_cols]))
val_incomplete$missing_frac  <- val_incomplete$missing_pairs / total_pairs

# 6. Run KS simulation with fixed val_incomplete vs train_set samples
n_iter <- 100
sample_size <- nrow(val_incomplete)
pvals <- numeric(n_iter)
sample_means <- numeric(n_iter)

for (i in 1:n_iter) {
  comp_sample <- train_set[sample(nrow(train_set), sample_size), ]
  pvals[i] <- ks.test(comp_sample$rate, val_incomplete$rate)$p.value
  sample_means[i] <- mean(comp_sample$rate)
}

best <- which.max(pvals)
best_rate <- sample_means[best]

# 7. Predict gains and adjusted scores
val_incomplete$predicted_gain  <- best_rate * val_incomplete$lost_time * val_incomplete$missing_frac
val_incomplete$adjusted_score  <- val_incomplete$tscore + val_incomplete$predicted_gain

# 8. Evaluate using original full validation scores
val_set$tscore <- rowSums(val_set[, grep("S$", names(val_set))], na.rm = TRUE)
true_scores <- val_set$tscore
adjusted_scores <- val_incomplete$adjusted_score

# 9. Report accuracy
correlation <- cor(adjusted_scores, true_scores, use = "complete.obs")
mae <- mean(abs(adjusted_scores - true_scores), na.rm = TRUE)

cat("🔎 Correlation with true scores:", round(correlation, 3), "\n")
cat("📉 Mean Absolute Error:", round(mae, 2), "\n")


library(haven)
library(dplyr)
library(purrr)

# Load dataset
raw_data <- read_sas("C:/Users/HP/Downloads/MTH599/SAS_STU_COG/COG/cy07_msu_stu_cog.sas7bdat")

# Filter specific booklet data
booklet_data <- data %>%
  filter(BOOKID == 1, RCORE_TEST == 1, RS1_TEST == 11, RS2_TEST == 21)

# Drop columns with all NAs
booklet_data <- booklet_data[, colSums(is.na(booklet_data)) != nrow(booklet_data)]

# Keep only CNTSTUID and Score-Time pairs
final <- booklet_data %>% select(CNTSTUID, matches("[ST]$")) %>% select(c(1, 6:199))

# Keep only questions answered by the student with least missing data
na_counts <- rowSums(is.na(final))
min_na_row <- which.min(na_counts)
non_na_cols <- !is.na(as.vector(final[min_na_row, ]))
final_ <- final[, non_na_cols]

# Compute total time and score
final_$ttime <- rowSums(final_[, seq(3, ncol(final_), 2)], na.rm = TRUE) / 60000
final_$tscore <- rowSums(final_[, seq(2, ncol(final_) - 2, 2)], na.rm = TRUE)

# Identify complete and real incomplete students
complete_students <- final_[rowSums(is.na(final_)) == 0, ]
incomplete_students <- final_[rowSums(is.na(final_)) > 0 & rowSums(is.na(final_)) <= 4, ]

# Compute rate and lost time
complete_students$rate <- complete_students$tscore / complete_students$ttime
incomplete_students$rate <- incomplete_students$tscore / incomplete_students$ttime
max_time <- quantile(complete_students$ttime, 0.95)
incomplete_students$lost_time <- pmax(max_time - incomplete_students$ttime, 0)

# Method A (Rate × Time) — Real Data
outer_iter <- 50
inner_iter <- 20
sample_size <- 10
results_A <- list()

for (o in 1:outer_iter) {
  inc_sample <- incomplete_students[sample(nrow(incomplete_students), sample_size), ]
  pvals <- numeric(inner_iter)
  sample_means <- numeric(inner_iter)
  
  for (i in 1:inner_iter) {
    comp_sample <- complete_students[sample(nrow(complete_students), sample_size), ]
    pvals[i] <- ks.test(comp_sample$rate, inc_sample$rate)$p.value
    sample_means[i] <- mean(comp_sample$rate)
  }
  
  best_rate <- sample_means[which.max(pvals)]
  inc_sample$predicted_gain <- best_rate * inc_sample$lost_time
  inc_sample$adjusted_score <- inc_sample$tscore + inc_sample$predicted_gain
  results_A[[o]] <- inc_sample
}

final_A <- bind_rows(results_A)

# Method B (Rate × Time × Fraction) — Real Data
incomplete_students$missing_pairs <- rowSums(is.na(incomplete_students[, grep("S$", names(incomplete_students))]))
total_pairs <- length(grep("S$", names(incomplete_students)))
incomplete_students$missing_frac <- incomplete_students$missing_pairs / total_pairs

results_B <- list()

for (o in 1:outer_iter) {
  inc_sample <- incomplete_students[sample(nrow(incomplete_students), sample_size), ]
  pvals <- numeric(inner_iter)
  sample_means <- numeric(inner_iter)
  
  for (i in 1:inner_iter) {
    comp_sample <- complete_students[sample(nrow(complete_students), sample_size), ]
    pvals[i] <- ks.test(comp_sample$rate, inc_sample$rate)$p.value
    sample_means[i] <- mean(comp_sample$rate)
  }
  
  best_rate <- sample_means[which.max(pvals)]
  inc_sample$predicted_gain <- best_rate * inc_sample$lost_time * inc_sample$missing_frac
  inc_sample$adjusted_score <- inc_sample$tscore + inc_sample$predicted_gain
  results_B[[o]] <- inc_sample
}

final_B <- bind_rows(results_B)

# Helper: Create incomplete version of complete data
duplicate_and_mask <- function(df, prop_missing_pairs = 0.1, id_col = "CNTSTUID") {
  df_copy <- df
  all_cols <- setdiff(names(df), id_col)
  base_names <- unique(sub("[ST]$", "", all_cols))
  valid_pairs <- base_names[sapply(base_names, function(b) all(paste0(b, c("S", "T")) %in% names(df)))]
  
  for (i in 1:nrow(df_copy)) {
    remove_n <- floor(prop_missing_pairs * length(valid_pairs))
    to_remove <- sample(valid_pairs, remove_n)
    for (item in to_remove) {
      df_copy[i, paste0(item, "S")] <- NA
      df_copy[i, paste0(item, "T")] <- NA
    }
  }
  df_copy
}

# Simulated Method C1 & C2 over multiple incomplete iterations
sim_iter <- 50
cor_C1 <- numeric(sim_iter)
mae_C1 <- numeric(sim_iter)
cor_C2 <- numeric(sim_iter)
mae_C2 <- numeric(sim_iter)

set.seed(123)
for (s in 1:sim_iter) {
  n <- nrow(complete_students)
  train_idx <- sample(seq_len(n), size = floor(0.9 * n))
  train_set <- complete_students[train_idx, ]
  val_set <- complete_students[-train_idx, ]
  
  val_incomplete <- duplicate_and_mask(val_set, prop_missing_pairs = 0.1)
  
  val_incomplete$tscore <- rowSums(val_incomplete[, grep("S$", names(val_incomplete))], na.rm = TRUE)
  val_incomplete$ttime  <- rowSums(val_incomplete[, grep("T$", names(val_incomplete))], na.rm = TRUE) / 60000
  val_incomplete$rate   <- val_incomplete$tscore / val_incomplete$ttime
  
  train_set$rate <- train_set$tscore / train_set$ttime
  max_time <- quantile(train_set$ttime, 0.95)
  val_incomplete$lost_time <- pmax(max_time - val_incomplete$ttime, 0)
  
  score_cols <- grep("S$", names(val_incomplete), value = TRUE)
  total_pairs <- length(score_cols)
  val_incomplete$missing_pairs <- rowSums(is.na(val_incomplete[, score_cols]))
  val_incomplete$missing_frac  <- val_incomplete$missing_pairs / total_pairs
  
  # KS test to find best match
  pvals <- numeric(100)
  sample_means <- numeric(100)
  for (i in 1:100) {
    comp_sample <- train_set[sample(nrow(train_set), nrow(val_incomplete)), ]
    pvals[i] <- ks.test(comp_sample$rate, val_incomplete$rate)$p.value
    sample_means[i] <- mean(comp_sample$rate)
  }
  best_rate <- sample_means[which.max(pvals)]
  
  # Method C1: no missing_frac
  val_incomplete$pred_gain_C1 <- best_rate * val_incomplete$lost_time
  val_incomplete$adj_score_C1 <- val_incomplete$tscore + val_incomplete$pred_gain_C1
  
  # Method C2: with missing_frac
  val_incomplete$pred_gain_C2 <- best_rate * val_incomplete$lost_time * val_incomplete$missing_frac
  val_incomplete$adj_score_C2 <- val_incomplete$tscore + val_incomplete$pred_gain_C2
  
  true_scores <- rowSums(val_set[, grep("S$", names(val_set))], na.rm = TRUE)
  
  cor_C1[s] <- cor(val_incomplete$adj_score_C1, true_scores, use = "complete.obs")
  mae_C1[s] <- mean(abs(val_incomplete$adj_score_C1 - true_scores), na.rm = TRUE)
  cor_C2[s] <- cor(val_incomplete$adj_score_C2, true_scores, use = "complete.obs")
  mae_C2[s] <- mean(abs(val_incomplete$adj_score_C2 - true_scores), na.rm = TRUE)
}

cat("\nEvaluation Results (Simulated Validation over", sim_iter, "runs):\n")
cat("Method C1 — Mean Correlation:", round(mean(cor_C1), 3), ", MAE:", round(mean(mae_C1), 2), "\n")
cat("Method C2 — Mean Correlation:", round(mean(cor_C2), 3), ", MAE:", round(mean(mae_C2), 2), "\n")