# install.packages(c("readr", "pROC"))
library(readr)
library(pROC)
# The simulated counts are written by the MATLAB script roc.m. The simulations used
# in the paper are provided as *.csv.gz, so roc.m does not have to be run first.
kk <- 1  # 1: two-state vs three-state; 2: two-state vs cross-talk; 3: three-state vs cross-talk three-state; 4: cross-talk vs cross-talk three-state
cfg <- list(
  list(f1 = "tw_th_expression.csv.gz",  f2 = "tw_th_expression1.csv.gz"),
  list(f1 = "tw_c_expression.csv.gz",   f2 = "tw_c_expression1.csv.gz"),
  list(f1 = "th_cth_expression.csv.gz", f2 = "th_cth_expression1.csv.gz"),
  list(f1 = "c_cth_expression.csv.gz",  f2 = "c_cth_expression1.csv.gz")
)[[kk]]

counts_data  <- read_csv(cfg$f1)
counts_data1 <- read_csv(cfg$f2)

counts_data <- as.data.frame(counts_data)
rownames(counts_data) <- counts_data[, 1]  
counts_data <- counts_data[, -1]                                  
counts_data[is.na(counts_data)] <- 0
counts_data1 <- as.data.frame(counts_data1)
rownames(counts_data1) <- counts_data1[, 1] 
counts_data1 <- counts_data1[, -1]                              
labels <- c(rep(0, 500), rep(1, 500))

mat1 <- as.matrix(counts_data)
mat2 <- as.matrix(counts_data1)
distribution <- function(x,N){
  max_val <- max(x)
  y <- numeric(max_val+1)
  for (i in 1:(max_val+1)){
    y[i] <- sum(x == (i-1))/N
  }
  return(y)
}

# Hellinger distance between two empirical distributions (0: identical, 1: fully distinct)
hellinger <- function(g1, g2){
  p <- distribution(g1, length(g1))
  q <- distribution(g2, length(g2))
  max_len <- max(length(p), length(q))
  p <- c(p, numeric(max_len - length(p)))
  q <- c(q, numeric(max_len - length(q)))
  sqrt(sum((sqrt(p) - sqrt(q))^2) / 2)
}
score <- sapply(seq_len(nrow(mat1)), function(i) hellinger(mat1[i, ], mat2[i, ]))

roc_obj <- roc(labels, score, 
               levels = c(0, 1), 
               direction = "<") 
print(roc_obj)

auc_value <- auc(roc_obj)
print(paste("AUC:", round(auc_value, 4)))

plot(roc_obj, 
     main = paste("ROC Curve (AUC =", round(auc_value, 4), ")"),
     col = "blue", 
     lwd = 2,
     legacy.axes = TRUE,         
     xlab = "False Positive Rate",  
     ylab = "True Positive Rate")       
