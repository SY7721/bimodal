library(pROC)

nn <- 4  # 1: F c57; 2: F cast; 3: E c57; 4: E cast
prefix <- c("F_c57", "F_cast", "E_c57", "E_cast")[nn]
# <prefix>_expression.csv: measured counts; <prefix>_expression1.csv: counts simulated from the fitted two-state model
# Both are written by mouse_roc.m
counts_data <- read.csv(paste0(prefix, "_expression.csv"))
rownames(counts_data) <- counts_data[, 1]
counts_data <- counts_data[, -1]
counts_data[is.na(counts_data)] <- 0
counts_data1 <- read.csv(paste0(prefix, "_expression1.csv"))
rownames(counts_data1) <- counts_data1[, 1]
counts_data1 <- counts_data1[, -1]

label <- read.csv("mouse_data_model.csv")
labels <- label[!is.na(label[, nn]), nn]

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
