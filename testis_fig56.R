library(glmnet)
alphas <- seq(0.1, 1, by = 0.1)  
lambdas <- 10^seq(10, -2, by = -1)  
cv_error <- matrix(NA, nrow = length(alphas), ncol = length(lambdas)) 


indexes <- sample(1:nrow(data), size = 0.7 * nrow(data))
train_data <- as.matrix(data[indexes,])
train_labels <- ctrl.meta$agenumb[indexes]
names(train_labels)=rownames(train_data)
test_data <- as.matrix(data[-indexes, ])
test_labels <- ctrl.meta$agenumb[-indexes]
names(test_labels)=rownames(test_data)

best_alpha <- 0
best_lambda <- 0
best_cv_error <- Inf

for (alpha in seq(0, 0.01, length = 100)) {
  cv_fit <- cv.glmnet(x = as.matrix(train_data), y = train_labels, alpha = alpha, nfolds = 10)
  if (min(cv_fit$cvm) < best_cv_error) {
    best_cv_error <- min(cv_fit$cvm)
    best_alpha <- alpha
    best_lambda <- cv_fit$lambda.min
  }
}
print(paste("Best alpha:", best_alpha))
print(paste("Best lambda:", best_lambda))


final_model <- glmnet(x = as.matrix(data), y = ctrl.meta$agenumb, alpha = best_alpha, lambda = best_lambda)


###02.3.1.2  Predict the age of train & test data----------------
train_predictions <- final_model %>% predict(train_data)
test_predictions <- final_model %>% predict(test_data)

train_mae <- mean(abs(train_labels - train_predictions))
test_mae <- mean(abs(test_labels - test_predictions))

cat("Train MAE: ", train_mae, "\n")
cat("Test MAE: ", test_mae, "\n")


###02.3.1.3 visualization--------------------------
data_vis <- rbind(data.frame(Age = train_labels, Prediction = as.vector(train_predictions),Set = 'Training'),
                  data.frame(Age = test_labels, Prediction = as.vector(test_predictions), Set = 'Testing'))
combined_model <- lm(Prediction ~ Age, data = data_vis)
combined_summary <- summary(combined_model)
combined_r_squared <- sqrt(combined_summary$r.squared)

p=ggplot(data_vis, aes(x = Age, y = Prediction)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_smooth(method = "lm", se = FALSE,size=1) +
  geom_point(aes(color = Set),size=4,shape=16) +
  labs( x = "Chronological age (years)", y = "Predicted age (years)") +
  #xlim(10,75)+
  #ylim(10,75)+
  theme_minimal() +ggtitle(i)+
  scale_color_manual(values = c("Training" = "black", "Testing" = "#1E929B")) +
  annotate("text", x = Inf, y = Inf, 
           label = paste("MAE in trainning data:", round(train_mae, 3), 
                         "\nMAE in test data:", round(test_mae, 3),
                         "\nR虏:", round(combined_r_squared, 3)
                         
           ), 
           hjust = 1.1, vjust = 1.1, size = 3, color = "black")+
  theme(panel.border = element_rect(fill = NA,colour = 'black'),
        #panel.grid.minor = element_blank(),
        #panel.grid.major=element_blank(),
        panel.background = element_rect(fill = 'transparent',colour = NA),
        plot.background = element_rect(fill = 'transparent',colour = NA),
        #plot.title = element_text(hjust = 0.5,vjust = 1,size=15,face = 'bold'),
        axis.ticks = element_line(color='black'),
        #axis.line = element_line(size=0.5,color='black'),
        axis.text.x = element_text(color='black'),
        axis.text.y = element_text(color='black'),
        axis.title.x =element_text(color='black'),
        axis.title.y =element_text(color='black'),
        # legend.text=element_blank(),
        # legend.title=element_blank(),
        legend.position = "none"
  )
p




