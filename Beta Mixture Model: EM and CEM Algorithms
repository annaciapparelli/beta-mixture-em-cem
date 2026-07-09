#Beta Mixture Model: EM and CEM Algorithms
#This script simulates data from a three-component Beta mixture model
#and estimates the mixture parameters using CEM and EM algorithms.

library(ggplot2)
library(EnvStats)

#------------------------------------------------------------
#1. True parameters of the Beta mixture model
#------------------------------------------------------------

k <- 3

true_p <- c(0.35, 0.45, 0.20)

true_theta <- list(
  c(10, 4),
  c(3.2, 10),
  c(25, 25)
)

#------------------------------------------------------------
#2. Density functions
#------------------------------------------------------------

component_density <- function(x, shape1, shape2, weight) {
  weight * dbeta(x, shape1 = shape1, shape2 = shape2)
}

mixture_density <- function(x, theta, p) {
  density <- 0
  
  for (j in seq_along(p)) {
    density <- density + p[j] * dbeta(
      x,
      shape1 = theta[[j]][1],
      shape2 = theta[[j]][2]
    )
  }
  
  return(density)
}

#------------------------------------------------------------
#3. Plot true mixture density and components
#------------------------------------------------------------

base_plot <- ggplot(data = data.frame(x = c(0, 1)), aes(x = x))

density_plot <- base_plot +
  stat_function(
    fun = mixture_density,
    args = list(theta = true_theta, p = true_p),
    linewidth = 1,
    color = "black"
  ) +
  stat_function(
    fun = component_density,
    args = list(shape1 = true_theta[[1]][1], shape2 = true_theta[[1]][2], weight = true_p[1]),
    linewidth = 1,
    color = "blueviolet"
  ) +
  stat_function(
    fun = component_density,
    args = list(shape1 = true_theta[[2]][1], shape2 = true_theta[[2]][2], weight = true_p[2]),
    linewidth = 1,
    color = "deepskyblue"
  ) +
  stat_function(
    fun = component_density,
    args = list(shape1 = true_theta[[3]][1], shape2 = true_theta[[3]][2], weight = true_p[3]),
    linewidth = 1,
    color = "dodgerblue4"
  ) +
  xlim(0, 1) +
  labs(
    title = "Three-Component Beta Mixture Density",
    x = "x",
    y = "Density"
  )

print(density_plot)

#------------------------------------------------------------
#4. Sample generation from the mixture model
#------------------------------------------------------------

simulate_beta_mixture <- function(n, theta, p, seed = NULL) {
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  components <- sample(
    x = seq_along(p),
    size = n,
    replace = TRUE,
    prob = p
  )
  
  y <- numeric(n)
  
  for (j in seq_along(p)) {
    n_j <- sum(components == j)
    y[components == j] <- rbeta(
      n_j,
      shape1 = theta[[j]][1],
      shape2 = theta[[j]][2]
    )
  }
  
  return(data.frame(y = y, component = components))
}

n <- 100
sample_data <- simulate_beta_mixture(
  n = n,
  theta = true_theta,
  p = true_p,
  seed = 222
)

head(sample_data)

#------------------------------------------------------------
#5. Helper functions
#------------------------------------------------------------

compute_posterior_probabilities <- function(y, theta, p) {
  k <- length(p)
  weighted_densities <- matrix(0, nrow = length(y), ncol = k)
  
  for (j in 1:k) {
    weighted_densities[, j] <- p[j] * dbeta(
      y,
      shape1 = theta[[j]][1],
      shape2 = theta[[j]][2]
    )
  }
  
  posterior <- weighted_densities / rowSums(weighted_densities)
  
  return(posterior)
}

compute_log_likelihood <- function(y, theta, p) {
  k <- length(p)
  weighted_densities <- matrix(0, nrow = length(y), ncol = k)
  
  for (j in 1:k) {
    weighted_densities[, j] <- p[j] * dbeta(
      y,
      shape1 = theta[[j]][1],
      shape2 = theta[[j]][2]
    )
  }
  
  log_likelihood <- sum(log(rowSums(weighted_densities)))
  
  return(log_likelihood)
}

estimate_beta_weighted <- function(y, weights) {
  weighted_mean <- sum(weights * y) / sum(weights)
  weighted_variance <- sum(weights * (y - weighted_mean)^2) / sum(weights)
  
  common_term <- (weighted_mean * (1 - weighted_mean) / weighted_variance) - 1
  
  alpha <- weighted_mean * common_term
  beta <- (1 - weighted_mean) * common_term
  
  return(c(alpha, beta))
}

#------------------------------------------------------------
#6. CEM algorithm
#------------------------------------------------------------

CEM <- function(y, initial_p, initial_theta, tol = 1e-4, max_iter = 1000) {
  p <- initial_p
  theta <- initial_theta
  old_log_likelihood <- -Inf
  
  for (iteration in 1:max_iter) {
    #E-step: compute posterior probabilities
    posterior <- compute_posterior_probabilities(y, theta, p)
    
    #C-step: assign each observation to the most likely component
    labels <- max.col(posterior, ties.method = "random")
    
    #M-step: update mixing probabilities and Beta parameters
    new_p <- numeric(length(p))
    new_theta <- vector("list", length(p))
    
    for (j in seq_along(p)) {
      y_j <- y[labels == j]
      new_p[j] <- mean(labels == j)
      
      if (length(y_j) > 1) {
        new_theta[[j]] <- ebeta(y_j)$parameters
      } else {
        new_theta[[j]] <- theta[[j]]
      }
    }
    
    log_likelihood <- compute_log_likelihood(y, new_theta, new_p)
    
    if (abs(log_likelihood - old_log_likelihood) < tol) {
      break
    }
    
    p <- new_p
    theta <- new_theta
    old_log_likelihood <- log_likelihood
  }
  
  return(list(
    theta = theta,
    p = p,
    log_likelihood = log_likelihood,
    labels = labels,
    iterations = iteration,
    tolerance = tol
  ))
}

#------------------------------------------------------------
#7. EM algorithm
#------------------------------------------------------------

EM <- function(y, initial_p, initial_theta, tol = 1e-4, max_iter = 1000) {
  p <- initial_p
  theta <- initial_theta
  old_log_likelihood <- -Inf
  
  for (iteration in 1:max_iter) {
    #E-step: compute posterior probabilities
    posterior <- compute_posterior_probabilities(y, theta, p)
    
    #M-step: update parameters using posterior probabilities as weights
    new_p <- colMeans(posterior)
    new_theta <- vector("list", length(p))
    
    for (j in seq_along(p)) {
      new_theta[[j]] <- estimate_beta_weighted(y, posterior[, j])
    }
    
    log_likelihood <- compute_log_likelihood(y, new_theta, new_p)
    
    if (abs(log_likelihood - old_log_likelihood) < tol) {
      break
    }
    
    p <- new_p
    theta <- new_theta
    old_log_likelihood <- log_likelihood
  }
  
  return(list(
    theta = theta,
    p = p,
    log_likelihood = log_likelihood,
    posterior = posterior,
    iterations = iteration,
    tolerance = tol
  ))
}

#------------------------------------------------------------
#8. Run CEM and EM
#------------------------------------------------------------

initial_p <- c(0.4, 0.4, 0.2)

initial_theta <- list(
  c(9, 3.5),
  c(2, 11),
  c(9, 7)
)

y <- sample_data$y

cem_results <- CEM(
  y = y,
  initial_p = initial_p,
  initial_theta = initial_theta
)

em_results <- EM(
  y = y,
  initial_p = initial_p,
  initial_theta = initial_theta
)

print(cem_results)
print(em_results)

#------------------------------------------------------------
#9. Sensitivity analysis for CEM starting values
#------------------------------------------------------------

starting_probabilities <- list(
  c(0.3, 0.5, 0.2),
  c(0.33, 0.33, 0.34),
  c(0.6, 0.3, 0.1)
)

cem_sensitivity_results <- lapply(
  starting_probabilities,
  function(start_p) {
    CEM(
      y = y,
      initial_p = start_p,
      initial_theta = initial_theta
    )
  }
)

print(cem_sensitivity_results)

#------------------------------------------------------------
#10. Cluster quality measures
#------------------------------------------------------------

beta_mean <- function(shape1, shape2) {
  shape1 / (shape1 + shape2)
}

beta_variance <- function(shape1, shape2) {
  mu <- beta_mean(shape1, shape2)
  shape_sum <- shape1 + shape2
  
  return((mu * (1 - mu)) / (1 + shape_sum))
}

compute_r_squared <- function(theta, p) {
  mu <- sapply(theta, function(param) beta_mean(param[1], param[2]))
  sigma2 <- sapply(theta, function(param) beta_variance(param[1], param[2]))
  
  total_variance <- sum(p * (sigma2 + mu^2)) - sum(p * mu)^2
  within_variance <- sum(p * sigma2)
  
  r_squared <- 1 - within_variance / total_variance
  
  return(r_squared)
}

cem_r_squared <- compute_r_squared(
  theta = cem_results$theta,
  p = cem_results$p
)

print(cem_r_squared)

compute_relative_entropy <- function(posterior) {
  k <- ncol(posterior)
  n <- nrow(posterior)
  
  entropy <- -sum(posterior * log(posterior))
  maximum_entropy <- n * log(k)
  
  relative_entropy <- entropy / maximum_entropy
  
  return(relative_entropy)
}

cem_posterior <- compute_posterior_probabilities(
  y = y,
  theta = cem_results$theta,
  p = cem_results$p
)

relative_entropy <- compute_relative_entropy(cem_posterior)
print(relative_entropy)

uncertainty <- 1 - apply(cem_posterior, 1, max)
most_uncertain_observations <- order(uncertainty, decreasing = TRUE)[1:3]

print(most_uncertain_observations)

#------------------------------------------------------------
#11. Classification accuracy
#------------------------------------------------------------

cem_predicted_components <- cem_results$labels

classification_accuracy <- mean(
  cem_predicted_components == sample_data$component
)

print(classification_accuracy)
