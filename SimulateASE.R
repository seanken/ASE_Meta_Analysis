library(VGAM)

#' Simulate Read Count Matrix
#'
#' @param expected_reads Expected number of reads per individual (lambda for Poisson)
#' @param n_features Number of features (rows)
#' @param n_individuals Number of individuals/samples (columns)
#' @return A matrix of size n_features x n_individuals with Poisson-distributed counts
simulate_count_matrix <- function(expected_reads, n_features, n_individuals) {
  # Generate counts from Poisson distribution
  counts <- rpois(n = n_features * n_individuals, lambda = expected_reads)
  
  # Reshape into matrix: features x individuals
  count_matrix <- matrix(counts, nrow = n_features, ncol = n_individuals)
  
  return(count_matrix)
}

#' Simulate Allele-Specific Counts
#'
#' @param count_matrix A matrix of total counts (output from simulate_count_matrix)
#' @param mean_proportion Mean proportion for the beta-binomial distribution (0 to 1)
#' @param dispersion Dispersion parameter for beta-binomial (default = 0.01)
#' @return A matrix of allele-specific counts sampled from beta-binomial distribution
#' @importFrom VGAM rbetabinom
simulate_ase_counts <- function(count_matrix, mean_proportion, dispersion = 0.01) {
  # Convert mean and dispersion to beta distribution shape parameters
  # For beta-binomial: mean = alpha / (alpha + beta)
  # dispersion is related to rho = 1 / (alpha + beta + 1)
  theta <- (1 - dispersion) / dispersion
  alpha <- mean_proportion * theta
  beta <- (1 - mean_proportion) * theta
  
  # Sample from beta-binomial for each count
  ase_matrix <- matrix(
    rbetabinom(n = length(count_matrix), 
               size = as.vector(count_matrix),
               prob = mean_proportion,
               rho = dispersion),
    nrow = nrow(count_matrix),
    ncol = ncol(count_matrix)
  )
  
  return(ase_matrix)
}

#' Convert Count Matrices to Tidy Dataframe
#'
#' @param count_matrix A matrix of total counts (features x individuals)
#' @param ase_matrix A matrix of allele-specific counts (features x individuals)
#' @return A tidy dataframe with columns: feature, sample, count, ase
create_tidy_counts <- function(count_matrix, ase_matrix) {
  # Get dimensions
  n_features <- nrow(count_matrix)
  n_samples <- ncol(count_matrix)
  
  # Create dataframe
  tidy_df <- data.frame(
    Feature = rep(1:n_features, times = n_samples),
    Sample = rep(1:n_samples, each = n_features),
    Count = as.vector(count_matrix),
    alt = as.vector(ase_matrix),
    ref= as.vector(count_matrix - ase_matrix)
  )

  tidy_df["Gene"]="Gene"
  
  return(tidy_df)
}

#' Simulate Complete ASE Dataset
#'
#' @param expected_reads Expected number of reads per individual (lambda for Poisson)
#' @param n_features Number of features (rows)
#' @param n_individuals Number of individuals/samples (columns)
#' @param mean_proportion A vector of mean proportions for the beta-binomial distribution (0 to 1)
#' @param dispersion Dispersion parameter for beta-binomial (default = 0.01)
#' @return A tidy dataframe with columns: feature, sample, count, ase, proportion
simulate_ase_data <- function(expected_reads=20, n_features=50, n_individuals=100, 
                               mean_proportions=c(.25,.5,.75,.9,.99), dispersion = 0.01) {
  # Generate ASE data for each proportion
  result_list <- purrr::map(mean_proportions, function(prop) {
    # Generate total count matrix
    count_matrix <- simulate_count_matrix(expected_reads, n_features, n_individuals)
    
    # Generate ASE counts from beta-binomial
    ase_matrix <- simulate_ase_counts(count_matrix, prop, dispersion)
    
    # Convert to tidy dataframe
    tidy_df <- create_tidy_counts(count_matrix, ase_matrix)
    tidy_df["Feature"]=sub("^",paste0("Feature_Prop",prop,"_"),tidy_df$Feature)
    
    # Add proportion column
    tidy_df$proportion <- prop
    
    return(tidy_df)
  })
  
  # Combine all results
  combined_df <- do.call(rbind, result_list)
  
  return(combined_df)
}

