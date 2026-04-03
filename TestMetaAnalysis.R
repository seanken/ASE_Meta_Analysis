library(here)
library(purrr)
library(scAlleleExpression)
library(tidyr)
library(dplyr)
library(metafor)
library(ggplot2)
theme_set(theme_bw())

# Load the SimulateASE.R functions
source("/stanley/levin_asap/ssimmons/eQTL/Code/AlleleExpressionPipeline/MOMA_R/MetaAnalysis/SimulateASE.R")

#' Simulate ASE Data Multiple Times
#'
#' @param n_simulations Number of times to simulate the ASE data
#' @param expected_reads Expected number of reads per individual (lambda for Poisson)
#' @param n_features Number of features (rows)
#' @param n_individuals Number of individuals/samples (columns)
#' @param mean_proportions A vector of mean proportions for the beta-binomial distribution (0 to 1)
#' @param dispersion Dispersion parameter for beta-binomial (default = 0.01)
#' @return A tidy dataframe with an additional 'replicate' column
simulate_ase_replicate <- function(n_simulations, expected_reads = 20, n_features = 50, 
                                   n_individuals = 100, mean_proportions = c(.5, .55, .6, .7, .75, .9, .99), 
                                   dispersion = 0.01, sd_noise = 0.02) {
  # Generate n simulations
  result_list <- map(1:n_simulations, function(i) {
    mean_proportions_noise = mean_proportions + rnorm(length(mean_proportions), mean = 0, sd = sd_noise)
    mean_proportions_noise[mean_proportions_noise < 0] <- 0.01  # Ensure proportions are between 0 and 1
    mean_proportions_noise[mean_proportions_noise > 1] <- 0.99
    # Simulate ASE data
    sim_data <- simulate_ase_data(
      expected_reads = expected_reads,
      n_features = n_features,
      n_individuals = n_individuals,
      mean_proportions = mean_proportions_noise,
      dispersion = dispersion
    )
    
    # Remove Count column and create Num column
    sim_data$Count <- NULL

    
    # Gather alt and ref columns into Allele and Count
    sim_data <- pivot_longer(
      sim_data,
      cols = c(alt, ref),
      names_to = "Allele",
      values_to = "Count"
    ) %>% as.data.frame()
    sim_data["SNP"]=sim_data[,"Feature"]
    print(head(sim_data))

    
    # Run TestSNP_aod with error handling
    test_results <- tryCatch({
      TestSNP_aod(
        dat = sim_data,
        minCount = 0,
        minSamp = 0
      )
    }, error = function(e) {
      warning(paste("TestSNP_aod failed for replicate", i, ":", e$message))
      return(NULL)
    })
    
    # If test failed, return NULL
    if (is.null(test_results) || nrow(test_results) == 0) {
      return(NULL)
    }
    
    # Add replicate identifier
    test_results$replicate <- i
    test_results["Feature"]=sub("Gene_","",test_results[,"SNP"])
    dat=sim_data[,c("Feature","proportion")]
    dat=dat[!duplicated(dat$Feature),]
    test_results=inner_join(test_results,dat,by=c("Feature"="Feature"))
    print(head(test_results))
    colnames(test_results)[2]="SE"
    return(test_results)
  })
  
  # Remove NULL results from failed replicates
  result_list <- result_list[!sapply(result_list, is.null)]
  
  return(result_list)
}

#' Perform Meta-Analysis on Simulation Replicates
#'
#' @param replicate_results A list of dataframes from simulate_ase_replicate, or real data
#' @param methods A vector of methods to use for meta-analysis (e.g., c("REML", "FE", "DL"))
#' @return A named list of dataframes with meta-analyzed results for each method
meta_analyze_replicates <- function(replicate_results=NULL, methods=c("REML","FE","ML","DL","HE","HS"), nSim=10, ...) {
    if (is.null(replicate_results))
    {
        replicate_results=simulate_ase_replicate(n_simulations=nSim,...)
    }
  
  # Combine all results into one dataframe
  combined_results <- bind_rows(replicate_results)
  
  # Filter out features with missing values or insufficient replicates
  combined_results <- combined_results %>%
    filter(!is.na(Estimate), !is.na(SE), !is.na(pval), SE > 0)
  
  # Perform meta-analysis for each method
  results_list <- map(methods, function(method) {
    # Group by Feature and perform meta-analysis
    meta_results <- combined_results %>%
      group_by(Feature, proportion) %>%
      filter(n() >= 2) %>%  # Require at least 2 replicates for meta-analysis
      summarise(
        # Meta-analyze p-values using the specified method
        meta_pvalue = combine_pvalues(pval, Estimate, SE, NumSamp, method=method),
        # Average the estimates across replicates
        mean_estimate = mean(Estimate, na.rm = TRUE),
        # Count number of replicates
        n_replicates = n(),
        # Keep other useful summary statistics
        sd_estimate = sd(Estimate, na.rm = TRUE),
        min_pvalue = min(pval, na.rm = TRUE),
        max_pvalue = max(pval, na.rm = TRUE),
        # Add method identifier
        method = method,
        .groups = "drop"
      ) %>% as.data.frame()
    
    return(meta_results)
  })
  
  # Name the list elements by method
  names(results_list) <- methods
  
  return(results_list)
}

#' Function for combine p-values for meta analysis
#' 
#' @param pvalues A vector of p-values to combine
#' @param method Method to use for combining p-values
#' @param Estimate A vector of effect size estimates
#' @param SE A vector of standard errors corresponding to the estimates
#' @param NumSamp A vector of sample sizes corresponding to the estimates
#' @return Combined p-value
combine_pvalues <- function(pvalues, Estimate, SE, NumSamp, method = "REML") {
    # Add error handling
    pval <- tryCatch({
      res <- rma(yi = Estimate, vi = SE^2, method = method)
      pval_result <- coef(summary(res))
      pval_result[1, "pval"]
    }, error = function(e) {
      # If meta-analysis fails, return NA
      warning(paste("Meta-analysis failed:", e$message))
      return(NA_real_)
    })
    
    return(pval)
}

#' Calculate Metrics from Meta-Analysis Results
#'
#' @param meta_results A named list of dataframes from meta_analyze_replicates
#' @param alpha Significance threshold (default = 0.05)
#' @return A dataframe with percent significant results for each method and proportion
get_metrics <- function(meta_results, alpha = 0.05, retPlot = FALSE) {
  # Combine all results from different methods
  combined_df <- bind_rows(meta_results, .id = "method_name")
  
  # Calculate metrics by method and proportion
  metrics <- combined_df %>%
    group_by(method, proportion) %>%
    summarise(
      total_features = n(),
      n_significant = sum(meta_pvalue < alpha, na.rm = TRUE),
      n_missing = sum(is.na(meta_pvalue)),
      percent_significant = (n_significant / total_features) * 100,
      .groups = "drop"
    ) %>%
    arrange(proportion, method)

    p=ggplot(met,aes(x=method,y=percent_significant,color=factor(proportion)))+geom_point()+geom_hline(yintercept=5,linetype="dotted")
    if(retPlot)
    {
        return(p)
    }
  
  return(metrics)
}

