#' Apply custom strata-specific or global bin edges to a pmxvpc object
#'
#' @param vpc_obj The VPC object (post-stratify, if applicable)
#' @param bins The output list from PMXbins::auto_binner, or a summary_stats dataframe
#' @param strat_col The name of the column used for stratification as a string (eg, "DOSENF"). Default is NULL for unstratified VPCs.
#' @export
applyPMXbins <- function(vpc_obj, bins, strat_col = NULL) {
  
  # 1. Safely extract the dataframe from the PMXbins object
  bin_df <- if (is.list(bins) && "summary_stats" %in% names(bins)) {
    bins$summary_stats 
  } else if (is.data.frame(bins)) {
    bins
  } else {
    stop("The 'bins' argument must be a PMXbins list output or a dataframe.")
  }
  
  # 2. Validate the new edge columns exist
  if (!all(c("bin_lower", "bin_upper") %in% names(bin_df))) {
    stop("Columns 'bin_lower' and 'bin_upper' not found in the bin data. Ensure you are using the updated PMXbins.")
  }
  
  # 3. Branch: Unstratified vs Stratified Binning
  if (is.null(strat_col)) {
    
    # --- UNSTRATIFIED (Population Level) ---
    # Combine lower and upper edges, keep unique values, and sort them
    current_breaks <- sort(unique(c(bin_df$bin_lower, bin_df$bin_upper)))
    
    # Inject the global binning layer into the VPC object
    vpc_obj <- vpc_obj %>%
      pmxvpc::binning(
        bin = "breaks", 
        breaks = current_breaks
      )
    
  } else {
    
    # --- STRATIFIED ---
    if (!(strat_col %in% names(bin_df))) {
      stop(sprintf("Stratification column '%s' not found in the bin data.", strat_col))
    }
    
    unique_strata <- unique(bin_df[[strat_col]])
    
    for (stratum_val in unique_strata) {
      
      # Extract edges for this specific stratum
      strat_bins <- bin_df[bin_df[[strat_col]] == stratum_val, ]
      current_breaks <- sort(unique(c(strat_bins$bin_lower, strat_bins$bin_upper)))
      
      # Build the stratum list dynamically (e.g., list(DOSENF = "20 mg"))
      strat_list <- list()
      strat_list[[strat_col]] <- stratum_val
      
      # Inject the strata-specific binning layer into the VPC object
      vpc_obj <- vpc_obj %>%
        pmxvpc::binning(
          stratum = strat_list, 
          bin = "breaks", 
          breaks = current_breaks, 
          by.strata = TRUE
          # Note: Add right = FALSE here as well if supported.
        )
    }
  }
  
  return(vpc_obj)
}