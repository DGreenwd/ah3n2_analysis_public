## Helper Functions for Antigenic Cartography and Quality Control Plots can be 
## found at https://github.com/acorg/NIAID_CEIRR_antigenic_cartography_workshop2025

## Get Fitted Titers from an Antigenic Map
getFittedTiters <- function(map) {
  df <- tibble(
    "map_d" = as.numeric(as.vector(mapDistances(map))),
    "table_d" = as.vector(tableDistances(map)),
    "fitted_titer" = as.vector(
      sapply(
        1:ncol(mapDistances(map)), 
        function(x) {
          colBases(map)[x] - as.numeric(mapDistances(map)[, x])
        }
      )
    ),
    "fitted_titer_w_below" = as.vector(
      sapply(
        1:ncol(mapDistances(map)),
        function(x) {
          mapd <- as.numeric(gsub(">", "", mapDistances(map)[, x]))
          colBases(map)[x] - mapd
        }
      )
    ),
    "measured_titer" = as.vector(adjustedLogTiterTable(map)),
    sr = as.vector(matrix(
      srNames(map),
      nrow = Racmacs::numAntigens(map),
      ncol = Racmacs::numSera(map),
      byrow = T
    ))
  ) %>%
    mutate(
      below_detectable = grepl(">", table_d),
      table_d = as.numeric(gsub(">", "", table_d))
    ) %>%
    transmute(
      measured_titer = measured_titer,
      below_detectable = below_detectable,
      table_distance = table_d,
      map_distance = map_d,
      fitted_titer = fitted_titer_w_below,
      sr = sr
    )
  
  return(df)
}


## Cross validate Antigenic Map 
crossvalidateMap <- function(
    map,
    test_proportion = 0.1,
    number_of_optimizations = 100,
    number_of_replicates = 100,
    optimization_number = 1,
    options = list(dim_annealing = TRUE, ignore_disconnected = TRUE)
) {
  
  # Perform the CV testing
  cv_results <- Racmacs:::runDimensionTestMap(
    map = map,
    dimensions_to_test = mapDimensions(map, optimization_number),
    test_proportion = test_proportion,
    minimum_column_basis = minColBasis(map, optimization_number),
    fixed_column_bases = fixedColBases(map, optimization_number),
    number_of_optimizations = number_of_optimizations,
    replicates_per_dimension = number_of_replicates,
    options = options
  )
  
  # Summarise the results
  do.call(
    bind_rows,
    lapply(seq_along(cv_results$results), \(n) {
      tibble(
        measured_titer = cv_results$titers[cv_results$results[[n]]$test_indices],
        predicted_logtiter = cv_results$results[[n]]$predictions[[1]],
        titer_index = as.vector(cv_results$results[[n]]$test_indices),
        run = n
      )
    })
  ) %>% 
    mutate(
      ag_num = Racmacs:::agNumMatrix(map)[titer_index],
      sr_num = Racmacs:::srNumMatrix(map)[titer_index]
    ) %>%
    transmute(
      ag_name = agNames(map_op_10000)[ag_num],
      sr_name = srNames(map_op_10000)[sr_num],
      measured_logtiter = Racmacs:::log_titers(measured_titer, 0),
      predicted_logtiter = predicted_logtiter,
      measured_titer_type = c("numeric", "less than", "more than")[Racmacs:::titer_types_int(measured_titer)]
    )
}
