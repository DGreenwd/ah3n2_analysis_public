  
  ## Bootstrapping unpaired median FC ####
  
  
  ## Write a function ###
  median_FC <- function(cg, groups_to_FC, groups_to_FC_col, ic50_to_FC, ...) {
    medians <- cg %>%
      tibble::as_tibble() %>%
      dplyr::mutate( !!ic50_to_FC  :=  as.numeric( .data[[ic50_to_FC]]  )) %>%
      dplyr::group_by(.data[[groups_to_FC_col]]) %>%
      dplyr::summarise(
        median = median(.data[[ic50_to_FC]] , na.rm = TRUE),
        n = dplyr::n(),
        variable = !!ic50_to_FC,
        term = 
          paste("FC_", 
                paste(rev({{groups_to_FC}}), collapse = "/"),
                sep = "")) %>%
      dplyr::mutate(
        estimate = median[2] / median[1]) %>%
      tidyr::pivot_wider(
        names_from = !!c(groups_to_FC_col),
                  values_from = c(median, n),
                  names_glue = "{.name}")
    return(medians)
  }
  
  median_FC_est <- function(split, groups_to_FC, groups_to_FC_col, ic50_to_FC, ...) {
    
    cg <- rsample::analysis(split)
    median_FC(cg = cg, 
              groups_to_FC = groups_to_FC, 
              groups_to_FC_col = groups_to_FC_col, 
              ic50_to_FC = ic50_to_FC, ...)
    
  }
  
  median_FC_boot <- function(cg_selected, groups_to_FC, groups_to_FC_col, ic50_to_FC,
                             times = 100, apparent = TRUE) {
    
    cg_selected_bt <-
      rsample::bootstraps(cg_selected, times = times, apparent = apparent, strata = groups_to_FC_col) %>%
      dplyr::mutate(FC_results = purrr::map(splits, ~ median_FC_est(.x, 
                                                                    groups_to_FC = groups_to_FC,
                                                                    groups_to_FC_col = groups_to_FC_col,
                                                                    ic50_to_FC = ic50_to_FC),
                    .progress = TRUE,
                    .parallel = FALSE))
    
    
    ints_pct <- rsample::int_pctl(cg_selected_bt, FC_results)
    
    ## Add the "apparent" result to the reported CIs ##
    ints_pct <- left_join(
      cg_selected_bt %>% filter(id == "Apparent") %>%
        unnest(FC_results) %>% select(!id),
      ints_pct)
    
    # ints_bca <- rsample::int_bca(cg_selected_bt, FC_results, .fn = median_FC_est,
    #                                groups_to_FC = groups_to_FC,
    #                                groups_to_FC_col = groups_to_FC_col,
    #                                ic50_to_FC = ic50_to_FC)
    # ints <- bind_rows(ints_pct, ints_bca)
    
    ints <- ints_pct
    
    
    
    ret <- list(cg_selected_bt, ints)
    names(ret) <- c("bt", "int")
    return(ret)
  }
  
  # 
  # ###------ EXAMPLE CODE NOW ---------
  # 
  # ## define the comparison to make : 
  # groups_to_FC = c("pre", "1m")
  # groups_to_FC_col = "cohort"
  # ic50_to_FC = "ic50_FluA/H1"
  # 
  # ## Make the n=1, apparent FC ###
  # cg_selected <- cg_grp %>%
  #   filter(cohort %in% groups_to_FC) %>%
  #   ## go down to just useful rows (so bootstraps meaningful up)
  #   filter(! is.na(`ic50_FluA/H1`))
  # 
  # x <- median_FC(cg = cg_selected,
  #                groups_to_FC = groups_to_FC,
  #                groups_to_FC_col = groups_to_FC_col,
  #                ic50_to_FC = ic50_to_FC)
  # 
  # x
  # 
  # xx <- median_FC_boot(cg = cg_selected,
  #                      groups_to_FC = groups_to_FC,
  #                      groups_to_FC_col = groups_to_FC_col,
  #                      ic50_to_FC = ic50_to_FC)
  # 
  # ## the confidence intervals and FC ##
  # xx$int
  # 
  # ## the results from individual bootstraps ##
  # ## and the splits to re-create that sampling ##
  # ## are here, which can be useful for checking ##
  # ## For example, we can check `strata(cohort)` respects original data ##
  # xx$bt %>%
  #   slice_tail(n = 10) %>%
  #   select(id, FC_results) %>% unnest(FC_results)
  # 
  # 
  # ###---- ROWWISE SUMMARISE CODE NOW ####
  # 
  # # setup a tibble of the filtering and groups ##
  # ## this needs to be study / question specific ##
  # timepoints <- c("pre", "1m", "3m", "5m")
  # timepoints <- factor(timepoints, levels = timepoints)
  # ic50_to_FC_vector <- c("ic50_FluA/H1", "ic50_FluA/H3", "ic50_FluB/Vic")
  # 
  # timepoints_pairs <- tidyr::crossing(group1 = timepoints,  group2 = timepoints) %>%
  #   filter(! group1 == group2) %>%
  #   filter(! group2 == levels(timepoints)[1]) %>%
  #   filter(! group1 == levels(timepoints)[nlevels(timepoints)]) %>%
  #   filter(! (group1 == levels(timepoints)[3] & group2 == levels(timepoints)[2]) )
  # 
  # comparisons <- tidyr::crossing(timepoints_pairs,"ic50_to_FC"= ic50_to_FC_vector)
  # 
  # comparisons <- comparisons %>%
  #   mutate(groups_to_FC_col = "cohort") #%>%
  #   # rowwise() %>%
  #   # mutate(groups_to_FC = list(as.character(c(group1, group2)))) %>%
  #   # ungroup() %>%
  #   # mutate(cg = list(as_tibble(cg_grp)))
  # 
  # 
  # ## clean-up
  # rm(groups_to_FC, groups_to_FC_col, ic50_to_FC, ic50_to_FC_vector)
  # rm(timepoints)
  # 
  # ## now we can run with rowwise summarise()
  # ## within the summarise() call, filter the windowed, cohorted chronogram
  # ## then bootstrap
  # ##
  # comparisons
  # comparisons_test <- comparisons %>% slice_head(n=1)
  # 
  # 
  # ## this works ##
  # xxx <- cg_grp %>% 
  #   as_tibble() %>%
  #   filter(if_any(comparisons_test$groups_to_FC_col, ~ .x %in% c(comparisons_test$group1, comparisons_test$group2))) %>%
  #   filter(if_any(comparisons_test$ic50_to_FC, ~ ! is.na(.x))) %>%
  #   median_FC_boot(cg = .,
  #                  groups_to_FC = c(comparisons_test$group1, comparisons_test$group2),
  #                  groups_to_FC_col = comparisons_test$groups_to_FC_col,
  #                  ic50_to_FC = comparisons_test$ic50_to_FC)
  # 
  # rm(comparisons_test)
  # 
  # ## this works, but inelegant ###
  # # xxxx <- list()
  # # for(i in 1:nrow(comparisons)) {
  # #   
  # #   comparisons_test <- comparisons[i,]
  # #   
  # #   xxxx[[i]] <- cg_grp %>% 
  # #     as_tibble() %>%
  # #     filter(if_any(comparisons_test$groups_to_FC_col, ~ .x %in% c(comparisons_test$group1, comparisons_test$group2))) %>%
  # #     filter(if_any(comparisons_test$ic50_to_FC, ~ ! is.na(.x))) %>%
  # #     median_FC_boot(cg = .,
  # #                    groups_to_FC = c(comparisons_test$group1, comparisons_test$group2),
  # #                    groups_to_FC_col = comparisons_test$groups_to_FC_col,
  # #                    ic50_to_FC = comparisons_test$ic50_to_FC)
  # # }
  # 
  # ## The  purrr::pmap version is here.
  # 
  # 
  # FC_results <- pmap(comparisons, function(...) {
  #   comparisons_test <- list(...)
  #   
  #   cg_grp %>% 
  #     as_tibble() %>%
  #     filter(if_any(comparisons_test$groups_to_FC_col, ~ .x %in% c(comparisons_test$group1, comparisons_test$group2))) %>%
  #     filter(if_any(comparisons_test$ic50_to_FC, ~ ! is.na(.x))) %>%
  #     median_FC_boot(cg = .,
  #                    groups_to_FC = c(comparisons_test$group1, comparisons_test$group2),
  #                    groups_to_FC_col = comparisons_test$groups_to_FC_col,
  #                    ic50_to_FC = comparisons_test$ic50_to_FC)
  # }, .parallel = FALSE, .progress = TRUE)
  # 
  # ints <- bind_cols(
  #   comparisons,
  #   bind_rows(
  #   lapply(FC_results, function(x) {x$int})
  # )
  # )
  # 
  # 
  # 
  # 
  # ## To parallelise there are several steps to take ####
  # # 1. crate the 3 functions above.
  # # 2. strip down cg to remove irrelevant columns
  # # 1&2 let you ship the data and the task to each worker
  # # Currently furrr reckons this is an 18G transaction, which means unlikely worth the overhead.
  # ##
  # library(furrr)
  # plan(multisession, workers = 18)
  # 
  # FC_results_furrr <- future_pmap(comparisons, function(...) {
  #   comparisons_test <- list(...)
  #   
  #   cg_grp %>% 
  #     as_tibble() %>%
  #     filter(if_any(comparisons_test$groups_to_FC_col, ~ .x %in% c(comparisons_test$group1, comparisons_test$group2))) %>%
  #     filter(if_any(comparisons_test$ic50_to_FC, ~ ! is.na(.x))) %>%
  #     median_FC_boot(cg = .,
  #                    groups_to_FC = c(comparisons_test$group1, comparisons_test$group2),
  #                    groups_to_FC_col = comparisons_test$groups_to_FC_col,
  #                    ic50_to_FC = comparisons_test$ic50_to_FC)
  # }, .opts = furrr_options(globals = FALSE)#, .parallel = FALSE, .progress = TRUE
  # )
  # # ^ this fails, but usefully.