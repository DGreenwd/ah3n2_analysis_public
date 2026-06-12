##### source the package to take them out the .qmd ##### 
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(ggpubr)
library(ggforce)
#library(chronogram)
library(gtsummary)
library(gt)
library(rstatix)
library(boot)
library(patchwork)
library(DT)
library(lubridate)
library(infer)

source("config.R")

## Obtain date-id duplicates 
get_date_id_duplicates <- function(df, id_col = "elig_study_id", date_col = "calendar_date") {
  id_col_sym <- sym(id_col)
  date_col_sym <- sym(date_col)
  
  # Find duplicated keys (id_col + date_col)
  duplicates_keys <- df %>%
    count(!!id_col_sym, !!date_col_sym) %>%
    filter(n > 1) %>%
    select(!!id_col_sym, !!date_col_sym)
  
  # Join back to original df to get all rows with duplicated keys
  df %>%
    semi_join(duplicates_keys, by = c(id_col, date_col))
}


### Reformat the chronogram data into the appropriate format for plotting and statistical tests ###
reformat_data <- function(df){
  dat <-
    
    df %>%
    
    ## Add x_group
    # x_group is used to group samples on x axis in figures AND to group samples in statistical tests
    mutate(x_group = group) %>%
    
    ## Pivot to long format
    
    # Pivot nAbs to a long format (id, date, metada, variant, value (nAb)) 
    # Both ggplot and rstatix libraries which plot and apply statistical tests, require long format
    pivot_longer(cols = starts_with("ic50_"),
                 values_to = "nAb",
                 names_to = "variant") %>%
      
      ## Tidy names of variants
      
      # To help with plotting, we remove prefix/suffix
      # We also factorise to encode the ordering of the strings (ancestral -> BA.2 -> XBB.1.5 etc)
      # mutate(
      #   variant = str_remove(variant, "_ds10"),
      #   variant = str_remove(variant, "ic50_"),
      #   variant = str_replace(variant, pattern = "Omicron_BA", replacement = "BA."),
      #   variant = str_replace(variant, pattern = "wildtype", replacement = "Ancestral"),
      #   variant = factor(variant, levels = strainOrder, labels = strainLabel)
      # ) %>%
      # 
      ## Filter
      
      # to variants of interest
      filter(variant %in% strainLabel) %>%
      # Exclude NA values
      filter(!is.na(nAb),!is.na(variant))
    
    return(dat)
}




#################################################################
## Statistical test functions for paired and unpaired 
#################################################################

perform_statistical_test <- function(df, x_var, y_var, stratify_by,
                                           comparisons = NULL, paired_test = FALSE, id_var = elig_study_id) {
  
  # Facilitate colname passing
  stratify_by_q <- enquo(stratify_by)
  x_var_q <- enquo(x_var)
  y_var_q <- enquo(y_var)
  x_var_str <- rlang::as_name(x_var_q)
  id_var_q <- enquo(id_var)
  
  
  # Choose test depending on paired/unpaired
  if (paired_test) {
    test_result <- 
      
      df %>%
      # Ensure paired data - n = 2 per id * variant
      filter(!is.na(!!y_var_q)) %>%  # exclude NA values 
      group_by(!!id_var_q,!!stratify_by_q) %>% 
      filter(n()==2) %>% 
      ungroup() %>% 
      
      # Ensure arranged by ID variable
      group_by(!!stratify_by_q) %>%
      arrange(!!id_var_q,.by_group = T) %>% 
      #slice_sample(prop = 1) %>% # can use this to show its working - random order, random stats
      
      wilcox_test(
        formula = as.formula(paste0(rlang::as_name(y_var_q), " ~ ", rlang::as_name(x_var_q))),
        paired = TRUE,
        comparisons = comparisons
      ) %>%
      
      ungroup() %>% 
      mutate(method = "wilcox paired test")
  } else {
    test_result <- df %>%
      group_by(!!stratify_by_q) %>%
      wilcox_test(
        formula = as.formula(paste0(rlang::as_name(y_var_q), " ~ ", rlang::as_name(x_var_q))),
        paired = FALSE,
        comparisons = comparisons
      ) %>%
      ungroup()%>% 
      mutate(method = "wilcox unpaired test")
  }
  
  stat.test <- test_result %>%
    adjust_pvalue(method = "bonferroni") %>%
    add_significance(p.col = "p.adj") %>%
    add_significance(p.col = "p") %>%
    add_xy_position(
      x = x_var_str,
      y.trans = log2,
      fun = "max",
      scales = "fixed"
    ) %>%
    mutate(
      y.position = max(y.position, na.rm = TRUE),
      y.position = y.position*1.01,
      p.lab = format(round(p, 3), nsmall = 3),
      p.lab = gsub("0.000", "<0.001", p.lab)
    )

  # Your median calculation
  median_titer <- df %>%
    group_by(!!stratify_by_q, !!x_var_q) %>%
    summarise(
      median_value = median(!!y_var_q, na.rm = TRUE),
      lower_value = quantile(!!y_var_q,probs = 0.25, na.rm = TRUE),
      upper_value = quantile(!!y_var_q,probs = 0.75,  na.rm = TRUE),
      .groups = "drop"
    ) %>% 
    
    #### Flag if below lod
    mutate(median_value_lod = case_when(median_value < global_params$limit_of_detection ~ T,
                                        median_value > global_params$limit_of_detection ~ F)) %>% 
    
    ### Align names with rstatix naming convention, group1, group2 .... groupN
    # For each stratification group (e.g. variant) count number of groups using rownumber
    group_by(!!stratify_by_q) %>% 
    mutate(groupN = paste0("group",row_number()))

  # if anything in the result table is TRUE then re-run a chi-squared test
  chi_test_flag <- any(median_titer$median_value_lod)
  
  # #### Pivot wider so one row per stratify_by (e.g. variant) - DG ommiting as more useful as separate long tibble
  # median_titer <- median_titer %>% 
  #   
  #   pivot_wider(id_cols = !!stratify_by_q,
  #               names_from = groupN,
  #               values_from = c(median_value,median_value_lod))
  
  # stat.test <- left_join(stat.test,median_titer)

  return(list(median_titer = median_titer, wilcoxon_test = stat.test, chi_squared_test_flag = chi_test_flag))
}


#################################################################
## Chi-squared Test
#################################################################

perform_chi_test <- function(df, x_var, y_var, stratify_by, comparisons) {
  # Facilitate colname passing
  stratify_by_q <- enquo(stratify_by)
  x_var_q <- enquo(x_var)
  y_var_q <- enquo(y_var)
  x_var_str <- rlang::as_name(x_var_q)
  
  # calculate the number of values <=LOD and >LOD for each of the variants and the x_variable of interest (study or age_cohort or case. vs. control)
  tally_df <- df %>% 
    mutate(
      ic50_category = ifelse(!!y_var_q < global_params$limit_of_detection, "<LOD", ">=LOD")
    ) %>% 
    
    ## Count of detectable titres by variant, facet_group, and x_group 
    group_by(ic50_category, !!x_var_q, !!stratify_by_q,
             .drop=F) %>% # .drop=F is key to ensure explicit zero counts
    tally() 
  
  stat.test <- lapply(comparisons, function(x){
    tally_df %>% 
      # Filter to this comparison
      filter(!!x_var_q %in% x) %>% 
      # Add the group counts (group1, group2), when grouped by stratify_by_q and ic50_category, there should be one row per group 
      group_by(!!stratify_by_q,ic50_category) %>% 
      mutate(groupN = row_number()) %>% 
      ungroup() %>% 
      pivot_wider(id_cols = c(!!stratify_by_q, ic50_category), 
                  names_from = groupN,
                  names_prefix = "group",
                  values_from = n) %>% 
      
      ## Shape into 2x2 and nest by variant
      group_by(!!stratify_by_q) %>%
      nest() %>% 
      
      ## chi by facet / variant
      mutate(stats = map(data, ~(rstatix::chisq_test(x = .x[,-1])))) %>%
      unnest(cols = c(stats, data)) %>% 
      
      group_by(!!stratify_by_q) %>%
      fill(statistic,.direction = "updown") %>% 
      fill(p, .direction = "updown") %>% 
      rename(n1 = group1, n2 = group2) %>% 
      mutate(group1 = x[1], group2 = x[2])
    
  })
  
  stat.test <- stat.test%>% 
    bind_rows() %>% 
    mutate(p.lab = format(round(p, 3), nsmall = 3),
           p.lab = gsub("0.000", "<0.001", p.lab))
  
  
  # # add some additional information for p_values to match to the wilcoxon signed rank test 
  # chi_results <- chi_results %>%
  #   mutate(
  #     p_adj = p.adjust(p_value, method = "bonferroni"),
  #     significance = case_when(
  #       p_adj < 0.001 ~ "<0.001",
  #       p_adj < 0.01  ~ "<0.01",
  #       p_adj < 0.05  ~ "<0.05",
  #       TRUE         ~ "ns"
  #     )
  #   )
  
  
  return(list(chi_test = stat.test))
  
}

#################################################################
## Build plot annoation 
#################################################################

# Requires list (stat) with three elements wilcoxon_test, chi_test, and median_titre
build_plot_annotation <- function(stat,x_var, stratify_by) {
  
  # Facilitate colname passing
  stratify_by_q <- enquo(stratify_by)
  x_var_q <- enquo(x_var)
  
  if(stat$chi_squared_test_flag){
    
    # Vector of variants (stratify_by) with median < lod 
    tmp <- 
      stat$median_titer %>%
      filter(median_value_lod == T) %>% 
      group_by(!!stratify_by_q) %>% 
      slice_head() %>% 
      ungroup() %>% 
      select(!!stratify_by_q,!!x_var_q)
    
    # Extract the chi tests for these variants 
    tmp <- stat$chi_test %>% 
      filter(!!stratify_by_q %in% c(tmp %>% pull(!!stratify_by_q)),
             group2 %in% c(tmp %>% pull(!!x_var_q))) %>% 
      group_by(!!stratify_by_q) %>% 
      slice_head() %>% 
      mutate(p.lab = paste0("χ2 ",p.lab)) %>% 
      select(!!stratify_by_q,group1,group2,p.lab)
    
    # Rows update the results (using wilcox format)
    stat$plot_annotation <- stat$wilcoxon_test %>% 
      # This is the minimum set of columns required for stat_pvalue_manual()
      select(!!stratify_by_q,group1,group2,p.lab,y.position) %>% 
      # As we have a mix, should indicate which are wilcox 
      mutate(p.lab = paste0("\u0057 ",p.lab)) %>% 
      # Update the rows where chi needed
      rows_update(.,tmp, by = c("group1", "group2", "variant"))
    
    
  } else {
    stat$plot_annotation <- stat$wilcoxon_test %>% select(!!stratify_by_q,group1,group2,p.lab,y.position) %>% 
      #mutate(p.lab = paste0("\u0057 ",p.lab))
      mutate(p.lab = paste0(p.lab))
    
  }
  return(stat) 
}



#################################################################
## Plot Violin Plots for Wilcoxon Test
#################################################################

# CW to DG: currently this works well for the Wilcoxon Test 
# However, the format of the chi-squared result to do fit the format of these violins 
# Could create another function or maybe we need to adapt the out of the chi-squared results table 
# DG - pvalue_label is passed in as quoted text, couldn't get it work as a symbol! 

plot_violin_with_stats <- function(df, x_var, y_var, colour_var, facet_var = NULL, 
                                   id_var = elig_study_id, 
                                   paired = FALSE,
                                   upper_floor = 4, 
                                   df_stats = NULL, 
                                   pvalue_label = NULL,
                                   manual_pal = NULL,
                                   axis_title_x = NULL,
                                   axis_text_sz = 10, 
                                   axis_title_sz = 12,
                                   strip_text_sz = 10,
                                   stat_pvalue_sz = 2.8,
                                   y_upper_floor = NULL) {
  
  colour_var_q <- enquo(colour_var)
  id_var_q <- enquo(id_var)
  
  #print(colour_var_q)
  
  colour_var_str <- rlang::as_name(colour_var_q)
  #print(colour_var_str)
  
  pvalue_label_str <- rlang::as_name(pvalue_label)
  
  # start with ggplot
  p <- 
    df %>%
    
    ggplot(aes(x = {{ x_var }},
               y = {{ y_var }},
               colour = {{ colour_var }})) +
    
    # add violin
    geom_violin(fill = NA, alpha = 0.4) +
    
    stat_summary(
      aes(group = NULL),
      geom = "point",
      shape = 5,
      size = 1,
      col = "black",
      fun = "median"
    )
  
  
  # if paired add lines connected paired samples
  if(paired){
    p <- p + 
      geom_line(aes(group=!!id_var_q),alpha = 0.6, colour ="grey")+
      geom_point(alpha = 0.4, shape = 20, size = 0.8)
  } else {
    p <- p + ggforce::geom_sina(alpha = 0.4, shape = 20, size = 0.8)
  }
  
  # add p values and statistics if it's been provided to the function 
  if (!is.null(df_stats)) {
    p <- p +
      stat_pvalue_manual(
        df_stats,
        label = pvalue_label_str,
        y.position = "y.position",   # can also be numeric or a column
        tip.length = 0.01,
        step.increase = 0.08,
        step.group.by = c(colour_var_str),    # the x-axis grouping
        facet.by = colour_var_str,         # ensures p-values are applied per facet
        size = stat_pvalue_sz
      )
  }
  
  if (!missing(facet_var)) {
    
    facet_sym <- rlang::sym(deparse(substitute(facet_var)))
    
    p <- p +
      facet_grid(cols = vars(!!facet_sym),
                 space = "free_x",
                 scales = "free_x")
  }
  
  
  # Add labels from previous plots 
  p <- p +
    
    #labs(x = axis_title_x) +
    
    # Scaling axis and colours
    scale_y_nAb_ds10(upper_floor = upper_floor) +
    scale_color_manual(values = manual.pal, drop = T)
  
  if (!is.null(axis_title_x)) {
    p <- p + labs(x = axis_title_x)
  }
  
  # Theme
  p <- p +  
    theme_bw() +
    theme(
      axis.text.y = element_text(size = axis_text_sz / ggplot2::.pt),
      
      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        size = axis_text_sz / ggplot2::.pt
      ),
      
      axis.title = element_text(size = axis_title_sz / ggplot2::.pt),
      
      strip.text = element_text(face = "bold",
                                size = strip_text_sz / ggplot2::.pt),
      
      #strip.clip = "off", 
      
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      strip.background = element_blank(),
      legend.position = "none",
      plot.tag.position = c(0, 0.95),
      plot.tag = element_text(face = "bold"),
      plot.margin = margin(3, 0.5, 3, 3), # top, right, bottom, left in 'pt'
      
      
     panel.spacing.x = unit(0.3, "lines"),
     panel.spacing.y = unit(0.8, "lines")

      
    )
  
  return(p)
}


#################################################################
## Swimmers Plots
#################################################################
# Pivot data to long format for plotting swimmers plot data 
pivot_swimmer_plot_data <- function(df, filtered_date="2024-12-31"){
  df_long <- df %>%
    pivot_longer(
      cols = -elig_study_id,  # all columns except id
      names_to = "event_name",
      values_to = "date",
      values_drop_na = TRUE  # drop rows with NA dates
    )
  
  df_long <- df_long %>% 
    filter(date > as.Date(filtered_date))
  
  df_long <- df_long %>%
    mutate(event_code = case_when(
      grepl("date_dose", event_name, ignore.case = TRUE) ~ "D",
      grepl("assay_reported_date", event_name, ignore.case = TRUE) ~ "A",
      grepl("symptom_reported_date", event_name, ignore.case = TRUE) ~ "S",
      grepl("redcap_last_reported", event_name, ignore.case = TRUE) ~ "RT",
      grepl("pcr_proven_infection_date", event_name, ignore.case = TRUE) ~ "PI",
      grepl("date_flu_dose", event_name, ignore.case = TRUE) ~ "FV",
      TRUE ~ NA_character_  # O for Other or unknown
    )) %>% 
    filter(!is.na(event_code))
  
  
  df_long <- df_long %>%
    mutate(event_code = as.character(event_code)) %>% 
    mutate(elig_study_id = factor(elig_study_id))
  
  return(df_long)
}

# Plot a swimmers plot for a subset of the data to investigate dates 
plot_swimmer_plot <- function(df, plot_name, fig_height=14, fig_width=8, text_size=10){
  gg <- ggplot(df, aes(x = date, y = factor(elig_study_id))) +
    geom_point(aes(color = event_code, shape = event_code), size = 5) +
    scale_color_manual(
      values = c(D = "blue", A = "green", S = "purple", RT = "orange", PI ="red", FV="yellow"),
      name = "Event"
    ) +
    scale_shape_manual(
      values = c(D = 16, A = 17, S = 15, RT = 14, PI = 13, FV=20),
      name = "Event"
    ) +
    labs(
      x = "Date",
      y = "Study ID",
      title = "Events per Study ID"
    ) +
    theme_minimal() +
    theme(
      axis.text.y = element_text(size = text_size),
      legend.position = "bottom"
    )
  
  df_name <- deparse(substitute(df))
  ggsave(paste0("../plots/", plot_name ,"_swimmer_plot.png"), plot = last_plot(), width = fig_width, height = fig_height, units = "in", dpi = 300)
  
  return(gg)
}


# Set-Up comparison table for fold change 
set_up_fc_tbl <- function(groups, ic50_to_FC_vector, groups_to_FC_col = NULL){
  groupss_pairs <-
    tidyr::crossing(group1 = groups,  group2 = groups) %>%
    filter(! group1 == group2)
  
  comparisons <- tidyr::crossing(groupss_pairs,"ic50_to_FC"= ic50_to_FC_vector)
  
  comparisons <- comparisons %>% mutate(groups_to_FC_col = groups_to_FC_col)
  comparisons
  
  return(comparisons)
}


pseudo_cg <- function(x){
  # As the legacy chronogram was not generated with the chronogram package,
  # the following attributes need to be added, and columns removed
  x$dose <- NULL
  attributes(x)$col_ids <- "elig_study_id"
  attributes(x)$col_calendar_date <- "calendar_date"
  class(x)=c("cg_tbl","tbl_df","tbl","data.frame")
  return(x)
}



### Clumsy code here but removes IDs from mistmatched event without having to manually remove 
remove_mismatched_event_order <- function(df){
  # identify cases where a symptom episode is between pcr test and assay
  df_reduced <-
    df %>% filter(calendar_date > as.Date("2024-12-31")) %>% filter(
      !is.na(test_result_pcr_csu_verified) |
        !is.na(symp_present) |
        !is.na(sample_barcode_nAb_ds10)
    ) %>% select(
      elig_study_id,
      calendar_date,
      sample_barcode_nAb_ds10,
      test_result_pcr_csu_verified,
      symp_present
    ) 
  
  df_reduced <- df_reduced %>%
    mutate(
      symp_present = case_when(
        symp_present == 1 ~ "yes",
        symp_present == 0 ~ "yes",
        TRUE ~ NA_character_  # handles any other values
      )
    )
  
  df_long <- df_reduced %>%
    pivot_longer(
      cols = c("sample_barcode_nAb_ds10", "test_result_pcr_csu_verified", "symp_present"),  # all measurement columns
      names_to = "event",
      values_to = "value"
    ) %>%
    filter(!is.na(value))   
  
  df_long <- df_long %>%
    group_by(elig_study_id) %>%
    arrange(calendar_date) %>%          # earliest event first
    mutate(event_order = row_number()) %>%
    ungroup()
  
  
  df_long_check <- df_long %>%
    filter(event %in% c("test_result_pcr_csu_verified", "symp_present", "sample_barcode_nAb_ds10")) %>%
    group_by(elig_study_id) %>%
    summarise(
      event_sequence = paste(event, collapse = " > ")
    ) %>%
    ungroup()
  
  df_long_check <- df_long_check %>%
    mutate(matches_order = grepl("test_result_pcr_csu_verified > symp_present > sample_barcode_nAb_ds10", event_sequence))
  
  ids_to_check <-df_long_check %>% filter(matches_order) 
  
  return(ids_to_check)
}

## obtain date based cols for symptoms, redcap tests 
annotate_date_cols <- function(df){
  # date of last pcr proven infection
  df <- df %>%
    mutate(
      assay_barcode_present = case_when(
        !is.na(sample_barcode_nAb_ds10) ~ "yes",
        TRUE ~ "no"
      )) %>% 
    mutate(
      assay_reported_date = case_when(
        assay_barcode_present == "yes" ~ calendar_date,
        TRUE ~ NA
      )) 
  #%>%
    # mutate(
    #   symptom_episode_present = case_when(
    #     !is.na(symp_start_date) ~ "yes",
    #     TRUE ~ "no"
    #   ) ) %>% 
    # mutate(
    #   symptom_reported_date = case_when(
    #     symptom_episode_present == "yes" ~ calendar_date,
    #     TRUE ~ NA
    #   )) %>% 
    # mutate(
    #   redcap_test_present = case_when(
    #     (!is.na(test_result_crick_pipeline_redcap) |!is.na(test_result_nhs_pcr_redcap) |!is.na(test_result_lateral_flow_redcap)) ~ "yes", 
    #     TRUE ~ "no"
    #   )) %>%
    # mutate(
    #   redcap_test_date = case_when(
    #     redcap_test_present == "yes" ~ calendar_date,
    #     TRUE ~ NA
    #   )) %>% 
    # mutate(
    #   pcr_proven_infection = case_when(
    #     (!is.na(test_result_pcr_csu_verified)) ~ "yes", 
    #     TRUE ~ "no"
    #   )) %>%
    # mutate(
    #   pcr_proven_infection_date = case_when(
    #     pcr_proven_infection == "yes" ~ calendar_date,
    #     TRUE ~ NA
    #  ))
  
  return(df)
}

#################################################################
## Paired FC function 
#################################################################

# paired_FC() - calculates the paired fold change using the infer::generate() function for bootstrapping and summarises the output
paired_FC <- function(dat,
                      group_var = "cohort",
                      num = "post",
                      denom = "pre",
                      y = "nAb",
                      variant = "Ancestral",
                      rpts=100,
                      seed_no = 10){
  
  # Reformat input data and join
  dat.tmp <- left_join(
    dat %>%
      
      # Ensure numeric
      mutate_at(vars(starts_with("ic50")), as.numeric) %>%
      
      # Rows containing selected variant and group
      filter(variant == !!rlang::enquo(variant), !!rlang::ensym(group_var) == !!rlang::enquo(num)) %>%
      
      # Select and rename y data as numerator
      select(elig_study_id, variant, num = !!rlang::enquo(y)),
    
    dat %>%
      
      # Ensure numeric
      mutate_at(vars(starts_with("ic50")), as.numeric) %>%
      
      # Rows containing selected variant and group
      filter(variant == !!rlang::enquo(variant),!!rlang::ensym(group_var) == !!rlang::enquo(denom)) %>%
      
      # Select and rename y data as denominator
      select(elig_study_id,variant, denom = !!rlang::enquo(y)))
  
  # Calculate group medians
  group_medians <- dat.tmp %>%
    summarise(num_median = median(num,na.rm=T),
              denom_median = median(denom,na.rm=T))
  
  # Set seed
  set.seed(seed_no)
  
  # Calculate paired FC with bootstrap resampling
  
  # Note: The maximum ic50 of the assay 80,000. 
  # To avoid artificially inflating the FC we set these to 40,000.
  ######### Note for future DG - add in the below detection threshold!!!!! ##########
  inferFC <- dat.tmp %>%
    mutate(num = case_when(num >= 80000 ~ 40000,
                           num < 40 ~ 40,
                           T ~ num),
           denom = case_when(denom >= 80000 ~ 40000,
                             denom < 40 ~ 40, # meant to be denom?? 
                             T ~ denom),
           Fold_ic50 = num/denom) %>%
    infer::specify(response = Fold_ic50) %>%
    infer::generate(reps = rpts, type = "bootstrap") %>%
    infer::calculate(stat = "median")
  
  
  # # check
  # res <- data.frame(
  #   variant = variant,
  #   num_median = group_medians$num_median,
  #   denom_median = group_medians$denom_median,
  #   num = num, 
  #   denom = denom, 
  #   Fold_ic50 = median(inferFC$stat),
  #   lower_ci = inferFC %>% infer::get_confidence_interval(level = 0.95) %>% pull(lower_ci),
  #   upper_ci = inferFC %>% infer::get_confidence_interval(level = 0.95) %>% pull(upper_ci)
  # )
  # 
  # res <- res %>%
  #   mutate(
  #     text.label = paste0("FC ", round(Fold_ic50,1), " [", round(lower_ci,1), "-", round(upper_ci,1), "]"),
  #     label = paste0("FC=", round(Fold_ic50,1), "\n[", round(lower_ci,1), "-", round(upper_ci,1), "]")
  #   )
  
  # Summarise results
  res <- data.frame(variant=variant,
                    num = num,
                    denom = denom,
                    group_medians,
                    Fold_ic50 = median(inferFC$stat),
                    inferFC %>% infer::get_confidence_interval(level = 0.95))

  # Format for use in text/plots
  res$text.label <- res %>%
    mutate(across(where(is.numeric),round, 1)) %>%
    mutate(label = paste0("FC ",Fold_ic50, " [",lower_ci, "-",upper_ci, "]")) %>%
    pull(label)

  res$label <- res %>%
    mutate(across(where(is.numeric),round, 1)) %>%
    mutate(label = paste0("FC=",Fold_ic50, "\n[",lower_ci, "-",upper_ci, "]")) %>%
    pull(label)
  # 
  return(res)
}
