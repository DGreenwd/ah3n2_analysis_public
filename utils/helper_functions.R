## Functions
scale_y_nAb_ds10 <- function(lower_floor=1,upper_floor=2,no=5,weak=10,compl=80000,y_lab = bquote('\nVirus Neutralisation,'~IC[50]~''),...) {
  scale_y_continuous(trans='log2',
                     limits = c(no - lower_floor, compl * upper_floor),
                     breaks=c(no, weak, 40, 400, 4000, 40000),
                     labels=c("[0]", "[<40]", "40", "400", "4000", "40000"),
                     minor_breaks=c(80, 160, 800, 1600, 8000, 16000),
                     name = y_lab,
                     ...)
  
}

scale_x_nAb_ds10 <- function(lower_floor=1,upper_floor=2,no=5,weak=10,compl=80000,x_lab = bquote('\nVirus Neutralisation,'~IC[50]~''),...) {
  scale_x_continuous(trans='log2',
                     limits = c(no - lower_floor, compl * upper_floor),
                     breaks=c(no, weak, 40, 400, 4000, 40000),
                     labels=c("[0]", "[<40]", "40", "400", "4000", "40000"),
                     minor_breaks=c(80, 160, 800, 1600, 8000, 16000),
                     name = x_lab,
                     ...)
  
}

manual_annotate_vaccines_count <-
  function(cg = NULL,
           vaccine_date_stem  = "date_dose_",
           vaccine_name_stem  = "dose_",
           dose_counter = "dose_N",
           run_QC = F){

    # attributes from object
    col_calendar_date = attr(cg,"col_calendar_date")
    col_ids = attr(cg, "col_ids")

    dose_dates_long <-

      cg %>%

      # One row per participant
      group_by(!!as.symbol(col_ids)) %>%
      slice_head() %>%
      ungroup() %>%

      # Columns of interest
      select(!!as.symbol(col_ids),starts_with(vaccine_date_stem)) %>%

      # Pivot wider to ID, dose_N and date_dose_
      pivot_longer(cols = starts_with(vaccine_date_stem),
                   values_to = col_calendar_date,
                   names_to = dose_counter) %>%

      # Filter
      filter(!is.na(!!as.symbol(col_calendar_date))) %>%

      # Remove vaccine date stem
      mutate_at(vars(contains(dose_counter)), ~str_remove(.,vaccine_date_stem)) %>%

      # Ensure numeric counter
      mutate_at(vars(contains(dose_counter)), ~as.numeric(.)) %>%

      # We need to have both the calendar date and the date of vaccine column (identical data, useful for annotating)
      mutate(!!vaccine_date_stem := !!as.symbol(col_calendar_date))


    if(run_QC){

      qc_results <- list()

      # Add the names of the vaccines
      dose_names_long <-
        cg %>%

        # One row per participant
        group_by(!!as.symbol(col_ids)) %>%
        slice_head() %>%
        ungroup() %>%

        # Columns of interest
        # study id and any column that matched vaccine name stem and ends with a number
        select(!!as.symbol(col_ids),matches(paste0("^",vaccine_name_stem,"[0-9]*$"))) %>%

        # Pivot wider to ID, dose_N and date_dose_
        pivot_longer(cols = starts_with(vaccine_name_stem),
                     values_to = vaccine_name_stem,
                     names_to = dose_counter) %>%

        # Filter
        filter(!is.na(!!as.symbol(vaccine_name_stem))) %>%

        # Remove vaccine date stem
        mutate_at(vars(contains(dose_counter)), ~str_remove(.,vaccine_name_stem)) %>%

        # Ensure numeric counter
        mutate_at(vars(contains(dose_counter)), ~as.numeric(.))


      # How many have missing doses?
      # Number of rows per participant should equal number of doses, if not they have missing data
      qc_results[["doses_missing"]] <-
        dose_dates_long %>%
        left_join(.,dose_names_long,by=c(col_ids,dose_counter)) %>%
        group_by(elig_study_id) %>%
        filter(n() != max(dose_N))

      # How many have doses are out of order?
      qc_results[["doses_out_of_order"]] <-
        dose_dates_long %>%

        left_join(.,dose_names_long,by=c(col_ids,dose_counter)) %>%

        group_by(!!as.symbol(col_ids)) %>%

        # First annotate what the row order *should* be if the order of the recorded dates was sequential
        # e.g. date_dose_1 < date_dose_2 < date_dose_3
        mutate(row_order_by_date_stem = row_number()) %>%

        # Rearrange by the recorded calendar dates
        arrange(!!as.symbol(col_calendar_date),.by_group = T) %>%

        # Now annotate what the row order is based on the recorded dates
        mutate(row_order_by_recorded_dates = row_number()) %>%

        # If the two row orders do not aggree, it suggests the order of the recorded dates is not sequential
        filter(row_order_by_date_stem  != row_order_by_recorded_dates) %>%

        # Re order by recorded dose number
        arrange(!!as.symbol(dose_counter),.by_group = T)

      # How many have doses are duplicated?
      qc_results[["dose_dates_duplicated"]] <-
        dose_dates_long %>%
        left_join(.,dose_names_long,by=c(col_ids,dose_counter)) %>%
        group_by(!!as.symbol(col_ids),!!as.symbol(vaccine_date_stem)) %>%
        filter(n()>1)

      QC_message <- paste0(
        "Vaccine dose data QC\n",
        "N participants with doses missing: ", length(unique(qc_results[["doses_missing"]]$elig_study_id)),"\n",
        "N participants with doses out of order: ", length(unique(qc_results[["doses_out_of_order"]]$elig_study_id)),"\n",
        "N participants with dose dates duplicated: ", length(unique(qc_results[["dose_dates_duplicated"]]$elig_study_id))
      )

      cat(QC_message)
      return(qc_results)

    } else {


      # Join to cg skeleton (id, date)
      dose_dates_long <-
        cg %>%
        select(!!as.symbol(col_ids),
               !!as.symbol(col_calendar_date)) %>%
        left_join(.,dose_dates_long,by=c(col_ids,col_calendar_date))

      # Fill down the dose counter
      dose_dates_long <-
        dose_dates_long %>%
        group_by(!!as.symbol(col_ids)) %>%
        arrange(!!as.symbol(col_calendar_date),.by_group = T) %>%
        fill(!!as.symbol(dose_counter),.direction = "down") %>%
        ungroup()

      # For participants with any recorded vaccine, we need to add zero counts to dates prior to their first dose
      # Add zero values
      dose_dates_long <-

        dose_dates_long %>%

        # For each participant
        group_by(!!as.symbol(col_ids)) %>%

        # The dose counter is filled down, therefore NA values are either:
        # - zero (date is prior to first recorded dose)
        # - truly NA (no doses were recorded)

        mutate(!!dose_counter :=
                 case_when(
                   # Dose counter is NA & not all elements of vaccine date stem are empty (i.e. they had a recorded dose), annotate with zero
                   is.na(!!as.symbol(dose_counter)) & !all(is.na(!!as.symbol(vaccine_date_stem))) ~ 0,
                   # if else leave as is
                   T ~ !!as.symbol(dose_counter)))
      
      dose_dates_long <- 
        dose_dates_long %>%
        distinct(!!as.symbol(col_ids),
                 !!as.symbol(col_calendar_date),
                 .keep_all = TRUE)

      # Left join to input
      return(left_join(cg,dose_dates_long))

    }

  }


#----------------------------------------------#
## Unpaired fold change ####
#----------------------------------------------#

# subset_FC() - calculates the unpaired fold change on a sub-sample of the data
# unpaired_FC() - wrapper, applies subset_FC() using the boot::boot() function for bootstrapping and summarises the output
subset_FC <- function(groups, data, indices, min, max) {
  d <- data[indices, ]
  
  d[which(d$nAb <= min), "nAb"] <- 40
  d[which(d$nAb >= max), "nAb"] <- 40000
  
  num <- median(pull(d[d$x_group == groups[2], "nAb"]), na.rm = T)
  denom <- median(pull(d[d$x_group == groups[1], "nAb"]), na.rm = T)
  
  fc <- num / denom
  
  return(fc)
}
unpaired_FC <- function(df,
                        num,
                        denom,
                        y,
                        ci_type = NULL,
                        rpts = 5000,
                        min = 40,
                        max = 80000,
                        seed_no = 10) {
  # Median by group
  output <- df %>%
    filter(variant == y, x_group %in% c(denom, num)) %>%
    group_by(x_group) %>%
    summarise(median = median(nAb, na.rm = T)) %>%
    ungroup() %>%
    pivot_wider(names_from = x_group,
                values_from = median)
  
  # Add variant name
  output <- cbind(data.frame("variant" = y), output)
  
  # Get bootstrapped FC
  set.seed(seed_no)
  results <- boot(
    data = df %>% filter(variant == y),
    statistic = subset_FC,
    R = rpts,
    groups = c(denom, num),
    min = min,
    max = max
  )
  output$med <- results$t0
  
  # CI
  if (is.null(ci_type)) {
    results_ci <- boot.ci(results, type = "basic")
    output$lower_ci <- results_ci$basic[4]
    output$upper_ci <- results_ci$basic[5]
  } else{
    results_ci <- boot.ci(results, type = "bca")
    output$lower_ci <- results_ci$bca[4]
    output$upper_ci <- results_ci$bca[5]
  }
  
  return(output)
}
