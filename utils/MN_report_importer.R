#--------------------------------------------------------------------#
# Import nAbs
#--------------------------------------------------------------------#

# Ref code: R/utils/serum_SARSCoV2_nAb-utils.R
# Branch parsing_nab-flu 

# Import nAb csvs, rename with interpretable variant names, replace censored values
# no = below lower limit of detection
# weak = at lower limit of detection, some neutalisation apparent
# compl = complete inhibition value. For four fold dilution series this is 5120 (data generated prior to "2023-07-05") or for the more recent 10 fold dilution series this is 80000.

MN_report_importer <- function(csv, vocs,
                               no = no,
                               weak = weak,
                               compl = compl) {
  
  ###
  # VOC dictionary
  z <- paste0(names(vocs), "_")
  names(z) <- as.character(vocs)
  ##
  # VOC related colnames:
  z_ic50 <- paste0("ic50_", z)
  z_status <- paste0("status_", z)
  
  
  ## Do import:
  full.mn <- read.csv(file = csv, header = T)
  
  #¢ Fix col classes - new 24/12/2021 #####
  ## MAke sure all VOC Nb-wells are numerical #####
  full.mn <- full.mn %>%
    mutate(across(contains("A6_ic50"), ~ as.numeric(.x))) %>%
    mutate(across(contains("D12_ic50"), ~ as.numeric(.x))) %>%
    mutate(across(contains("E12_ic50"), ~ as.numeric(.x))) %>%
    mutate(across(contains("H6_ic50"), ~ as.numeric(.x)))
  
  # Get start date
  start_date = min(as.Date(full.mn$start_date))
  
  
  ###### Rename VOCs properly #######
  full.mn <- full.mn %>%
    # Replace the VOCs:
    purrr::set_names(~ stringr::str_replace_all(., z))
  
  ## Dec 2021, new exports have start_date attached ####
  ## (start dates should be retained, but current causes odd behaviour)
  ## For now just remove this column.
  if("start_date" %in% colnames(full.mn)) {
    full.mn <- full.mn %>% select(! start_date) }
  
  if("X" %in% colnames(full.mn)) {
    full.mn <- full.mn %>% select(! X) }
  
  ###### Pivot longer ######
  full.mn.long <- full.mn %>% tidyr::pivot_longer(cols = ! c(workflow_id, sample_barcode, qr_code, well),
                                                  names_to = c("variant", ".value"),
                                                  names_sep = "__")
  # #### Per variant, need to: #####
  # 1. Remove plate fails
  # 2. Remove sample fails [sample status can be NA, or NOT ‘fail’]
  # 3. Add a numerical value for no, weak, complete inhibition
  # 3A. move the ‘sample_status’ annotations to the ‘automated_status’ column [some no / weak overrides from Mary]
  # 3b. change no, weak, complete inhibition to numbers in ic50 column. [values specified by user, default 5,10,5120]
  
  full.mn.long$ic50 <- as.character(full.mn.long$ic50)
  
  full.mn.long[full.mn.long$sample_status %in% "fail",]$ic50 <- "fail"
  full.mn.long[full.mn.long$plate_status %in% "fail",]$ic50 <- "fail"
  full.mn.long[full.mn.long$automated_status %in% "failed to fit model",]$ic50 <- "fail"
  
  
  full.mn.long[full.mn.long$automated_status %in% c("no inhibition") &
                 (!full.mn.long$sample_status %in% "fail"), "ic50"] <- as.character(no)
  full.mn.long[full.mn.long$automated_status %in% c("weak inhibition") &
                 (!full.mn.long$sample_status %in% "fail"), "ic50"] <- as.character(weak)
  full.mn.long[full.mn.long$automated_status %in% c("complete inhibition") &
                 (!full.mn.long$sample_status %in% "fail"), "ic50"] <- as.character(compl)
  
  # Add complete inhibition flag
  full.mn.long$complete_inhibition_value <- paste0(unname(compl))
  
  return(full.mn.long)
  
}
