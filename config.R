global_params <- list(
  
  # Names as they appear in LIMS for MN data 
  variant_names_lims = 
    c("A/H3N2/Croatia/10136RV/2023_egg",
      "A/Columbia/27/H3N2",
      "A/H3N2/Catalonia/NSVH102423723/2024",
      "A/H3N2/Switzerland/47775/2024",
      "A/H3N2/Netherlands/10685/2024 ",
      "A/H3N2/Valladolid/1187/2025",
      "A/H3N2/Norway/09603/2025",
      "A/H3N2/Norway/8765/2025 "
    ),
  
  # Names as they appear for the HAI data
  variant_names_hai = c(
    "A/Croatia/10136RV/2023",
    "A/DistrictOfColumbia/27/2023",
    "A/Catalonia/NSVH102423723/2024",
    "A/Switzerland/47775/2024",
    "A/Netherlands/10685/2024",
    "A/Valladolid/1187/2025",
    "A/Norway/9603/2025",
    "A/Norway/8765/2025"
  ),
  
  # Names as we want them to appear in plots (line breaks)
  strainLabels = c(
    "A/Croatia/\n10136RV/2023",
    "A/DistrictOf\nColumbia/27/2023",
    "A/Catalonia/NSVH\n102423723/2024",
    "A/Switzerland/\n47775/2024",
    "A/Netherlands/\n10685/2024",
    "A/Valladolid/\n1187/2025",
    "A/Norway/\n9603/2025",
    "A/Norway/\n8765/2025"
  ),
  
  no_inhib = 5,
  weak_inhib = 10,
  limit_of_detection=40,
  
  ## HAI plot params
  hai_shape = 15,
  alpha =  0.4,
  pd = position_dodge(0.6),
  axis_text_sz = 29,
  axis_title_sz = 34,
  strip_text_sz = 28,
  stat_pvalue_sz = 4
)

# Names as they appear in MN data after being parsed 
global_params$variant_names_parsed <- make.names(global_params$variant_names_lims)


