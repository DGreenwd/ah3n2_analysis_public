## Define parameters used to standardise the incoming MN and HAI data 

global_params <- list(
  # Names as they appear in the recorded system after the assay is complete
  variant_names_recorded = c("A/Columbia/27/H3N2",
                         "A/H3N2/Catalonia/NSVH102423723/2024",
                         "A/H3N2/Netherlands/10685/2024 ",
                         "A/H3N2/Valladolid/1187/2025",
                         "A/H3N2/Switzerland/47775/2024",
                         "A/H3N2/Norway/8765/2025 ",
                         "A/H3N2/Norway/09603/2025"),
  
  # limits of detection and inhibition from the assay platform 
  no_inhib = 5,
  weak_inhib = 10,
  limit_of_detection=40
)

global_params$variant_names_parsed <- make.names(global_params$variant_names_recorded)
