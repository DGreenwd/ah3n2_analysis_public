# Setting up some of the global parameters for MicroNeutralisation AC map generation 
# These are into the local .qmd environment

## Colours 
AG_colors <-c("A/DistrictOfColumbia/27/2023" = "#000000",
              "A/Catalonia/NSVH102423723/2024" = "#CC79A7",
              "A/Netherlands/10685/2024" = "#009E73",
              "A/Norway/9603/2025" = "#0072B2",
              "A/Norway/8765/2025" = "#F0E442",
              "A/Switzerland/47775/2024" = "#E69F00",
              "A/Valladolid/1187/2025" = "#0072B2")

SR_colors <- c("A/Cat/NSVH102423723/24 H3N2 Cell Ferret 06/25" = "#CC79A7",
               "A/DistrictOfColumbia/27/2023 H3 Cell F38/24" = "#000000",
               "A/Netherlands/10685/2024 H3N2 Cell Ferret 05/25" = "#009E73",
               "A/Switzerland/47775/2024 H3 Cell F43/24" = "#E69F00",
               "A/Valladolid/1187/2025 H3N2 Cell Ferret 09/25" = "#0072B2")

## Shapes
AG_shapes <-c("A/DistrictOfColumbia/27/2023" = "CIRCLE",
              "A/Catalonia/NSVH102423723/2024" = "CIRCLE",
              "A/Netherlands/10685/2024" = "CIRCLE",
              "A/Norway/9603/2025" = "CIRCLE",
              "A/Norway/8765/2025" = "CIRCLE",
              "A/Switzerland/47775/2024" = "CIRCLE",
              "A/Valladolid/1187/2025" = "TRIANGLE")

AG_shapes_plot <-c("A/DistrictOfColumbia/27/2023" = 21,
                   "A/Catalonia/NSVH102423723/2024" = 21,
                   "A/Netherlands/10685/2024" = 21,
                   "A/Norway/9603/2025" = 21,
                   "A/Norway/8765/2025" = 21,
                   "A/Switzerland/47775/2024" = 21,
                   "A/Valladolid/1187/2025" = 24)

SR_shapes <-c("A/Cat/NSVH102423723/24 H3N2 Cell Ferret 06/25" = "CIRCLE",
              "A/DistrictOfColumbia/27/2023 H3 Cell F38/24" = "CIRCLE",
              "A/Netherlands/10685/2024 H3N2 Cell Ferret 05/25" = "CIRCLE",
              "A/Switzerland/47775/2024 H3 Cell F43/24" = "CIRCLE",
              "A/Valladolid/1187/2025 H3N2 Cell Ferret 09/25" = "TRIANGLE")

## Clades
clade <- c("Vaccine", "J.2", "J.2.3", "J.2.1", "J.2.4", "K")

clade_colours <- c("Vaccine" = "#000000",
                    "J.2" = "#CC79A7",
                   "J.2.3" = "#009E73",
                   "J.2.1" = "#E69F00",
                   "J.2.4" = "#0072B2",
                   "K" = "#F0E442")