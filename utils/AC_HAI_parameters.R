# Setting up some of the global parameters for HAI AC map generation 
# These are into the local .qmd environment

map_1_AG_colors <- c("A/DistrictOfColumbia/27/2023"= "#000000",
                     "A/Croatia/10136RV/2023-egg" = "#000000",
                     "A/Catalonia/NSVH102423723/2024" = "#CC79A7",
                     "A/Switzerland/47775/2024" = "#E69F00",
                     "A/Netherlands/10685/2024" = "#009E73",
                     "A/Valladolid/1187/2025" = "#0072B2",
                     "A/Norway/8765/2025" = "#F0E442",
                     "A/Norway/8705/2025" = "#F0E442",
                     "A/Slovenia/49/2024" = "#bbbbbb")

map_2_AG_colors <- c("A/DistrictOfColumbia/27/2023" = "#000000",
                     "A/Croatia/10136RV/2023-egg" = "#000000",
                     "A/Catalonia/NSVH102423723/2024" = "#CC79A7",
                     "A/Valladolid/1187/2025" = "#0072B2",
                     "A/Norway/8765/2025" = "#F0E442",
                     "A/Darwin/1415/2025" = "#F0E442",
                     "A/England/174/2025" = "#bbbbbb")

map_merge_AG_colors <- c("A/DistrictOfColumbia/27/2023" = "#000000",
                         "A/Croatia/10136RV/2023-egg" = "#000000",
                         "A/Catalonia/NSVH102423723/2024" = "#CC79A7",
                         "A/Switzerland/47775/2024" = "#E69F00",
                         "A/Netherlands/10685/2024" = "#009E73",
                         "A/Valladolid/1187/2025" = "#0072B2",
                         "A/Norway/8765/2025" = "#F0E442",
                         "A/Norway/8705/2025" = "#F0E442",
                         "A/Darwin/1415/2025" = "#F0E442",
                         "A/Slovenia/49/2024" = "#bbbbbb",
                         "A/England/174/2025" = "#bbbbbb")

#define antigen shapes to distinguish those of the same subclade
map_1_AG_shapes <- c("A/DistrictOfColumbia/27/2023"= "CIRCLE",
                     "A/Croatia/10136RV/2023-egg" = "TRIANGLE",
                     "A/Catalonia/NSVH102423723/2024" = "CIRCLE",
                     "A/Switzerland/47775/2024" = "CIRCLE",
                     "A/Netherlands/10685/2024" = "CIRCLE",
                     "A/Valladolid/1187/2025" = "CIRCLE",
                     "A/Norway/8765/2025" = "CIRCLE",
                     "A/Norway/8705/2025" = "TRIANGLE",
                     "A/Slovenia/49/2024" = "CIRCLE")

map_2_AG_shapes <- c("A/DistrictOfColumbia/27/2023" = "CIRCLE",
                     "A/Croatia/10136RV/2023-egg" = "TRIANGLE",
                     "A/Catalonia/NSVH102423723/2024" = "CIRCLE",
                     "A/Valladolid/1187/2025" = "CIRCLE",
                     "A/Norway/8765/2025" = "CIRCLE",
                     "A/Darwin/1415/2025" = "BOX",
                     "A/England/174/2025" = "TRIANGLE")

map_merge_AG_shapes <- c("A/DistrictOfColumbia/27/2023" = "CIRCLE",
                         "A/Croatia/10136RV/2023-egg" = "TRIANGLE",
                         "A/Catalonia/NSVH102423723/2024" = "CIRCLE",
                         "A/Switzerland/47775/2024" = "CIRCLE",
                         "A/Netherlands/10685/2024" = "CIRCLE",
                         "A/Valladolid/1187/2025" = "CIRCLE",
                         "A/Norway/8765/2025" = "CIRCLE",
                         "A/Norway/8705/2025" = "TRIANGLE",
                         "A/Darwin/1415/2025" = "BOX",
                         "A/Slovenia/49/2024" = "CIRCLE",
                         "A/England/174/2025" = "TRIANGLE")

# Define antigen shapes for the legend
map_1_AG_shapes_plot <- c("A/DistrictOfColumbia/27/2023"= 21,
                          "A/Croatia/10136RV/2023-egg" = 24,
                          "A/Catalonia/NSVH102423723/2024" = 21,
                          "A/Switzerland/47775/2024" = 21,
                          "A/Netherlands/10685/2024" = 21,
                          "A/Valladolid/1187/2025" = 21,
                          "A/Norway/8765/2025" = 21,
                          "A/Norway/8705/2025" = 24,
                          "A/Slovenia/49/2024" = 21)

map_2_AG_shapes_plot <- c("A/DistrictOfColumbia/27/2023" = 21,
                          "A/Croatia/10136RV/2023-egg" = 24,
                          "A/Catalonia/NSVH102423723/2024" = 21,
                          "A/Valladolid/1187/2025" = 21,
                          "A/Norway/8765/2025" = 21,
                          "A/Darwin/1415/2025" = 22,
                          "A/England/174/2025" = 24)

map_merge_AG_shapes_plot <- c("A/DistrictOfColumbia/27/2023" = 21,
                              "A/Croatia/10136RV/2023-egg" = 24,
                              "A/Catalonia/NSVH102423723/2024" = 21,
                              "A/Switzerland/47775/2024" = 21,
                              "A/Netherlands/10685/2024" = 21,
                              "A/Valladolid/1187/2025" = 21,
                              "A/Norway/8765/2025" = 21,
                              "A/Norway/8705/2025" = 24,
                              "A/Darwin/1415/2025" = 22,
                              "A/Slovenia/49/2024" = 21,
                              "A/England/174/2025" = 24)


# Define serum colours based on subclade, those not of interested coloured grey and vaccines in black
map_1_SR_colors <- c("A/DistrictOfColumbia/27/2023" = "#000000",
                     "A/Croatia/10136RV/2023-egg" = "#000000",
                     "A/Slovenia/49/2024" = "#bbbbbb",
                     "A/Catalonia/NSVH102423723/2024" = "#CC79A7",
                     "A/Switzerland/47775/2024" = "#E69F00",
                     "A/Netherlands/10685/2024" = "#009E73",
                     "A/Valladolid/1187/2025" = "#0072B2")

map_2_SR_colors <- c("A/DistrictOfColumbia/27/2023" = "#000000",
                     "A/Croatia/10136RV/2023-egg" = "#000000",
                     "A/Catalonia/NSVH102423723/2024" = "#CC79A7",
                     "A/England/174/2025" = "#bbbbbb",
                     "A/Valladolid/1187/2025" = "#0072B2",
                     "A/Norway/8765/2025" = "#F0E442",
                     "A/Darwin/1415/2025" = "#F0E442")


#define serum shapes to distinguish those of the same subclade
map_1_SR_shapes <- c("A/DistrictOfColumbia/27/2023" = "CIRCLE",
                     "A/Croatia/10136RV/2023-egg" = "TRIANGLE",
                     "A/Slovenia/49/2024" = "CIRCLE",
                     "A/Catalonia/NSVH102423723/2024" = "CIRCLE",
                     "A/Switzerland/47775/2024" = "CIRCLE",
                     "A/Netherlands/10685/2024" = "CIRCLE",
                     "A/Valladolid/1187/2025" = "CIRCLE")

map_2_SR_shapes <- c("A/DistrictOfColumbia/27/2023" = "CIRCLE",
                     "A/Croatia/10136RV/2023-egg" = "TRIANGLE",
                     "A/Catalonia/NSVH102423723/2024" = "CIRCLE",
                     "A/Valladolid/1187/2025" = "CIRCLE",
                     "A/England/174/2025" = "TRIANGLE",
                     "A/Norway/8765/2025" = "CIRCLE",
                     "A/Darwin/1415/2025" = "BOX")

## Clades and colours for the second legend
clade <- c("Vaccine",
           "J.2",
           "J.2.1",
           "J.2.3",
           "J.2.4",
           "K",
           "Other")

clade_colours <- c("Vaccine" = "#000000",
                   "J.2" = "#CC79A7",
                   "J.2.1" = "#E69F00",
                   "J.2.3" = "#009E73",
                   "J.2.4" = "#0072B2",
                   "K" = "#F0E442",
                   "Other" = "#bbbbbb")