library(dplyr)
library(rlang)

df <- data.frame(
  age = c(23, 45, 31, 35, 52),
  income = c(50000, 80000, 60000, 75000, 90000),
  gender = c("M", "F", "F", "M", "M")
)

run_ttest2 <- function(df, outcome_col, group_col) {
  outcome_sym <- sym(outcome_col)
  group_sym <- sym(group_col)
  
  df %>%
    summarise(
      test = list(t.test(!!outcome_sym ~ !!group_sym))
    ) %>%
    pull(test) %>%
    .[[1]]
}

run_ttest2(df, "income", "gender")
