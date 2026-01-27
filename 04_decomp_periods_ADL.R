setwd("/pathtoyourfile/Project")
source("Code/00_functions.R")

data_dir <- "Data/data_out_ADL"

load(file.path(data_dir, "Umats_ADL_13.rda"))
Umat_f_13 <- matrices$female
Umat_m_13 <- matrices$male

load(file.path(data_dir, "Umats_ADL_15.rda"))
Umat_f_15 <- matrices$female
Umat_m_15 <- matrices$male

load(file.path(data_dir, "Umats_ADL_18.rda"))
Umat_f_18 <- matrices$female
Umat_m_18 <- matrices$male

period_left  <- c("13","15","13")
period_right <- c("15","18","18")

for (sexcode in c("m", "f")) {
  for (p in 1:3) {
    sex <- ifelse(sexcode == "m", "male", "female")
    
    Umat_left_name  <- paste0("Umats_ADL_", period_left[p], ".rda")
    Umat_left       <- local(get(load(file.path(data_dir, Umat_left_name))))
    Umat_left       <- Umat_left[[sex]]
    
    Umat_right_name <- paste0("Umats_ADL_", period_right[p], ".rda")
    Umat_right      <- local(get(load(file.path(data_dir, Umat_right_name))))
    Umat_right      <- Umat_right[[sex]]
    
    P_left <- from_U_to_trans_matrix(Umat_left) |>
      as_tibble() |>
      complete_partial_Ptibble() |>
      select(-HH,-UU)
    
    P_right <- from_U_to_trans_matrix(Umat_right) |>
      as_tibble() |>
      complete_partial_Ptibble() |>
      select(-HH,-UU)
    
    cc_p_attrition <-
      horiuchi2(
        func = partial_vec_to_ex,
        pars1 = P_left %>%
          partial_Ptibble_to_vec(),
        pars2 = P_right %>%
          partial_Ptibble_to_vec(),
        N = 20
      ) %>%
      vec_to_partial_Ptibble() %>%
      rownames_to_column("age") %>%
      #change to long format
      pivot_longer(2:5, names_to = "from_to", values_to = "cc") %>%
      mutate(
        variant = "prob attrition",
        sex = sex,
        period_left = period_left[p],
        period_right = period_right[p]
      )
    
    file.name <- paste0("cc_ADL_", period_left[p], "_", period_right[p], "_", sex)
    save(cc_p_attrition, file = file.path(data_dir, paste0(file.name, ".rda")))
  }
}
  
}