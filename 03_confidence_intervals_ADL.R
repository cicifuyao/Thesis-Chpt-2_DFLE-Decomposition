setwd("/wpathtoyourfile/Project")
source("Code/00_functions.R")

Expect <- function(Umat, eta_state) {
  N <- solve(diag(1, nrow(Umat)) - Umat)
  expect <- sum(N[, eta_state]) - 1
  expect
  
  Expect <- function(Umat, eta_state) {
    N <- solve(diag(1, nrow(Umat)) - Umat)
    expect <- sum(N[, eta_state]) - 1
    expect
  }
  exists("Expect")
  
  Fmat <- function(Umat) {
    N <- solve(diag(1, nrow(Umat)) - Umat)
    N
  }
  
  transitions <- function(dati_tmp) {
    data_tp <-
      melt(
        setDT(dati_tmp),
        id.vars = c("state", "age"),
        measure.vars = hstatus,
        variable.name = "state_to",
        value.name = "probs"
      )
    data_tp[, to := paste(age + 1, state_to, sep = "::"), ]
    setnames(data_tp, "state", "from")
    data_tp <-
      merge(transitions.m,
            data_tp[, c("from", "to", "probs"), with = F],
            by = c("from", "to"),
            all.x = T)
    data_tp <- setDT(na.omit(data_tp))
    data_tp
  }

  all_yrs <- sprintf("%02d", c(13, 15, 18))
  
  dir_in  <- file.path("Data", "dat_trformat")
  dir_out <- file.path("Data", "data_out_ADL")
  
  mineta <- 49
  maxeta <- 84
  
  age_init <- seq(mineta - 10, mineta + 10, 1)
  
  for (yr in all_yrs) {
    tr_file <- paste0("CHARLS_panel_ADL_", yr, ".csv")
    dat <- fread(file.path(dir_in, tr_file))
    
    sub2 <- dat[IDmax == 2, ]
    sub3 <- dat[IDmax == 3, ]
    sub4 <- dat[IDmax == 4, ]
    
    weights_m <- cbind(means.m,predict(fit.m_weights,means.m,"response"))[,c("age","Healthy","Disabled")]
    weights_f <- cbind(means.f,predict(fit.f_weights,means.f,"response"))[,c("age","Healthy","Disabled")]
    names(weights_m) <- names(weights_f) <- c("age","w_Healthy","w_Disabled")
    

    lt_female <- file.path("Data/life_tables", paste0("GBD_China_Women_", yr, ".csv"))
    lt_male   <- file.path("Data/life_tables", paste0("GBD_China_Men_", yr, ".csv"))
    col_nm <- c("age", "lx", "dx", "qx")
    
    female <- read.csv(lt_female, header=T, col.names = col_nm)
    male <- read.csv(lt_male,header=T, col.names = col_nm)
    
    weights_f <- merge(weights_f,female[,c("age","qx")],by="age")
    weights_m <- merge(weights_m,  male[,c("age","qx")],by="age")
    sr_probs.f <- merge(probs.f_chn,weights_f,by="age")
    sr_probs.m <- merge(probs.m_chn,weights_m,by="age")
    
    sr_probs.f[, surv:= (Healthy + Disabled), by = c("from","age")] 
    sr_probs.f[,states_surv:= ifelse(from=="Healthy",surv*w_Healthy,surv*w_Disabled)]
    sr_probs.f[, from_surv:= sum(states_surv),by="age"]
    sr_probs.f[, scaling_surv:= from_surv/(1-(qx)),]
    sr_probs.f[, Healthy:= Healthy/scaling_surv,]
    sr_probs.f[, Disabled:= Disabled/scaling_surv,]
    
    sr_probs.f[, surv2:= (Healthy + Disabled), 
               by = c("from","age")]
    sr_probs.f[, scaling_surv2:= 1,]
    sr_probs.f[surv2>1, scaling_surv2:= 1/surv2,]
    sr_probs.f[, Healthy:= Healthy*scaling_surv2,]
    sr_probs.f[, Disabled:= Disabled*scaling_surv2,]
    
    sr_probs.m[, surv:= (Healthy + Disabled), by = c("from","age")]
    sr_probs.m[,states_surv:= ifelse(from=="Healthy",surv*w_Healthy,surv*w_Disabled)]
    sr_probs.m[, from_surv:= sum(states_surv),by="age"]
    sr_probs.m[, scaling_surv:= from_surv/(1-(qx)),]
    sr_probs.m[, Healthy:= Healthy/scaling_surv,]
    sr_probs.m[, Disabled:= Disabled/scaling_surv,]
    
    sr_probs.m[, surv2:= (Healthy + Disabled), 
               by = c("from","age")]
    sr_probs.m[, scaling_surv2:= 1,]
    sr_probs.m[surv2>1, scaling_surv2:= 1/surv2,]
    sr_probs.m[, Healthy:= Healthy*scaling_surv2,]
    sr_probs.m[, Disabled:= Disabled*scaling_surv2,]
    
    transitions.m <- expand.grid(from=tstates,to=tstates)
    
    boot_fx <- function() {
      dati <-  as.data.frame(rbind(sub2[sample(nrow(sub2), replace = T),],
                                   sub3[sample(nrow(sub3), replace = T),],
                                   sub4[sample(nrow(sub4), replace = T),]))
      tr_format <-
        setDT(subset(
          dati,
          select = c(
            "PB030",
            "RX020",
            "FROM",
            "TO",
            "PB150",
            "PB010",
            "DB040",
            "edu",
            "region",
            "edu_mid",
            "edu_high",
            "edu_low",
            "Rural",
            "Urban",
            "weight"
          )
        ))
      names(tr_format) <-
        c(
          "pid",
          "age",
          "from",
          "to",
          "gender",
          "year",
          "area",
          "edu",
          "region",
          "edu_mid",
          "edu_high",
          "edu_low",
          "Rural",
          "Urban",
          "weight"
        ) #rename
      
      tr_format[, from2 := from, ]
      tr_format[, to2 := to, ]
      
      tr_format[, from := factor(
        from2,
        levels = c(0, 1, 2),
        labels = c("Healthy", "Disabled", "Dead")
      ), ]
      tr_format[, to := factor(
        to2,
        levels = c(0, 1, 2),
        labels = c("Healthy", "Disabled", "Dead")
      ), ]
      
      tr_format <- unique(droplevels(tr_format[complete.cases(to), , ]))
      setkey(tr_format, "pid")
      tr_id <- tr_format[J(unique(pid)), mult = "first"]
      
      f1 <-
        formula(to ~  s(age) + from  + (edu_high + edu_low) + Urban)
      
      fit.m <- vgam(
        f1,
        family = multinomial(refLevel = 1),
        data = droplevels(tr_format[tr_format$gender == 1, ]),
        weights = weight,
        trace = T,
        control = vgam.control(maxit = 50)
      )
      
      fit.f <- vgam(
        f1,
        family = multinomial(refLevel = 1),
        data = droplevels(tr_format[tr_format$gender == 2, ]),
        weights = weight,
        trace = T,
        control = vgam.control(maxit = 50)
      )
      
      #exp(coefvgam(fit.m,matrix=T))

      setkey(tr_format, "pid")
      tr_id <- droplevels(tr_format[J(unique(pid)), mult = "first"])
      
      f2 <-
        formula(from ~  s(age) + (edu_high + edu_low) + Urban)
      
      fit.m_weights <- vgam(
        f2,
        family = multinomial(refLevel = 1),
        data = droplevels(tr_format[tr_format$gender == 1, ]),
        weights = weight,
        trace = T,
        control = vgam.control(maxit = 50)
      )
      
      fit.f_weights <- vgam(
        f2,
        family = multinomial(refLevel = 1),
        data = droplevels(tr_format[tr_format$gender == 2, ]),
        weights = weight,
        trace = T,
        control = vgam.control(maxit = 50)
      )
      
      age <- paste(mineta:maxeta)
      hstatus <- c("Healthy", "Disabled")
      variables <- list(age = age, hstatus = hstatus)
      
      tstates <- levels(interaction(variables, sep = "::"))
      astates <- c("Dead")
      states <- c(tstates, astates)
      
      tmp_probs <- data.frame(state = tstates)
      setDT(tmp_probs)[, c("from", "age") := tstrsplit(
        state,
        "::",
        fixed = TRUE,
        keep = c(2, 1),
        type.convert = TRUE
      ), ]
      tmp_probs[, from := as.factor(from), ]
      # 将 tmp_probs 转换为 data.table 格式，便于高效数据操作
      # 将预测模型与人口特征结合，生成状态转移的概率分布
      probs.m <- probs.f <- tmp_probs
      
      means <-
        tr_format[, lapply(.SD, function(x)
          weighted.mean(x, w = weight, na.rm = T)), .SDcols = c("Urban", "edu_low", "edu_high"), 
          by = "gender"]
      
      probs.m <- cbind(probs.m, means[gender == 1, ])
      probs.f <- cbind(probs.f, means[gender == 2, ])
      probs.m_chn <- cbind(probs.m, predict(fit.m, probs.m, "response"))
      probs.f_chn <- cbind(probs.f, predict(fit.f, probs.f, "response"))
      means.m <- cbind(age = 49:84, means[gender == 1, ])
      means.f <- cbind(age = 49:84, means[gender == 2, ])
      
      weights_m <-
        cbind(means.m, predict(fit.m_weights, means.m, "response"))[, c("age", "Healthy", "Disabled")]
      weights_f <-
        cbind(means.f, predict(fit.f_weights, means.f, "response"))[, c("age", "Healthy", "Disabled")]
      
      names(weights_m) <-
        names(weights_f) <- c("age", "w_Healthy", "w_Disabled")
      
      
      lt_female <- file.path("Data/life_tables", paste0("GBD_China_Women_", yr, ".csv"))
      lt_male   <- file.path("Data/life_tables", paste0("GBD_China_Men_", yr, ".csv"))
      col_nm <- c("age", "lx", "dx", "qx")
      
      female <- read.csv(lt_female, header=T, col.names = col_nm)
      male <- read.csv(lt_male,header=T, col.names = col_nm)
      
      weights_f <- merge(weights_f, female[, c("age", "qx")], by = "age")
      weights_m <- merge(weights_m,  male[, c("age", "qx")], by = "age")
      
      sr_probs.f <- merge(probs.f_chn, weights_f, by = "age")
      sr_probs.m <- merge(probs.m_chn, weights_m, by = "age")
      
      sr_probs.f[, surv := (Healthy + Disabled), by = c("from", "age")]
      sr_probs.f[, states_surv := ifelse(from == "Healthy", surv * w_Healthy, surv *
                                           w_Disabled)]
      sr_probs.f[, from_surv := sum(states_surv), by = "age"]
      sr_probs.f[, scaling_surv := from_surv / (1 - (qx)), ]
      sr_probs.f[, Healthy := Healthy / scaling_surv, ]
      sr_probs.f[, Disabled := Disabled / scaling_surv, ]
      
      sr_probs.f[, surv2 := (Healthy + Disabled),
                 by = c("from", "age")]
      sr_probs.f[, scaling_surv2 := 1, ]
      sr_probs.f[surv2 > 1, scaling_surv2 := 1 / surv2, ]
      sr_probs.f[, Healthy := Healthy * scaling_surv2, ]
      sr_probs.f[, Disabled := Disabled * scaling_surv2, ]
      
      sr_probs.m[, surv := (Healthy + Disabled), by = c("from", "age")]
      sr_probs.m[, states_surv := ifelse(from == "Healthy", surv * w_Healthy, surv *
                                           w_Disabled)]
      sr_probs.m[, from_surv := sum(states_surv), by = "age"]
      sr_probs.m[, scaling_surv := from_surv / (1 - (qx)), ]
      sr_probs.m[, Healthy := Healthy / scaling_surv, ]
      sr_probs.m[, Disabled := Disabled / scaling_surv, ]
      
      sr_probs.m[, surv2 := (Healthy + Disabled),
                 by = c("from", "age")]
      sr_probs.m[, scaling_surv2 := 1, ]
      sr_probs.m[surv2 > 1, scaling_surv2 := 1 / surv2, ]
      sr_probs.m[, Healthy := Healthy * scaling_surv2, ]
      sr_probs.m[, Disabled := Disabled * scaling_surv2, ]
      
      transitions.m <- expand.grid(from = tstates, to = tstates)
      tp_m_chn <- transitions(sr_probs.m)[, geo_edu := "chn"][]
      tp_f_chn <- transitions(sr_probs.f)[, geo_edu := "chn"][]
      
      Umat_m <-
        dcast(
          setDT(tp_m_chn[, c("from", "to", "probs")][]),
          to ~ from,
          value.var = "probs",
          drop = FALSE,
          fill = 0
        )
      # 将 tp_m_chn 转换为宽表形式，生成男性的状态转移矩阵
      Umat_f <-
        dcast(
          setDT(tp_f_chn[, c("from", "to", "probs")][]),
          to ~ from,
          value.var = "probs",
          drop = FALSE,
          fill = 0
        )
      
      Umat_m <- as.matrix(Umat_m, rownames = "to")
      Umat_f <- as.matrix(Umat_f, rownames = "to")
      NM <- Fmat(Umat_m)
      NF <- Fmat(Umat_f)
      
      weights_f <-
        prop.table(xtabs(weight ~ from, data = subset(tr_id, age %in% age_init &
                                                        gender == 2)))
      weights_f <- as.numeric(weights_f)
      weights_m <-
        prop.table(xtabs(weight ~ from, data = subset(tr_id, age %in% age_init &
                                                        gender == 1)))
      weights_m <- as.numeric(weights_m)
      LE_M  <-
        Expect(Umat_m, "50::Healthy") * weights_m[1] + Expect(Umat_m, "50::Disabled") *
        weights_m[2]
      
      LE_F  <-
        Expect(Umat_f, "50::Healthy") * weights_f[1] + Expect(Umat_f, "50::Disabled") *
        weights_f[2]
      
      DLE_M <-
        sum(c(sum(NM[rownames(NM) %like% "Disabled", "50::Healthy"]), sum(NM[rownames(NM) %like% "Disabled", "50::Disabled"]) -
                1) * weights_m)
      HLE_M <-
        sum(c(sum(NM[rownames(NM) %like% "Healthy", "50::Healthy"]) - 1, sum(NM[rownames(NM) %like% "Healthy", "50::Disabled"])) *
              weights_m)
      
      DLE_F <-
        sum(c(sum(NF[rownames(NF) %like% "Disabled", "50::Healthy"]), sum(NF[rownames(NF) %like% "Disabled", "50::Disabled"]) -
                1) * weights_f)
      HLE_F <-
        sum(c(sum(NF[rownames(NF) %like% "Healthy", "50::Healthy"]) - 1, sum(NF[rownames(NF) %like% "Healthy", "50::Disabled"])) *
              weights_f)
      
      
      charlschina <- c(LE_M, HLE_M, DLE_M, LE_F, HLE_F, DLE_F)
      return(charlschina)
    }
    
    mcoptions <- list(preschedule = FALSE, set.seed = FALSE)
   
    
    getDoParWorkers()
    cl <- parallel::makeCluster(30)
    doParallel::registerDoParallel(cl)

    time_start <- Sys.time()
    
    trials <- 500
    expectancies <-
      foreach(
        i = icount(trials),
        .options.multicore = mcoptions,
        .combine = 'rbind',
        .packages = c('VGAM', 'Formula', 'data.table', 'tidyverse'),
        .errorhandling = 'pass',
        .verbose = T,
        .inorder = FALSE
      ) %dopar% {
        boot_fx()
      }
    
    stopCluster(cl)
    closeAllConnections()

    time_end <- Sys.time()
    
    gc()
    ls()
    
    dim(expectancies)

    ci <- function(theta) {
      quantile(theta, probs = c(.025, .975), type = 8)
    }
    CICH <- round(apply(expectancies, 2, ci), 2)
    time_start
    time_end
    colnames(CICH) <- c("LE_M", "HLE_M", "DLE_M", "LE_F", "HLE_F", "DLE_F")
    
    write.csv(CICH, file = file.path(dir_out, paste0("expectancies_CI_ADL_", yr, ".csv")))
  }