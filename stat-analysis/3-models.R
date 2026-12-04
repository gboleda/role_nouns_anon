rm(list=ls()) # start clean
library(brms)
library(dplyr)
library(tidyr)
library(posterior)
library(bayesplot)
library(patchwork) # remove

######## WARNING: THIS SCRIPT CAN TAKE 1-2 DAYS TO RUN DEPENDING ON THE AVAILABLE COMPUTE ########

########################
### DEFINE FUNCTIONS ###
########################

define_formulas_with_int <- function(response_var){
  
  # named list for formulas
  random_effects <- "(1 | participant) + (1 | expected_noun) + (1 | expected_noun:image_id)"
  
  # fixed effect predictor sets -- put in a named list
  fixed_effects_main_lst <- list(
    only_typ_with_int               = "mean_typ_person_z * mean_typ_scene_z",
    #freq_famSize_with_int           = "rn_log_freq_z * famSize_z",
    #freq_famHAL_with_int            = "rn_log_freq_z * famHAL_z",
    excluding_fam_with_int          = c("mean_typ_person_z * mean_typ_scene_z", "rn_log_freq_z"),
    excluding_freq_famSize_with_int = c("mean_typ_person_z * mean_typ_scene_z", "famSize_z"),
    excluding_freq_famHAL_with_int  = c("mean_typ_person_z * mean_typ_scene_z", "famHAL_z"),
    all_famSize_with_int            = c("mean_typ_person_z * mean_typ_scene_z", "famSize_z * rn_log_freq_z"),
    all_famHAL_with_int             = c("mean_typ_person_z * mean_typ_scene_z", "famHAL_z * rn_log_freq_z")
  )
  
  # construct named formula list
  my_formulas_main_lst <- lapply(fixed_effects_main_lst, function(fixed) {
    fixed_str <- paste(fixed, collapse = " + ")
    formula_str <- paste(response_var, "~", fixed_str, "+", random_effects)
    as.formula(formula_str, env = .GlobalEnv)
  })
  
  return(my_formulas_main_lst)
}

define_formulas <- function(response_var){
  
  # named list for formulas
  random_effects <- "(1 | participant) + (1 | expected_noun) + (1 | expected_noun:image_id)"
  
  # fixed effect predictor sets -- put in a named list
  fixed_effects_main_lst <- list(
    intrcpt_only       = "1",
    only_typ           = c("mean_typ_person_z", "mean_typ_scene_z"),
    only_freq          = "rn_log_freq_z",
    only_famHAL        = "famHAL_z",
    only_famSize       = "famSize_z",
    #freq_famSize              = c("rn_log_freq_z", "famSize_z"),
    #freq_famHAL               = c("rn_log_freq_z", "famHAL_z"),
    excluding_fam      = c("mean_typ_person_z", "mean_typ_scene_z", "rn_log_freq_z"),
    excluding_freq_famSize = c("mean_typ_person_z", "mean_typ_scene_z", "famSize_z"),
    excluding_freq_famHAL  = c("mean_typ_person_z", "mean_typ_scene_z", "famHAL_z"),
    all_famSize           = c("mean_typ_person_z", "mean_typ_scene_z", "famSize_z", "rn_log_freq_z"),
    all_famHAL     = c("mean_typ_person_z", "mean_typ_scene_z", "famHAL_z + rn_log_freq_z")
  )
  
  # construct named formula list
  my_formulas_main_lst <- lapply(fixed_effects_main_lst, function(fixed) {
    fixed_str <- paste(fixed, collapse = " + ")
    formula_str <- paste(response_var, "~", fixed_str, "+", random_effects)
    as.formula(formula_str, env = .GlobalEnv)
  })
  
  return(my_formulas_main_lst)
}

define_formulas_gender <- function(response_var){
  
  # named list for formulas
  random_effects <- "(1 | participant) + (1 | expected_noun) + (1 | expected_noun:image_id)"
  
  # fixed effect predictor sets -- put in a named list
  fixed_effects_main_lst <- list(
    gend_excluding_fam  = c("mean_typ_person_z", "mean_typ_scene_z", "rn_log_freq_z", "gender")
  )
  
  # construct named formula list
  my_formulas_main_lst <- lapply(fixed_effects_main_lst, function(fixed) {
    fixed_str <- paste(fixed, collapse = " + ")
    formula_str <- paste(response_var, "~", fixed_str, "+", random_effects)
    as.formula(formula_str, env = .GlobalEnv)
  })
  
  return(my_formulas_main_lst)
}

fit_model <- function(formula, data_input, priors, model_name, fldr_name, full_path) {
  
  ## define parameters
  
  # determine sampler intensity based on model identity and directory
  is_intensive <- (model_name %in% c("intrcpt_only", "only_freq", "only_famSize")) && 
    (fldr_name == "models-with-alt")
  
  # set sampling parameters
  iter_val   <- if (is_intensive) 5000 else 2000
  warmup_val <- if (is_intensive) 2000 else 1000
  delta_val  <- if (is_intensive) 0.95 else 0.80
  
  # adapt to the cores of the computer:
  available_cores <- parallel::detectCores(logical = FALSE)
  n_chains  <- 4
  n_cores   <- 4
  n_threads <- available_cores / n_chains
  
  # filter priors for formula compatibility
  relevant_params <- get_prior(formula, data = data_input, family = bernoulli(link = "logit"))
  filtered_priors <- priors[priors$class %in% relevant_params$class, ]
  
  cat(sprintf(
    "\nFitting '%s' (%s computation) -> chains: %d | cores: %d | threads/chain: %d | iter: %d | warmup: %d | adapt_delta: %.2f\n",
    model_name, 
    ifelse(is_intensive, "intensive", "standard"), 
    n_chains, n_cores, n_threads, iter_val, warmup_val, delta_val
  ))
  
  ## fit model
  fit <- brm(
    formula = formula, 
    data = data_input, 
    family = bernoulli(link = "logit"),
    prior = filtered_priors,
    backend = "cmdstanr", 
    chains = n_chains, 
    cores = n_cores, 
    threads = threading(n_threads), 
    iter = iter_val, 
    warmup = warmup_val, 
    control = list(adapt_delta = delta_val),
    seed = 29,
    file = full_path 
  )
  
  cat(sprintf("Successfully saved model at: %s\n", full_path))
  
  return(fit)
}

estimate_models <- function(formulas, fldr, mpriors, mydf){
  for (modelname in names(formulas)) {
    print(modelname)
    filename <- paste0(modelname, ".rds")
    file_path <- file.path(fldr, filename)
    
    # old models are not overwritten by default
    if (file.exists(file_path)) {
      newname <- paste0("old-", filename)
      file_path2 <- file.path(fldr, newname)
      file.rename(file_path, file_path2)
      cat("old model file found: ", file_path, " renamed: ", file_path2)
    }
    
    fit <- fit_model(
      formula = formulas[[modelname]],
      data_input = mydf,
      priors = mpriors,
      model_name = modelname,
      fldr_name = fldr,
      full_path = file_path
    )
  }
  gc() # Clear RAM
}

add_kfold_info <- function(modelnames, fldr) {
  
  # core allocation for parallel processing (e.g., 4 cores on an 8-core system)
  num_cores <- parallel::detectCores(logical = FALSE)
  use_cores <- num_cores / 2
  
  for (modelname in modelnames) {
    message("\n--> Checking ", modelname)
    
    # Load model RDS file
    filename  <- paste0(modelname, ".rds")
    file_path <- file.path(fldr, filename)
    
    if (!file.exists(file_path)) {
      stop("File does not exist: ", file_path)
    }
    
    fit <- readRDS(file_path)
    
    # process only if K-fold criterion hasn't been computed yet
    if (is.null(fit$criteria$kfold)) {
      
      # determine sampling profile for fold refits
      is_intensive <- (modelname %in% c("intrcpt_only", "only_freq", "only_famSize")) && 
        (fldr == "models-with-alt")
      
      iter_val   <- if (is_intensive) 5000 else 2000
      warmup_val <- if (is_intensive) 2000 else 1000
      delta_val  <- if (is_intensive) 0.95 else 0.80
      chains_val <- 2  # 2 chains is ok for elpd estimation
      
      cat(sprintf(
        "--> Starting K-fold for '%s' (%s profile) | cores: %d | chains/fold: %d | iter: %d | warmup: %d | adapt_delta: %.2f\n",
        modelname,
        ifelse(is_intensive, "intensive", "standard"),
        use_cores, chains_val, iter_val, warmup_val, delta_val
      ))
      
      # add k-fold criterion 
      # (extra sampling arguments are passed directly to fold fits)
      fit <- add_criterion(
        fit,
        criterion = "kfold",
        group = "expected_noun",
        backend = "cmdstanr",
        cores = use_cores,
        chains = chains_val,
        iter = iter_val,
        warmup = warmup_val,
        control = list(adapt_delta = delta_val),
        save_fits = FALSE,  # drops sub-model fits (otherwise rds file too heavy)
        refresh = 1000,
        silent = 0
      )
      
      # Overwrite RDS to persist the calculated criterion
      saveRDS(fit, file = file_path)
      message("--> Finished and saved K-fold for ", modelname)
      
    } else {
      message("--> Group-level K-fold criterion already exists for ", modelname, ". Skipping.")
    }
  }
}

########################
### GLOBAL VARIABLES ###
########################

# priors
my_priors <- c(
  # consider using this for gerund modifiers: normal(-2, 1.5)
  set_prior("normal(0, 1.5)", class = "Intercept"),
  set_prior("normal(0, 1)", class = "b"),
  # brms automatically bounds normal priors at 0 for standard deviations
  set_prior("normal(0, 1)", class = "sd") 
)

datafolder <- "csv-files"
modelfolder_main <- "models-main"
modelfolder_alt <- "models-with-alt"
modelfolder_modif <- "models-gerund-vs-other"
for (f in c(modelfolder_main, modelfolder_alt, modelfolder_modif )){
  if (!dir.exists(f)) {
    dir.create(f)
  }
}

ifile <- "../data/responses-to-analyze.csv"
df <- read.csv(file=ifile)
cat("\nLoaded data from file", ifile)

# COLNAMES:
cols <- colnames(df)
# print without surrounding
cat(paste(cols, collapse = ", "), "\n")

# image_id, expected_noun, head_noun, head_noun_type, 
# is_role_noun, is_alt_noun, response_type, 
# answer, ntokens_answer, nchars_answer, 
# rn_log_freq_z, head_noun_lfreq_z, famSize_z, famHAL_z, mean_typ_person_z, mean_typ_scene_z, 
# ROOT1_FamSize, ROOT1_Freq_HAL, mean_typ_person, mean_typ_scene, 
# participant, list, condition, gender

############
### MAIN ###
############

### PROCESS EACH CASE ###

# A: MAIN ANALYSIS
# 1. get formulas
formulas <- define_formulas("is_role_noun")
print(names(formulas))
# 2. estimate models
#select if need be:
#mymodels = c("only_famHAL", "only_famSize", "excluding_fam", "excluding_freq_famHAL")
#formulas <- formulas[mymodels]
print(names(formulas))
estimate_models(formulas, modelfolder_main, my_priors, df)
# 3. add k-fold info
add_kfold_info(names(formulas), modelfolder_main)

# same, but with interactions
formulas <- define_formulas_with_int("is_role_noun")
print(names(formulas))
estimate_models(formulas, modelfolder_main, my_priors, df)
# 3. add k-fold info
add_kfold_info(names(formulas), modelfolder_main)

## B: with gender
# 1. get formulas
formulas <- define_formulas_gender("is_role_noun")
print(names(formulas))
# 2. estimate models
estimate_models(formulas, modelfolder_main, my_priors, df)

## C: with alternative role nouns
df_alt <- df %>%
  mutate(is_rn_alt = ifelse((is_alt_noun == 1 | is_role_noun == 1), 1, 0))
# 1. get formulas
formulas_alt <- define_formulas("is_rn_alt")
# we only need the best models - plus the intercept only model for comparison
mymodels = c("intrcpt_only", "excluding_fam", "only_typ", "all_famHAL", "excluding_freq_famHAL", "excluding_freq_famSize", "all_famSize")
formulas_alt <- formulas_alt[mymodels]
# 2. estimate models
estimate_models(formulas_alt, modelfolder_alt, my_priors, df_alt)
# 3. add k-fold info
add_kfold_info(names(formulas_alt), modelfolder_alt)

## D: gerund modifiers vs other:
df <- df %>%
  mutate(
    response_type = ifelse(response_type == "role_alt", "other", response_type),
    response_type = factor(
      response_type,
      levels = c("other", "gerund_modifier", "role_expected")
    )
  )
# count(df, response_type)
# response_type    n
# 1           other 6690
# 2 gerund_modifier  852
# 3   role_expected 5595

# weakly informative priors
priors_cat <- c(
  prior(normal(0, 1.5), class = "Intercept", dpar = "mugerundmodifier"),
  prior(normal(0, 1.5), class = "Intercept", dpar = "muroleexpected"),
  prior(normal(0, 1),   class = "b",         dpar = "mugerundmodifier"),
  prior(normal(0, 1),   class = "b",         dpar = "muroleexpected"),
  prior(normal(0, 1),   class = "sd",        dpar = "mugerundmodifier"),
  prior(normal(0, 1),   class = "sd",        dpar = "muroleexpected")
)

# model
# adapt to the cores of the computer:
available_cores <- parallel::detectCores(logical = FALSE)
n_chains  <- 4
n_threads <- available_cores / n_chains

fit_cat_full <- brm(
  formula = response_type ~ mean_typ_person_z + mean_typ_scene_z + (1 | participant) + (1 | expected_noun) + (1 | expected_noun:image_id),
  data    = df,
  family  = categorical(link = "logit", refcat = "other"),
  prior   = priors_cat,
  backend = "cmdstanr",
  chains  = 4, cores = 4, iter = 4000,
  threads = threading(n_threads), 
  control = list(adapt_delta = 0.95)
)

saveRDS(fit_cat_full, file = "models-gerund-vs-other/only_typ.rds")
