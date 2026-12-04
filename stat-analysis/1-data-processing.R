rm(list=ls()) # start clean

library(dplyr)
library(tidyr)
library(ggplot2)
library(readr)
library(stringr)
library(purrr)

### FUNCTIONS ###

# define function for special cases
handle_special_cases <- function(head_noun, expected_noun, image_id, answer) {
  
  answer <- tolower(answer)
  # Regex pattern matching specified musician image substrings
  musician_pattern <- "trumpeter00|trumpeter10|guitarist00|guitarist10|pianist00|pianist10|singer10|violinist00|violinist10"
  player_pattern <- "trumpet player|guitar player|piano player|violin player"
  
  case_when(
    
    # Musician logic based on image_id
    head_noun == "musician" ~ if_else(grepl(musician_pattern, image_id), 1, 0),
    
    # Warrior logic (accept all except gladiator00)
    head_noun == "warrior"  ~ if_else(!grepl("gladiator00", image_id), 1, 0),
    
    # Musician logic based on image_id
    head_noun == "player" ~ if_else(grepl(player_pattern, answer), 1, 0),
    
    # Operator logic (accept all except exact answer "operator")
    head_noun == "operator" ~ if_else(expected_noun == "cashier" & answer != "operator", 1, 0),
    
    # Default fallback
    TRUE ~ 0
  )
  
}

### FOLDERS AND FILES ###

datafolder <- "../data/"

# subject responses: referring expressions
re_file <- paste0(datafolder, "re_compiled3_corrected.csv")
# subject responses: typicality judgments
typ_file <- paste0(datafolder, "typ_compiled.csv")
df_re_unproc <- read.csv(file=re_file)
df_typ <- read.csv(file=typ_file)
df_report <- df_re_unproc %>%
  filter(stimuli_type == "test")

# database with frequency and family size information
lex_file <- paste0(datafolder, "freq_family_size_person_nouns.csv")
df_lex <- read.csv(file=lex_file)

# alternative nouns
alt_file <- paste0(datafolder, "alternatives-to-role-nouns.tsv")
alternative_nouns <- read_tsv(alt_file, show_col_types = FALSE) %>%
  # Remove rows containing "0" or empty values
  filter(!grepl("^0$", str_trim(as.character(corrected_alternative))), !is.na(corrected_alternative)) %>%
  rename(potential_noun = alternative_for)

# gerunds
gerund_file <- paste0(datafolder, "nouns-gerunds.csv")
df_gerunds <- read_tsv(file = gerund_file, show_col_types = FALSE)

### INITIAL DF PROCESSING ###

# select only test items
df <- df_re_unproc %>%
  filter(stimuli_type == "test") %>%
  select(image_id, expected_noun, head_noun, head_noun_type, answer,
         parsed, participant, condition, gender, list)
rm(df_re_unproc)

### LEXICAL VARIABLES ###

# We are working with frequency and morphological family size of role nouns.
# We z-score the values to aid model estimation and interpretability
# This needs to be done at the level of the whole lexicon of person names, not only the role nouns
df_lex <- df_lex %>%
  mutate(log_freq_z = as.numeric(scale(log_frequency))) %>%
  mutate(famSize_z = as.numeric(scale(ROOT1_FamSize))) %>%
  mutate(famHAL_z = as.numeric(scale(ROOT1_Freq_HAL)))

# We add two frequency columns: 1) frequency of the expected noun, 2) frequency of the head noun
# they will serve different purposes in the analysis
freqs <- df_lex %>% select(word, log_frequency, log_freq_z)
df <- df %>%
  left_join(freqs, by = c("expected_noun" = "word")) %>%
  rename(rn_log_freq_z = log_freq_z) %>%
  select(-log_frequency) %>% # otherwise we end up with 2 freq columns
  left_join(freqs, by = c("head_noun" = "word")) %>%
  rename(head_noun_lfreq_z = log_freq_z) %>%
  select(-log_frequency)
rm(freqs)
# sum(df$expected_noun=="") # there are 0 rows without exp noun

# And of course the two family size info columns
fams <- df_lex %>% select(word, famSize_z, famHAL_z, ROOT1_FamSize, ROOT1_Freq_HAL)
df <- df %>%
  left_join(fams, by = c("expected_noun" = "word"))
rm(fams)


### TYPICALITY ###

## 1. calculate image means, impute missing data, and standardize

df_image_means <- df_typ %>%
  # group by both the image and what was shown
  group_by(image_id, condition, shown) %>%
  # calculate the mean
  summarize(mean_rating = mean(typicality_rating, na.rm = TRUE), .groups = "drop") %>%
  # pivot so 'person' and 'scene' become their own columns
  pivot_wider(
    names_from = shown,
    values_from = mean_rating,
    names_prefix = "mean_typ_"
  ) %>%
  # impute the mean for missing data
  # (there was an error and we didn't get scene typicality ratings for 'boxer')
  mutate(across(c(mean_typ_person, mean_typ_scene),
                ~ ifelse(is.na(.), mean(., na.rm = TRUE), .))) %>%
  # create z-scored columns
  mutate(across(c(mean_typ_person, mean_typ_scene),
                ~ as.numeric(scale(.)),
                .names = "{.col}_z"))

## 2. add to the main dataframe
df <- df %>%
  # this looks for 'image_id' in both dataframes and matches them:
  left_join(df_image_means %>% select(-condition), by = "image_id")


### ANSWER LENGTH ###

df <- df %>%
  # add answer length (in number of tokens)
  mutate(ntokens_answer = str_count(parsed, "'token':")) %>%
  # add answer length (in number of characters)
  mutate(nchars_answer = str_length(answer))


### ANSWER TYPES: STRICT vs WITH ALTERNATIVES ###

# strict
df <- df %>%
  mutate(is_role_noun = as.numeric(head_noun_type == "role_expected"))

# alternative nouns
# parse entries (list)
alternative_nouns <- alternative_nouns %>%
  # Clean square brackets/quotes and split comma-separated items into R vectors
  mutate(
    alt_list = corrected_alternative %>%
      str_squish() %>% 
      str_remove_all("[\\[\\]'\"]") %>% 
      str_split("\\s*,\\s*")
  )

alternative_nouns_expanded <- alternative_nouns %>%
  select(head_noun, alt_for = alt_list, corrected_alternative) %>% 
  unnest(alt_for) %>% 
  distinct() %>%
  mutate(is_alt_noun = 1)

# Extract standard pairs from alternative_nouns_expanded (excluding special case placeholders)
alt_pairs <- alternative_nouns_expanded %>%
  # special cases are handled below (via handle_special_cases())
  filter(corrected_alternative != "SPECIAL_CASE") %>%
  select(head_noun, alt_for, is_alt_noun) %>%
  distinct()
rm(alternative_nouns_expanded, alternative_nouns)

# merge data
df <- df %>%
  left_join(alt_pairs, by = c("head_noun" = "head_noun", "expected_noun" = "alt_for")) %>%
  mutate(
    is_alt_noun = case_when(
      # evaluate special cases using full row
      head_noun %in% c("musician", "warrior", "operator", "player") ~ handle_special_cases(head_noun, expected_noun, image_id, answer),
      # standard cases set via standard left_join match
      TRUE ~ coalesce(is_alt_noun, 0)
    )
  ) %>%
  # adding a 3rd category to head_noun_type
  mutate(head_noun_type = if_else(is_alt_noun == 1, "role_alt", head_noun_type))

rm(alt_pairs)


### GERUND MODIFIER LOGIC ###

# We:
# - check that value in 'expected_noun' of df coincides with 'role_nouns' of df_gerunds
# - check that 'answer' in df contains 'head_noun' immediately followed by one of the
#   comma-separated expressions in 'gerund', OR one of those expressions immediately
#   followed by 'head_noun' (no intervening words allowed; extra words before or after are ok).
df <- df %>%
  # Join valid gerund expressions onto each trial using the target role noun
  left_join(df_gerunds, by = c("expected_noun" = "role_nouns")) %>%
  # rowwise() forces R to evaluate mutate() one row at a time; needed
  # because str_split_1() and custom regex patterns depend on each row's strings
  rowwise() %>%
  mutate(
    # Verify that both a gerund list and a valid head_noun exist for this row
    has_gerund_entry = !is.na(gerund) & gerund != "NA" & nchar(str_trim(gerund)) > 0,
    has_head_noun    = !is.na(head_noun) & head_noun != "NA" & nchar(str_trim(head_noun)) > 0,
    
    # Split comma-separated gerunds, trim whitespace, drop blanks, and build an OR regex
    gerund_regex = if (has_gerund_entry && has_head_noun) {
      g_terms <- str_trim(str_split_1(gerund, ","))
      g_terms <- g_terms[nchar(g_terms) > 0]
      if (length(g_terms) > 0) {
        paste(str_escape(tolower(g_terms)), collapse = "|")
      } else {
        NA_character_
      }
    } else {
      NA_character_
    },
    
    # Build regex requiring head_noun and gerund to be directly adjacent (separated only by
    # whitespace \s+, with no words in between), while allowing extra words before or after:
    #   1) head_noun + gerund (e.g., "nun boxing", "woman knitting with boxing gloves", but not "nun wearing boxing gloves")
    #   2) gerund + head_noun (e.g., "boxing grandma", "old knitting man")
    full_pattern = if (!is.na(gerund_regex)) {
      head_pattern <- str_escape(tolower(str_trim(head_noun)))
      paste0(
        "\\b", head_pattern, "\\s+(", gerund_regex, ")\\b|",
        "\\b(", gerund_regex, ")\\s+", head_pattern, "\\b"
      )
    } else {
      NA_character_
    },
    
    # Check whether the lowercased participant answer matches either adjacent order
    has_valid_gerund = if (!is.na(full_pattern) && !is.na(answer)) {
      str_detect(tolower(answer), full_pattern)
    } else {
      FALSE
    }
  ) %>%
  ungroup() %>% # Turn off rowwise() mode before vectorized operations
  mutate(
    # Convert logical match flag to 1/0 integer
    has_valid_gerund = as.integer(has_valid_gerund),
    # Classify response into mutually exclusive categories
    response_type = case_when(
      has_valid_gerund == 1             ~ "gerund_modifier",
      head_noun_type == "role_expected" ~ "role_expected",
      head_noun_type == "role_alt"      ~ "role_alt",
      TRUE                              ~ "other"
    )
  ) %>%
  # Drop intermediate helper columns
  select(-gerund, -has_gerund_entry, -has_head_noun, -gerund_regex, -full_pattern)

### FINAL DATA TO FILE ###

df <- df %>%
  select(image_id, expected_noun, head_noun, head_noun_type, 
         is_role_noun, is_alt_noun, response_type,
         answer, ntokens_answer, nchars_answer,
         rn_log_freq_z, head_noun_lfreq_z,
         famSize_z, famHAL_z,
         mean_typ_person_z, mean_typ_scene_z,
         ROOT1_FamSize, ROOT1_Freq_HAL,
         mean_typ_person, mean_typ_scene, 
         participant, list, condition, gender)

ofile <- "../data/responses-to-analyze.csv"
write_csv(df, ofile)

print("Before processing:")
overview_tbl <- tibble(
  metric = c(
    "Total trials (rows)",
    "Unique participants",
    "Unique target role nouns (expected_noun)",
    "Unique target images (image_id)",
    "Unique head nouns produced (head_noun)",
    "Experimental lists"  ),
  count = c(
    nrow(df_report),
    n_distinct(df_report$participant),
    n_distinct(df_report$expected_noun),
    n_distinct(df_report$image_id),
    n_distinct(df_report$head_noun),
    n_distinct(df_report$list)
  )
)
print(overview_tbl)

print("After processing:")
overview_tbl <- tibble(
  metric = c(
    "Total trials (rows)",
    "Unique participants",
    "Unique target role nouns (expected_noun)",
    "Unique target images (image_id)",
    "Unique head nouns produced (head_noun)",
    "Experimental lists"  ),
  count = c(
    nrow(df),
    n_distinct(df$participant),
    n_distinct(df$expected_noun),
    n_distinct(df$image_id),
    n_distinct(df$head_noun),
    n_distinct(df$list)
  )
)

print(overview_tbl)

cat("\nSaved data in file", ofile)
