# data

- `alternatives-to-role-nouns.csv`: file with alternatives to role nouns, such as "server" for "waiter", for the analysis in Section 5.1. Automatically compiled and manually checked. Information gets added to file `responses-to-analyze.csv` via `1-data-processing.R`.

- `freq_family_size_person_nouns.csv`: file with frequency (log_frequency, from SUBTLEX-US) and morphological family size information (ROOT1_FamSize and ROOT1_Freq_HAL, from MorphoLex), to add to the subject data. ROOT1_FamSize = type-based size, ROOT1_Freq_HAL = token-based size. See Section 3.4.2 for details. Information gets added to file `responses-to-analyze.csv` via `1-data-processing.R`.

- `nouns-gerunds.csv`: gerund modifiers that were accepted for the analysis in Section 5.2. Information gets added to file `responses-to-analyze.csv` via `1-data-processing.R`.

- `manually_checked_head_noun.csv`: manual corrections to the automatic processing of head nouns (see Section 3.4.1). Already integrated into `re_compiled3_corrected.csv`.

- `re_compiled3_corrected.csv`: data for referring expressions collected from Prolific, after quality filters (see Section 3.4.1). The data gets processed and added to file `responses-to-analyze.csv` via `1-data-processing.R`.

- `responses-to-analyze.csv`: this is the **main file for the analyses**. It can be created automatically from the information in the other files in this folder, via `1-data-processing.R` in folder `stat-analysis`.

- `typ_compiled.csv`: typicality judgments collected from Prolific, after participant filters. The data gets processed and added to file `responses-to-analyze.csv` via `1-data-processing.R`.
