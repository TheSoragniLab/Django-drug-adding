
# ============================================================
# DRUG METADATA PIPELINE - EASY RUN VERSION v7
# PubChem + ClinicalTrials.gov + openFDA
#
# HOW TO USE:
#   1. Open this file in RStudio.
#   2. Change DRUG_NAME at the very bottom.
#   3. Source the entire file.
#
# Example:
#   DRUG_NAME <- "K02288"
# ============================================================


# ============================================================
# 0. SETTINGS
# ============================================================

OUTPUT_DIR <- "~/Desktop/CID check"
DRUG_LOCATION <- "Soragni lab"

# Optional curated MSSR aliases.
# Add only aliases you have verified as true drug/common/development names.
# Format:
#   "Entered drug name" = "Verified alternate name"
#
# Examples:
# MANUAL_MSSR_ALIASES <- c(
#   "HDM201" = "Siremadlin",
#   "Vepdegestrant" = "ARV-471"
# )
#
# Leave empty if you do not want to maintain a manual alias list.
MANUAL_MSSR_ALIASES <- c()

if (!dir.exists(path.expand(OUTPUT_DIR))) {
  dir.create(path.expand(OUTPUT_DIR), recursive = TRUE)
}


# ============================================================
# 1. SMALL HELPERS
# ============================================================

`%||%` <- function(x, y) {
  if (is.null(x) || length(x) == 0) y else x
}


normalize_drug_name <- function(x) {
  x <- tolower(trimws(as.character(x)))
  gsub("[^a-z0-9]", "", x)
}


empty_trials_table <- function() {
  tibble::tibble(
    NCT_ID = character(),
    Brief_Title = character(),
    Official_Title = character(),
    Overall_Status = character(),
    Interventions = character()
  )
}


# ============================================================
# 2. PUBCHEM
# ============================================================

get_pubchem_cid <- function(drug_name) {

  url <- paste0(
    "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/",
    URLencode(drug_name, reserved = TRUE),
    "/cids/JSON"
  )

  result <- tryCatch(
    jsonlite::fromJSON(url),
    error = function(e) NULL
  )

  cids <- result$IdentifierList$CID %||% NULL

  if (is.null(cids) || length(cids) == 0) {
    return(NA_character_)
  }

  as.character(cids[[1]])
}


get_pubchem_synonyms <- function(cid) {

  url <- paste0(
    "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/",
    cid,
    "/synonyms/JSON"
  )

  result <- tryCatch(
    jsonlite::fromJSON(url),
    error = function(e) NULL
  )

  if (
    is.null(result) ||
    is.null(result$InformationList$Information$Synonym)
  ) {
    return(character(0))
  }

  unique(
    as.character(
      result$InformationList$Information$Synonym[[1]]
    )
  )
}


# ============================================================
# 3. SAFE CLINICAL ALIASES
#
# Prevents database identifiers / short PDB-like codes such
# as A3F from creating false ClinicalTrials.gov matches.
# ============================================================

get_clinical_aliases <- function(drug_name, synonyms) {

  aliases <- unique(
    trimws(
      as.character(
        c(drug_name, synonyms)
      )
    )
  )

  aliases <- aliases[
    !is.na(aliases) &
      aliases != ""
  ]

  # CAS numbers
  aliases <- aliases[
    !grepl(
      "^[0-9]{2,7}-[0-9]{2}-[0-9]$",
      aliases
    )
  ]

  # Common database identifiers
  aliases <- aliases[
    !grepl(
      "^(CHEMBL|CID|SID|DB|DTXSID|DTXCID|SCHEMBL|UNII|NSC|MFCD)[-_ ]?[A-Z0-9]+$",
      aliases,
      ignore.case = TRUE
    )
  ]

  # URLs
  aliases <- aliases[
    !grepl(
      "^https?://|^www\\.",
      aliases,
      ignore.case = TRUE
    )
  ]

  # Short PDB-like identifiers: A3F, B7Q, X12, etc.
  # Never remove the user's original drug name.
  short_identifier <- grepl(
    "^[A-Z0-9]{2,4}$",
    aliases
  )

  aliases <- aliases[
    !short_identifier |
      normalize_drug_name(aliases) ==
        normalize_drug_name(drug_name)
  ]

  # Very long names are usually systematic chemical names.
  aliases <- aliases[
    nchar(aliases) <= 60
  ]

  # Always keep the requested drug name first.
  unique(
    c(
      drug_name,
      aliases
    )
  )
}


# ============================================================
# 4. MSSR NAME
#
# SAFE RULE:
#   - Do NOT guess an MSSR alternate name from raw PubChem
#     synonyms because PubChem also contains vendor, registry,
#     database and catalog identifiers.
#   - Use a manually verified alias when one is provided.
#   - Otherwise use the entered drug name only.
#
# This prevents false outputs such as:
#   MFCD26936347
#   orb1226290
#   GLXC-03482
#   RefChem:924031
# ============================================================

make_mssr_name <- function(
  drug_name,
  manual_aliases = MANUAL_MSSR_ALIASES
) {

  # No curated aliases available
  if (
    is.null(manual_aliases) ||
    length(manual_aliases) == 0 ||
    is.null(names(manual_aliases))
  ) {
    return(drug_name)
  }

  # Match entered drug name case-insensitively
  matched_name <- names(manual_aliases)[
    tolower(names(manual_aliases)) ==
      tolower(drug_name)
  ]

  if (length(matched_name) == 0) {
    return(drug_name)
  }

  alias <- unname(
    manual_aliases[
      matched_name[[1]]
    ]
  )

  if (
    is.na(alias) ||
    trimws(alias) == "" ||
    tolower(trimws(alias)) ==
      tolower(trimws(drug_name))
  ) {
    return(drug_name)
  }

  paste0(
    drug_name,
    " (",
    trimws(alias),
    ")"
  )
}


# ============================================================
# 5. CLINICALTRIALS.GOV
# ============================================================

get_clinical_trials <- function(
  drug_name,
  synonyms = character(0)
) {

  search_terms <- get_clinical_aliases(
    drug_name,
    synonyms
  )

  # Limit query size but keep the primary drug name first.
  search_terms <- head(search_terms, 10)

  if (length(search_terms) == 0) {
    return(empty_trials_table())
  }

  query <- paste(
    paste0('"', search_terms, '"'),
    collapse = " OR "
  )

  url <- paste0(
    "https://clinicaltrials.gov/api/v2/studies?query.term=",
    URLencode(query, reserved = TRUE),
    "&pageSize=100"
  )

  result <- tryCatch(
    jsonlite::fromJSON(
      url,
      simplifyVector = FALSE
    ),
    error = function(e) {
      message(
        "ClinicalTrials.gov query failed: ",
        e$message
      )
      NULL
    }
  )

  if (
    is.null(result) ||
    is.null(result$studies) ||
    length(result$studies) == 0
  ) {
    return(empty_trials_table())
  }

  rows <- lapply(
    result$studies,
    function(study) {

      protocol <- study$protocolSection %||% list()
      identification <- protocol$identificationModule %||% list()
      status <- protocol$statusModule %||% list()
      arms <- protocol$armsInterventionsModule %||% list()

      interventions <- arms$interventions %||% list()

      intervention_names <- if (length(interventions) == 0) {
        character(0)
      } else {
        vapply(
          interventions,
          function(x) x$name %||% NA_character_,
          character(1)
        )
      }

      tibble::tibble(
        NCT_ID =
          identification$nctId %||% NA_character_,
        Brief_Title =
          identification$briefTitle %||% NA_character_,
        Official_Title =
          identification$officialTitle %||% NA_character_,
        Overall_Status =
          status$overallStatus %||% NA_character_,
        Interventions =
          paste(
            intervention_names[!is.na(intervention_names)],
            collapse = "; "
          )
      )
    }
  )

  dplyr::bind_rows(rows)
}


# ============================================================
# 6. FILTER RELEVANT TRIALS
#
# A study is retained only when one of its INTERVENTION names
# exactly matches a safe drug alias after normalization.
# ============================================================

filter_relevant_trials <- function(
  trials_raw,
  drug_name,
  synonyms = character(0)
) {

  if (
    is.null(trials_raw) ||
    nrow(trials_raw) == 0
  ) {
    return(trials_raw)
  }

  safe_aliases <- get_clinical_aliases(
    drug_name,
    synonyms
  )

  alias_norm <- unique(
    normalize_drug_name(safe_aliases)
  )

  relevant <- vapply(
    seq_len(nrow(trials_raw)),
    function(i) {

      intervention_text <- trials_raw$Interventions[i]

      if (
        is.na(intervention_text) ||
        intervention_text == ""
      ) {
        return(FALSE)
      }

      intervention_names <- trimws(
        unlist(
          strsplit(
            intervention_text,
            ";",
            fixed = TRUE
          )
        )
      )

      intervention_norm <- normalize_drug_name(
        intervention_names
      )

      any(
        intervention_norm %in% alias_norm
      )
    },
    logical(1)
  )

  trials_raw[
    relevant,
    ,
    drop = FALSE
  ]
}


# ============================================================
# 7. FDA APPROVAL
#
# A positive Drugs@FDA match is treated as "Yes".
# No match is treated as "No" to preserve the current Django
# rule used by this pipeline.
# ============================================================

check_fda_approval <- function(
  drug_name,
  synonyms = character(0)
) {

  search_names <- get_clinical_aliases(
    drug_name,
    synonyms
  )

  search_names <- head(search_names, 15)

  for (name in search_names) {

    quoted_name <- paste0('"', name, '"')
    encoded_name <- URLencode(
      quoted_name,
      reserved = TRUE
    )

    # Search brand name first.
    urls <- c(
      paste0(
        "https://api.fda.gov/drug/drugsfda.json?",
        "search=products.brand_name:",
        encoded_name,
        "&limit=1"
      ),
      paste0(
        "https://api.fda.gov/drug/drugsfda.json?",
        "search=products.active_ingredients.name:",
        encoded_name,
        "&limit=1"
      )
    )

    for (url in urls) {

      result <- tryCatch(
        suppressWarnings(
          jsonlite::fromJSON(url)
        ),
        error = function(e) NULL
      )

      if (
        !is.null(result) &&
        !is.null(result$results) &&
        length(result$results) > 0
      ) {
        return(
          list(
            approved = TRUE,
            matched_name = name
          )
        )
      }
    }
  }

  list(
    approved = FALSE,
    matched_name = NA_character_
  )
}


# ============================================================
# 8. VERIFY CLINICAL-TRIAL DRUG NAME BY PUBCHEM CID
#
# IMPORTANT:
# "Trial name" in the final Django table means the NAME OF THE
# DRUG / INTERVENTION USED IN THE CLINICAL TRIAL, NOT the NCT ID.
#
# Both conditions must be true:
#   1. Intervention matches a SAFE clinical alias.
#   2. Intervention resolves to the SAME PubChem CID.
#
# Returns:
#   $trial_name -> verified drug/intervention name(s)
#   $nct_ids    -> matching NCT ID(s), used internally for status
# ============================================================

get_trial_info_by_cid <- function(
  trials,
  target_cid,
  drug_name,
  synonyms
) {

  empty_result <- list(
    trial_name = NA_character_,
    nct_ids = character(0)
  )

  if (
    is.null(trials) ||
    nrow(trials) == 0
  ) {
    return(empty_result)
  }

  safe_aliases <- get_clinical_aliases(
    drug_name,
    synonyms
  )

  alias_norm <- unique(
    normalize_drug_name(safe_aliases)
  )

  matched_names <- character(0)
  matched_nct_ids <- character(0)

  for (i in seq_len(nrow(trials))) {

    intervention_text <- trials$Interventions[i]

    if (
      is.na(intervention_text) ||
      intervention_text == ""
    ) {
      next
    }

    intervention_names <- trimws(
      unlist(
        strsplit(
          intervention_text,
          ";",
          fixed = TRUE
        )
      )
    )

    for (intervention_name in intervention_names) {

      # Condition 1: intervention must match a safe drug alias.
      if (
        !normalize_drug_name(intervention_name) %in%
          alias_norm
      ) {
        next
      }

      # Condition 2: intervention must resolve to the same CID.
      intervention_cid <- tryCatch(
        get_pubchem_cid(intervention_name),
        error = function(e) NA_character_
      )

      if (
        !is.na(intervention_cid) &&
        as.character(intervention_cid) ==
          as.character(target_cid)
      ) {

        matched_names <- c(
          matched_names,
          intervention_name
        )

        if (
          !is.na(trials$NCT_ID[i]) &&
          trials$NCT_ID[i] != ""
        ) {
          matched_nct_ids <- c(
            matched_nct_ids,
            trials$NCT_ID[i]
          )
        }

        break
      }
    }
  }

  if (length(matched_names) == 0) {
    return(empty_result)
  }

  # Remove duplicate trial/intervention names case-insensitively.
  #
  # Example:
  #   Linsitinib; OSI-906; linsitinib
  # becomes:
  #   Linsitinib; OSI-906
  #
  # Keep the first capitalization/spelling encountered.
  matched_names <- matched_names[
    !duplicated(
      tolower(
        trimws(matched_names)
      )
    )
  ]

  list(
    trial_name = paste(
      matched_names,
      collapse = "; "
    ),
    nct_ids = unique(matched_nct_ids)
  )
}


# ============================================================
# 9. RUN ONE DRUG
# ============================================================

run_drug <- function(drug_name) {

  cat(
    "\n========================================\n",
    "Processing: ", drug_name,
    "\n========================================\n",
    sep = ""
  )

  output_file <- file.path(
    path.expand(OUTPUT_DIR),
    paste0(
      gsub(
        "[^A-Za-z0-9_-]",
        "_",
        drug_name
      ),
      "_Metadata.xlsx"
    )
  )

  # ----------------------------------------------------------
  # PubChem
  # ----------------------------------------------------------

  cid <- get_pubchem_cid(drug_name)

  if (is.na(cid)) {
    stop(
      paste0(
        "PubChem CID not found for ",
        drug_name
      )
    )
  }

  message("PubChem CID: ", cid)

  synonyms <- get_pubchem_synonyms(cid)

  # ----------------------------------------------------------
  # MSSR
  # ----------------------------------------------------------

  mssr_name <- make_mssr_name(
    drug_name
  )

  message("MSSR name: ", mssr_name)

  # ----------------------------------------------------------
  # ClinicalTrials.gov
  # ----------------------------------------------------------

  clinical_aliases <- get_clinical_aliases(
    drug_name,
    synonyms
  )

  message(
    "Clinical aliases: ",
    paste(
      clinical_aliases,
      collapse = " | "
    )
  )

  message("Searching ClinicalTrials.gov...")

  trials_raw <- get_clinical_trials(
    drug_name,
    synonyms
  )

  trials <- filter_relevant_trials(
    trials_raw,
    drug_name,
    synonyms
  )

  message(
    "Relevant trials found: ",
    nrow(trials)
  )

  # ----------------------------------------------------------
  # FDA
  # ----------------------------------------------------------

  message("Checking FDA approval...")

  fda_result <- check_fda_approval(
    drug_name,
    synonyms
  )

  fda_approved <- if (
    isTRUE(fda_result$approved)
  ) {
    "Yes"
  } else {
    "No"
  }

  # ----------------------------------------------------------
  # Trial name: verified DRUG / INTERVENTION name
  #
  # NCT IDs are kept internally only for trial-status assignment.
  # ----------------------------------------------------------

  trial_info <- get_trial_info_by_cid(
    trials,
    cid,
    drug_name,
    synonyms
  )

  trial_name <- trial_info$trial_name
  verified_nct_ids <- trial_info$nct_ids

  # Keep only CID-confirmed trials for status assignment.
  verified_trials <- if (length(verified_nct_ids) > 0) {
    trials[
      trials$NCT_ID %in% verified_nct_ids,
      ,
      drop = FALSE
    ]
  } else {
    trials[0, , drop = FALSE]
  }

  # ----------------------------------------------------------
  # Trial status
  #
  # Rules:
  #   1. Verified currently active trial -> active_trial
  #   2. FDA approved and no currently active trial -> approved
  #   3. Only verified discontinued trials -> discontinue
  #   4. Any other verified clinical trial
  #      (COMPLETED / UNKNOWN / other non-discontinued status)
  #      -> active_trial
  #   5. No verified clinical trial + not FDA approved
  #      -> preclinical
  #
  # This prevents a drug that has already entered human
  # clinical testing from being incorrectly labeled preclinical.
  # ----------------------------------------------------------

  active_statuses <- c(
    "RECRUITING",
    "NOT_YET_RECRUITING",
    "ACTIVE_NOT_RECRUITING",
    "ENROLLING_BY_INVITATION"
  )

  discontinued_statuses <- c(
    "TERMINATED",
    "WITHDRAWN",
    "SUSPENDED"
  )

  has_verified_trial <-
    nrow(verified_trials) > 0

  has_active_trial <-
    has_verified_trial &&
    any(
      verified_trials$Overall_Status %in%
        active_statuses,
      na.rm = TRUE
    )

  has_non_discontinued_trial <-
    has_verified_trial &&
    any(
      !is.na(verified_trials$Overall_Status) &
        !verified_trials$Overall_Status %in%
          discontinued_statuses
    )

  only_discontinued_trials <-
    has_verified_trial &&
    !has_non_discontinued_trial

  trial_status <- dplyr::case_when(
    has_active_trial ~
      "active_trial",

    fda_approved == "Yes" ~
      "approved",

    only_discontinued_trials ~
      "discontinue",

    has_verified_trial ~
      "active_trial",

    TRUE ~
      "preclinical"
  )

  # ----------------------------------------------------------
  # Final Django table
  # ----------------------------------------------------------

  final_table <- tibble::tibble(
    Cid = as.character(cid),
    `Drug name` = drug_name,
    `Figure name` = drug_name,
    `Trial status` = trial_status,
    `Approved by fda` = fda_approved,
    `Mssr name` = mssr_name,
    `Trial name` = trial_name,
    `Drug location` = DRUG_LOCATION
  )

  print(final_table)

  if (interactive()) {
    View(final_table)
  }

  writexl::write_xlsx(
    final_table,
    output_file
  )

  cat(
    "\nFinished!\n",
    "Drug: ", drug_name, "\n",
    "CID: ", cid, "\n",
    "Trial status: ", trial_status, "\n",
    "FDA approved: ", fda_approved, "\n",
    "Trial name: ",
    ifelse(
      is.na(trial_name),
      "None",
      trial_name
    ),
    "\n",
    "Saved to:\n",
    output_file,
    "\n",
    sep = ""
  )

  invisible(final_table)
}


# ============================================================
# 10. EASY RUN MODE
#
# Source this file ONCE.
# Then enter one drug at a time in the Console.
#
# Type q / quit / exit when finished.
# ============================================================

run_drug_loop <- function() {

  repeat {

    cat(
      "
----------------------------------------
",
      "Enter drug name (or q to quit): ",
      sep = ""
    )

    drug_name <- trimws(readline())

    if (tolower(drug_name) %in% c("q", "quit", "exit")) {
      cat("
Drug metadata session finished.
")
      break
    }

    if (drug_name == "") {
      cat("No drug name entered. Please try again.
")
      next
    }

    tryCatch(
      run_drug(drug_name),
      error = function(e) {
        cat(
          "
ERROR for ", drug_name, ":
",
          e$message, "
",
          sep = ""
        )
      }
    )
  }

  invisible(NULL)
}

run_drug_loop()
