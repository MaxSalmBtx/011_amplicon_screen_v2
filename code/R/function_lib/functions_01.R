

get_surfy <- function(filepath) {
	# filepath <- "../../input/compartments/pnas.1808790115.sd01.xls"
	sheet_names <- c("11.3_SURFYscores_all", "11.7_Surfaceome")
	surfaceome_ls <- 
		lapply(X = sheet_names, FUN = function(x) readxl::read_excel(filepath, sheet = x, skip = 1)) 
	surfy <-	
		surfaceome_ls[[1]] |>
		dplyr::select(`UniProt gene`, `UniProt name`, `UniProt accession`,  `Surfaceome Label`, `Surfaceome Label Source`, `MachineLearning score`, `CSPA category`)
	return(surfy)
}

get_hpa_location <- function(filepath) {
	hpa_location <-
		readr::read_tsv(filepath) |>
		dplyr::mutate(pm = grepl("plasma membrane", `Subcellular location`, ignore.case = TRUE)) |>
		dplyr::select(Gene, pm) |>
		dplyr::rename("SYMBOL" = "Gene")
	return(hpa_location)
}

get_compartments <- function(filepath) {	
	compartments_k <- readr::read_tsv(filepath, col_names = FALSE)
	colnames(compartments_k) <- 
		c(
		"ensembl_id",
		"gene_name",
		"GO",
		"location",
		"source",
		"evidence",
		"confidence"
		)			
	compartments_k <-
		compartments_k |>
		dplyr::distinct(.keep_all = TRUE) |>
		dplyr::rename("SYMBOL" = "gene_name") |>
		dplyr::group_by(location) |>
		dplyr::arrange(desc(confidence)) 
	logger::log_info("Complete: get_compartments")	
	return(compartments_k)
}

get_globocan_data <- function() {
	globocan_incidence <- readr::read_csv("../../input/who/dataset-inc-both-sexes-in-2022-continents.csv")
	globocan_mortality <- readr::read_csv("../../input/who/dataset-mort-both-sexes-in-2022-continents.csv")

	out <-
		dplyr::full_join(
			globocan_incidence, 
			globocan_mortality, 
			by = c("Cancer code", "Label", "ICD Code")
		) |>
		dplyr::rename(incidence = `Number...6.x`) |>
		dplyr::rename(mortality = `Number...6.y`) |>
		dplyr::select(Label, incidence, mortality, TCGA, `Cancer code`, `ICD Code`)
	return(out)
}


aggregate_targets <- function(x, y, z) {
	# tar_load(hpa_location); x = hpa_location; tar_load(surfy_location); y = surfy_location; tar_load(compartments_location); z = compartments_location
	
	plasma_membrane <- 
		z |>
		dplyr::filter(grepl("Plasma membrane", location)) |>
		dplyr::group_by(SYMBOL) |>
		dplyr::summarise(
			location = paste0(unique(location), collapse = ";"),
			confidence = max(as.numeric(confidence))
		)
	
	tmp <- 
		x |>
		dplyr::distinct(SYMBOL, .keep_all= TRUE) |>
		dplyr::full_join(y, by = c("SYMBOL" = "UniProt gene")) |>
		dplyr::full_join(plasma_membrane, by = "SYMBOL") |>
		dplyr::mutate(use_set = (pm | `Surfaceome Label` == "surface" | !is.na(location))) |>
		dplyr::rename("HPA_pm" = "pm") |>
		dplyr::rename("compartments" = "location") |>
		dplyr::rename("compartments_confidence" = "confidence")

	return(tmp)

}


get_ensembl_ids <- function(x) {

	# tar_load(target_set); x = target_set

	library(EnsDb.Hsapiens.v86)
	library(UCSCXenaTools)

	y <- 
		x |>
		tidyr::drop_na(SYMBOL) |>
		dplyr::filter(use_set)

	# Convert from gene.symbol to ensembl.gene
	ensgid <- 
		ensembldb::select(
			EnsDb.Hsapiens.v86, 
			keys = unique(y$SYMBOL), 
			keytype = "SYMBOL", 
			columns = c("GENEID", "SYMBOL", "TXBIOTYPE")
		) |>
		dplyr::filter(grepl("ENSG", GENEID)) |>
		dplyr::filter(TXBIOTYPE == "protein_coding") |>
		dplyr::select(GENEID, SYMBOL) |>
		dplyr::distinct()

	output <- 
		x |>
		dplyr::distinct(SYMBOL, .keep_all = TRUE) |>
		dplyr::left_join(ensgid, by = "SYMBOL") |>
		dplyr::distinct(.keep_all = TRUE) |>
		dplyr::arrange(desc(compartments_confidence))

	# Simple check data for SCNA data in core dataset -------------------------	
	target_i <-
		UCSCXenaTools::XenaData |>
		dplyr::filter(XenaHostNames == "gdcHub") |> 
		dplyr::filter(Label == "Gene Level Copy Number (ASCAT2)") |> 
		dplyr::filter(XenaCohorts == "GDC TCGA Lung Adenocarcinoma (LUAD)") 
	all_gene_identifiers <- 
		.p_dataset_field(target_i$XenaHosts, target_i$XenaDatasets) 		

	idx <- 
		match(output$GENEID, tools::file_path_sans_ext(all_gene_identifiers))
	output <- 
		output |>
		dplyr::mutate(xena_id = all_gene_identifiers[idx]) |>
		dplyr::filter(!is.na(xena_id)) ## Filter to those with available SCNA data

	# Test outupt
	return(output)
	# if(all(x$SYMBOL %in% ensgid$SYMBOL)) {
		# return(output)
	# }else{
		# warning("Missing ensembl ID.")
		# return(output)
	# }
}	


get_purity_data <- function() {
	tcga_purity <- UCSCXenaShiny::load_data("tcga_purity") # https://www.nature.com/articles/ncomms9971#Sec14
	tmp_purity <-
		tcga_purity |>
		dplyr::select(sample, CPE) |>
		dplyr::distinct(sample, .keep_all = TRUE) 
	return(tcga_purity)
}

get_scna_lme <- function(x, amplicon_threshold = 6) {

	#' Perform Linear Mixed-Effects (LME) analysis of Gene Expression and SCNA, with and without Purity Adjustment.
	#'
	#' This function conducts a comprehensive linear mixed-effects model analysis to assess the relationship
	#' between gene expression (GE) and somatic copy number alterations (SCNA), considering the influence
	#' of cellular purity estimates (CPE) and inter-cohort variability. It performs two sets of analyses:
	#' one explicitly accounting for CPE and another without.
	#'
	#' @param x A data object, typically a list or environment, containing a data frame named `ge_scna_cpe`.
	#'   This data frame is expected to have columns for gene expression (ending with ".ge"),
	#'   somatic copy number alteration (ending with ".scna"), cellular purity estimate ("CPE"),
	#'   and cohort identifier ("cohort"). A common source for `x` might be a loaded `xena_gdc_pancan`
	#'   dataset.
	#' @param amplicon_threshold A numeric value (default = 6) used for potential winsorization
	#'   of SCNA values. While currently commented out in the provided code, its presence
	#'   suggests a potential future use to cap SCNA values at this threshold.
	#'
	#' @return A list containing two data frames:
	#'   \itemize{
	#'     \item `scna_lme_tb`: A tidy data frame summarizing the LME results for each gene
	#'       when cellular purity (CPE) is included as a covariate. It contains columns such as
	#'       `GENEID`, `estimate` (effect size of SCNA), `conf.low`, `conf.high` (confidence interval),
	#'       `p.value`, and `p_adj_fdr` (FDR-adjusted p-value). Results are arranged by `estimate`
	#'       in descending order.
	#'     \item `scna_np_lme_tb`: A tidy data frame summarizing the LME results for each gene
	#'       when cellular purity (CPE) is *not* included as a covariate. It contains the same
	#'       summary columns as `scna_lme_tb`, arranged similarly.
	#'   }
	#'
	#' @details
	#' The function operates in two main phases:
	#' \enumerate{
	#'   \item \strong{Analysis with Purity Adjustment:}
	#'     \itemize{
	#'       \item It first filters out samples with missing Cellular Purity Estimates (CPE).
	#'       \item For each gene, it constructs a linear mixed-effects model using `lmerTest::lmer`
	#'         with the formula `ge ~ scna + CPE + (1 | code)`. Here, `ge` represents gene expression,
	#'         `scna` is the somatic copy number alteration, `CPE` is the cellular purity estimate,
	#'         and `(1 | code)` models a random intercept for each `cohort`.
	#'       \item A corresponding null model `ge ~ CPE + (1 | code)` is also fitted.
	#'       \item A formal likelihood ratio test is performed using `anova()` to compare the full
	#'         and null models, yielding a p-value for the `scna` effect.
	#'       \item Fixed-effect estimates and confidence intervals for `scna` are extracted using
	#'         `broom.mixed::tidy`.
	#'     \item P-values are adjusted for multiple comparisons using the False Discovery Rate (FDR) method.
	#'     }
	#'   \item \strong{Analysis without Purity Adjustment:}
	#'     \itemize{
	#'       \item This phase follows a similar methodology but does not filter samples based on CPE
	#'         and excludes CPE from the model formulas.
	#'       \item The LME model used is `ge ~ scna + (1 | code)`, and the null model is
	#'         `ge ~ (1 | code)`.
	#'       \item Likelihood ratio tests and fixed-effect extractions are performed identically,
	#'         followed by FDR adjustment.
	#'     }
	#' }
	#' The function utilizes `logger` for progress tracking.
	#'
	#' @importFrom dplyr filter select contains rename drop_na mutate bind_rows relocate arrange
	#' @importFrom tidyr drop_na
	#' @importFrom lmerTest lmer
	#' @importFrom broom.mixed tidy
	#' @importFrom purrr compact
	#' @importFrom tools file_path_sans_ext
	#' @importFrom logger log_info
	#' @examples
	#' # Example usage (conceptual, as 'xena_gdc_pancan' data is not provided)
	#' # Assuming 'x' is a loaded data object with the necessary 'ge_scna_cpe' data frame.
	#' # For instance, 'x' might be a list:
	#' # x <- list(
	#' #   ge_scna_cpe = data.frame(
	#' #     cohort = rep(c("C1", "C2"), each = 50),
	#' #     CPE = runif(100, 0.3, 0.9),
	#' #     GENE1.ge = rnorm(100, 10, 2),
	#' #     GENE1.scna = sample(-2:2, 100, replace = TRUE),
	#' #     GENE2.ge = rnorm(100, 12, 1.5),
	#' #     GENE2.scna = sample(-2:2, 100, replace = TRUE)
	#' #   )
	#' # )
	#' # results <- get_scna_lme(x, amplicon_threshold = 5)
	#' # print(results$scna_lme_tb)
	#' # print(results$scna_np_lme_tb)
	#'

	# Query: is purity adjustment strictly necessary? Yes, even though SCNA modelling has taken purity into account, this covariate needs to be explicitly included to explain the variance in gene expression levels.
	
	# With purity -------------------------------------------------------------
	test_wp <-
		x |>
		dplyr::filter(!is.na(CPE)) 
		
	target_vec <- 
		test_wp |>
		dplyr::select(GENEID) |>
		dplyr::distinct() |>
		dplyr::pull(GENEID) 
		
	target_lme_ls <- vector("list", length(target_vec))
	names(target_lme_ls) <- target_vec
	for (target in target_vec){
		logger::log_info("LME (SCNA + CPE):", target)
		test_target <-
			test_wp |> 
			dplyr::select(cohort, CPE, ASCAT2, TPM) |>
			tidyr::drop_na() |>
			dplyr::rename("ge" = "TPM") |>
			dplyr::rename("scna" = "ASCAT2") |>
			dplyr::rename("code" = "cohort") 
			# dplyr::mutate(scna = ifelse(scna >= amplicon_threshold, amplicon_threshold, scna)) |> # winsorize
			# dplyr::mutate(scna = factor(scna, levels = c(0:amplicon_threshold), ordered = TRUE)) 
		
		if(nrow(test_target) == 0){next()}
		mdl <- "ge ~ scna + CPE + (1 | code)"
		mdl_fit <-
			suppressWarnings(
				lmerTest::lmer(as.formula(mdl), data = test_target, REML = FALSE)
			)	
		null_form <- "ge ~ CPE + (1 | code)"
		null_fit <-
			suppressWarnings(
				lmerTest::lmer(as.formula(null_form), data = test_target, REML = FALSE)
			)
		# Formal likelihood ratio test		
		fixed_effect_p <- 
			anova(null_fit, mdl_fit) |> 
			broom.mixed::tidy() |> 
			dplyr::filter(term != "null_fit") |> 
			dplyr::select(`p.value`) |> 
			unlist()
		fixed_effect_size <-
			mdl_fit |> 
			broom.mixed::tidy(effects = "fixed", conf.int = TRUE) |>
			dplyr::filter(term == "scna")
		fixed_effect_size[[1, "p.value"]] <- fixed_effect_p	
		target_lme_ls[[target]] <- fixed_effect_size 		
	}
	scna_lme_tb <-
		purrr::compact(target_lme_ls) |>
		dplyr::bind_rows(.id = "GENEID") 

	
	# Without purity ----------------------------------------------------------
	test_np <- x 
	target_vec <- 
		test_np |>
		dplyr::select(GENEID) |>
		dplyr::distinct() |>
		dplyr::pull(GENEID) 
	target_np_lme_ls <- vector("list", length(target_vec))
	names(target_np_lme_ls) <- target_vec
	for (target in target_vec) {
		logger::log_info("LME (SCNA only):", target)
		test_target <-
			test_np |> 
			dplyr::select(cohort, ASCAT2, TPM) |>
			tidyr::drop_na() |>
			dplyr::rename("ge" = "TPM") |>
			dplyr::rename("scna" = "ASCAT2") |>
			dplyr::rename("code" = "cohort") 
			# dplyr::mutate(scna = ifelse(scna >= amplicon_threshold, amplicon_threshold, scna)) |> # winsorize
			# dplyr::mutate(scna = factor(scna, levels = c(0:amplicon_threshold)), ordered = TRUE) 
		if(nrow(test_target) == 0){next()}
		mdl <- "ge ~ scna + (1 | code)"
		mdl_fit <-
			suppressWarnings(
				lmerTest::lmer(as.formula(mdl), data = test_target, REML = FALSE)
			)	
		null_form <- "ge ~ (1 | code)"
		null_fit <-
			suppressWarnings(
				lmerTest::lmer(as.formula(null_form), data = test_target, REML = FALSE)
			)
		# Formal likelihood ratio test		
		fixed_effect_p <- 
			anova(null_fit, mdl_fit) |> 
			broom.mixed::tidy() |> 
			dplyr::filter(term != "null_fit") |> 
			dplyr::select(`p.value`) |> 
			unlist()
		fixed_effect_size <-
			mdl_fit |> 
			broom.mixed::tidy(effects = "fixed", conf.int = TRUE) |>
			dplyr::filter(term == "scna")
		fixed_effect_size[[1, "p.value"]] <- fixed_effect_p	
		target_np_lme_ls[[target]] <- fixed_effect_size 		
	}
	scna_np_lme_tb <-
		purrr::compact(target_np_lme_ls) |>
		dplyr::bind_rows(.id = "GENEID") 		

	return(list(scna_lme_tb = scna_lme_tb, scna_np_lme_tb = scna_np_lme_tb))

}



get_max_scna_freq <-function(ensembl_id_df) {
	# Annotate the input targets with maximum frequency from pre-processed pancan data. Not ideal (missing identifiers), but fast given time constraints. Repair in future iteration.

	# tar_load(ensembl_ids); ensembl_id_df = ensembl_ids; 

	# UCSCXenaTools::XenaData |> View()
	# UCSCXenaTools::XenaData |> grep("pancan")

	# GISTIC SCNA significance scores are from the latest PanCan Release	
	# Unclear what these values refer to
	# gistic_scores <-
		# UCSCXenaTools::fetch_dense_values(
				  # host = "https://gdc.xenahubs.net",
				  # dataset = "GDC-PANCAN.gistic.tsv",
				  # identifiers = ensembl_id_df$xena_id, 
				  # use_probeMap = FALSE 
				# )	

	# Units: "-2,-1,0,1,2: 2 copy del, 1 copy del, no change, amplification, high-amplification"
	gistic_outputs <- 
		UCSCXenaTools::XenaData |> 
		dplyr::filter(Label == "gistic2 thresholded")
	out_ls <- vector("list", nrow(gistic_outputs))
	names(out_ls) <- gistic_outputs$XenaCohorts
	for (i in 1:nrow(gistic_outputs)) {
		scna_i <- 
			UCSCXenaTools::fetch_dense_values(
					host = gistic_outputs$XenaHosts[i],
					dataset = gistic_outputs$XenaDatasets[i],
					identifiers = ensembl_id_df$SYMBOL, 
					use_probeMap = TRUE 
				)	
		tmp <- rowSums(scna_i >= 1) / ncol(scna_i)
		out_ls[[i]] <- 
			tibble::tibble(
				SYMBOL = names(tmp),
				prop_amp = tmp
			)
	}
	
	out_tb <- 
		out_ls |>
		dplyr::bind_rows(.id = "XenaDatasets") |>
		dplyr::filter(XenaDatasets != "TCGA Testicular Cancer (TGCT)") |>
		dplyr::filter(XenaDatasets != "TCGA Large B-cell Lymphoma (DLBC)") |>
		dplyr::filter(XenaDatasets != "TCGA Acute Myeloid Leukemia (LAML)") |>
		dplyr::distinct(SYMBOL, XenaDatasets, .keep_all = TRUE) |>
		tidyr::pivot_wider(names_from = XenaDatasets, values_from = prop_amp) 

	idx <- apply(X = out_tb[, 2:ncol(out_tb)], FUN = max, MARGIN = 1)

	final_out <- 
		ensembl_id_df |>
		dplyr::left_join(out_tb, by = "SYMBOL")
}

get_scna_mrna_assoc <- function(geneid, brca, purity) {

	# For SCNA analysis
	# This will loop through all cohorts and gather the required vectors for the target gene only

	# geneid = "ENSG00000277388.1"; tar_load(brca_hist); brca = brca_hist

	## Catalog
	# UCSCXenaTools::XenaData |> View()

	library(UCSCXenaTools)

	# Simple check data for SCNA data in core dataset -------------------------	
	# target_i <-
		# UCSCXenaTools::XenaData |>
		# dplyr::filter(XenaHostNames == "gdcHub") |> 
		# dplyr::filter(Label == "Gene Level Copy Number (ASCAT2)") |> 
		# dplyr::filter(XenaCohorts == "GDC TCGA Lung Adenocarcinoma (LUAD)") 
	# all_gene_identifiers <- 
		# .p_dataset_field(target_i$XenaHosts, target_i$XenaDatasets) 		
	# idx <- 
		# all_gene_identifiers[tools::file_path_sans_ext(all_gene_identifiers) %in% geneid]	
	# if(length(idx) == 0)(return(NULL))
	
	# The hub hosts open access data from the GDC Data Release v41.0 - August 28, 2024.
	cohorts <-
		UCSCXenaTools::XenaData |>
		dplyr::filter(XenaHostNames == "gdcHub") |> 
		dplyr::filter(Label == "Gene Level Copy Number (ASCAT2)") |>
		dplyr::filter(!(XenaCohorts %in% c(
			"GDC TCGA Acute Myeloid Leukemia (LAML)",
			"GDC TARGET-AML",
			"GDC TARGET-ALL-P2",
			"GDC TCGA Large B-cell Lymphoma (DLBC)",
			"GDC TARGET-OS",
			"GDC TCGA Ocular melanomas (UVM)",
			"GDC TCGA Thymoma (THYM)",
			"GDC TCGA Pheochromocytoma & Paraganglioma (PCPG)",
			"GDC TCGA Testicular Cancer (TGCT)",
			"GDC TARGET-CCSK"
		)))
	# Filter to those of interest in phenotype_out_tb
	pool <- gsub(".gene-level_ascat2.tsv", "", cohorts$XenaDatasets) |> 
		janitor::make_clean_names()
	cohorts <-
		cohorts |> 
		dplyr::select(XenaCohorts) |>
		dplyr::distinct(.keep_all = TRUE) |>
		unlist()
	scna_ls <- vector("list", length(cohorts))
	names(scna_ls) <- cohorts

	lookup <- function(cohort_i, label_i) {
		target_i <-
			UCSCXenaTools::XenaData |>
			dplyr::filter(XenaHostNames == "gdcHub") |> 
			dplyr::filter(Label == label_i) |> 
			dplyr::filter(XenaCohorts == cohort_i) 
		tmp <-
			tryCatch(
			{
				UCSCXenaTools::fetch_dense_values(
					host = target_i$XenaHosts,
					dataset = target_i$XenaDatasets,
					identifiers = geneid, 
					use_probeMap = FALSE 
				) |>
				t() |>
				as.data.frame() |>
				tibble::rownames_to_column(var = "sample")
			}, error = function(e) {
				logger::log_error(paste("No data for:", geneid, target_i$XenaDatasets))
				return(NULL)
			}, finally = {
				# logger::log_info("Processed:", geneid, target_i$XenaDatasets)
			}
			)
		return(tmp)
	}


	for (cohort in cohorts) {
		## Get per cohort SCNA data -------------------------------------------
		scna_tmp <-
			lookup(cohort_i = cohort, label_i = "Gene Level Copy Number (ASCAT2)")
		ge_tmp <-
			lookup(cohort_i = cohort, label_i = "STAR - TPM")	
		if(is.null(scna_tmp) | is.null(scna_tmp)){next()}
		tmp0 <-
			scna_tmp |>
			tidyr::pivot_longer(!sample, names_to = "GENEID", values_to = "ASCAT2")
		tmp1 <-
			ge_tmp |>
			tidyr::pivot_longer(!sample, names_to = "GENEID", values_to = "TPM")
		tmp2 <- 
			dplyr::left_join(tmp0, tmp1, by = c("sample", "GENEID"))	
		scna_ls[[cohort]] <- tmp2
		
		## TODO Cohort level association confirmation, Sanity check: SCNA ~ mRNA, The Jonckheere-Terpstra test is a non-parametric statistical procedure used to detect whether an ordered trend exists among the medians of three or more independent groups (e.g., increasing dosage levels).  
		# DescTools::JonckheereTerpstraTest(TPM ~ ASCAT2, data = tmp2, alternative = "increasing") # slow, apply case-by-case later

	}
	scna_tb <-
		scna_ls |>
		purrr::compact() |>
		dplyr::bind_rows(.id = "cohort") |>
		dplyr::distinct(sample, .keep_all = TRUE)	

	# Remove adjacent normal samples (TCGA only)
	filter_samples <-
		UCSCXenaShiny::tcga_gtex |>
		dplyr::filter(type2 == "normal") |>
		dplyr::filter(!grepl("GTEX", sample)) |>
		dplyr::pull(sample) |>
		unlist() |>
		as.character()
	out <-
		scna_tb |>
		dplyr::filter(!(sample %in% filter_samples))

	# Augment with BRCA annotations and purity estimate
	tmp <-
		brca |>
		# dplyr::mutate(CLID = stringr::str_sub(CLID, end = -2)) |>
		dplyr::mutate(brca = ifelse(`Triple Negative Status` == "Yes", "TNBC", NA)) |>
		dplyr::mutate(brca = ifelse(`er_status_by_ihc` == "Positive" & `HER2.newly.derived` == "Negative", "BRCA_ER+HER2-", brca)) |>
		dplyr::mutate(brca = ifelse(`er_status_by_ihc` == "Negative" & `HER2.newly.derived` == "Positive", "BRCA_ER-HER2+", brca)) |>
		dplyr::mutate(brca = ifelse(`er_status_by_ihc` == "Positive" & `HER2.newly.derived` == "Positive", "BRCA_ER+HER2+", brca)) |>
		dplyr::select(CLID, brca)
	out <-
		out |>
		dplyr::left_join(tmp, by = c("sample" = "CLID")) |>
		dplyr::mutate(sample = stringr::str_sub(sample, end = -2)) |>
		dplyr::distinct(sample, GENEID, .keep_all = TRUE) |>
		dplyr::left_join(purity, by = "sample")

	# Perform association analysis (only way to fit into memory) --------------
	lme_out <- 
		get_scna_lme(x = out) |>
		dplyr::bind_rows(.id = "mdl")

	# dplyr::mutate(p_adj_fdr = p.adjust(`p.value`, method = "fdr")) |>
	# dplyr::relocate(p_adj_fdr, .after = p.value) |>
	# dplyr::select(`GENEID`, estimate, contains("conf"), p.value, p_adj_fdr) |>
	# dplyr::arrange(desc(estimate))

	# Return lists

	return(lme_out)
}

get_scna_mrna_assoc_batch <- function(ensembl_id_df, brca, purity) {

	# tar_load(ensembl_amp); ensembl_id_df = ensembl_amp; 
	
	# Amplification frequency filter (>50% in any indication) -> 3531 candidates is too many, so hard filter to top 300 (can only choose 79 anyway)
	xena_ids <- 
		ensembl_id_df |>
		dplyr::filter(use_set) |>
		dplyr::select(xena_id, contains("TCGA")) |>
		tidyr::pivot_longer(cols = !xena_id, names_to = "cohort", values_to = "prop") |>
		dplyr::filter(!(cohort %in% c(
			"GDC TCGA Acute Myeloid Leukemia (LAML)",
			"GDC TARGET-AML",
			"GDC TARGET-ALL-P2",
			"GDC TCGA Large B-cell Lymphoma (DLBC)",
			"GDC TARGET-OS",
			"GDC TCGA Ocular melanomas (UVM)",
			"GDC TCGA Thymoma (THYM)",
			"GDC TCGA Pheochromocytoma & Paraganglioma (PCPG)",
			"GDC TCGA Testicular Cancer (TGCT)",
			"GDC TARGET-CCSK"
		))) |>
		dplyr::filter(prop >= 0.5) |>
		dplyr::arrange(desc(prop)) |>
		dplyr::distinct(xena_id) |>
		dplyr::slice(1:300) |>
		dplyr::pull(xena_id) |>
		as.character()

	predicted_runtime_hrs <- ((length(xena_ids) * 1) / 60)

	out_ls <- vector("list", length(xena_ids))
	names(out_ls) <- xena_ids
	pb <- progress::progress_bar$new(total = length(xena_ids))
	for(xena_id in xena_ids) {
		pb$tick()
		start_time <- Sys.time()
		out_ls[[xena_id]] <- 
			suppressMessages(
				get_scna_mrna_assoc(geneid = xena_id, brca = brca, purity = purity)
			)
		end_time <- Sys.time()
		print(end_time - start_time)	
	}

	out_tb <-
		out_ls |>
		purrr::compact() |>
		dplyr::bind_rows(.id = "cohort") |>
		dplyr::mutate(p_adj_fdr = p.adjust(`p.value`, method = "fdr")) |>
		dplyr::relocate(p_adj_fdr, .after = p.value) |>
		dplyr::arrange(desc(estimate))		
	
	
	return(out_tb)
}


plot_scna_lme <- function(x, y, z) {

	# tar_load(scna_mrna_assoc); x = scna_mrna_assoc; tar_load(ensembl_amp); y = ensembl_amp; tar_load(current_targets); z = current_targets

	library(ggplot2)
	library(ComplexHeatmap)
	
	BTX_COL <- get_btx_palette()
	cols <-
		c(
			"amplicon" = BTX_COL$gray_out,             
			"portfolio" = BTX_COL$blue_d_in,             
			"positive_control_adc" = BTX_COL$blue_d_out, 
			"positive_control_radio" = BTX_COL$blue_l_out,
			"additional_targets" = BTX_COL$pink_out,
			"precedent" = BTX_COL$gray_in,
			"preclinical" = BTX_COL$blue_l_in,
			"top-20" = BTX_COL$green_out
		)
			
	# Max frequency of amplicon
	max_f <- 
		y |>
		dplyr::filter(use_set) |>
		dplyr::select(xena_id, contains("TCGA")) |>
		tidyr::pivot_longer(cols = !xena_id, names_to = "cohort", values_to = "prop") |>
		dplyr::filter(!(cohort %in% c(
			"GDC TCGA Acute Myeloid Leukemia (LAML)",
			"GDC TARGET-AML",
			"GDC TARGET-ALL-P2",
			"GDC TCGA Large B-cell Lymphoma (DLBC)",
			"GDC TARGET-OS",
			"GDC TCGA Ocular melanomas (UVM)",
			"GDC TCGA Thymoma (THYM)",
			"GDC TCGA Pheochromocytoma & Paraganglioma (PCPG)",
			"GDC TCGA Testicular Cancer (TGCT)",
			"GDC TARGET-CCSK"
		))) |>
		tidyr::drop_na(prop) |>
		dplyr::group_by(xena_id) |>
		dplyr::slice_max(n = 1, order_by = prop) |>
		dplyr::left_join(y, by = "xena_id") |>
		dplyr::mutate(in_portfolio = SYMBOL %in% z$SYMBOL)
		
	# Purity adjusted LME
	to_plot <-
		x |> 
		dplyr::left_join(max_f, by = c("GENEID" = "xena_id")) |>
		dplyr::mutate(log10p = -log10(p_adj_fdr)) |>
		dplyr::mutate(log10p = ifelse(is.infinite(log10p), 300, log10p)) |>
		dplyr::mutate(lbl = ifelse(log10p >= 150, SYMBOL, ""))
 		
	msg <- glue::glue("Data: NCI GDC collection (v41.0); {length(unique(y$cohort.y))} cohorts.")
	a_plt <-
		to_plot |>
		dplyr::filter(mdl == "scna_lme_tb") |>
		dplyr::filter(!in_portfolio) |>	
		ggplot(aes(x = estimate, y = log10p, label = lbl, color = prop, fill = prop)) +
		geom_point(alpha = 0.5, shape = 21) +
		paletteer::scale_fill_paletteer_c("grDevices::Mako", direction = -1) +
		paletteer::scale_color_paletteer_c("grDevices::Mako", direction = -1) +
		ggrepel::geom_text_repel(size = 3.5, max.overlaps = Inf) +
		labs(title = "", caption = msg, x = "Effect size (Slope Estimate)", y = "Statistical significance (-log10(adjusted p-value))", fill = "Max.  Proportion amplified (amplification/high-amplification gistic labels)", color = "Max.  Proportion amplified (amplification/high-amplification gistic labels)") +
		theme(axis.title = element_text(size = 12)) + 
		theme(legend.position = "top") +
		theme(plot.background = element_rect(color = NA, fill = "grey97"))

	# Non-Purity adjusted LME
	b_plt <-
		to_plot |>
		dplyr::filter(mdl != "scna_lme_tb") |>		
		dplyr::filter(!in_portfolio) |>	
		ggplot(aes(x = estimate, y = log10p, label = lbl, color = prop, fill = prop)) +
		geom_point(alpha = 0.5, shape = 21) +
		paletteer::scale_fill_paletteer_c("grDevices::Rocket", direction = -1) +
		paletteer::scale_color_paletteer_c("grDevices::Rocket", direction = -1) +	ggrepel::geom_text_repel(size = 3.5, max.overlaps = Inf) +
		labs(title = "", caption = msg, x = "Effect size (Slope Estimate)", y = "Statistical significance (-log10(adjusted p-value))", fill = "Max.  Proportion amplified (amplification/high-amplification gistic labels)", color = "Max.  Proportion amplified (amplification/high-amplification gistic labels)") +
		theme(axis.title = element_text(size = 12)) + 
		theme(legend.position = "top") +
		theme(plot.background = element_rect(color = NA, fill = "grey97"))
		
	return(list(a_plt = a_plt, b_plt = b_plt, tb = to_plot))

}



verify_scna_lme <- function(geneid) {

	# For SCNA analysis
	# This will loop through all cohorts and gather the required vectors for the target gene only

	# geneid = "ENSG00000175063.17"; tar_load(brca_hist); brca = brca_hist

	## Catalog
	# UCSCXenaTools::XenaData |> View()

	library(UCSCXenaTools)

	# Simple check data for SCNA data in core dataset -------------------------	
	# target_i <-
		# UCSCXenaTools::XenaData |>
		# dplyr::filter(XenaHostNames == "gdcHub") |> 
		# dplyr::filter(Label == "Gene Level Copy Number (ASCAT2)") |> 
		# dplyr::filter(XenaCohorts == "GDC TCGA Lung Adenocarcinoma (LUAD)") 
	# all_gene_identifiers <- 
		# .p_dataset_field(target_i$XenaHosts, target_i$XenaDatasets) 		
	# idx <- 
		# all_gene_identifiers[tools::file_path_sans_ext(all_gene_identifiers) %in% geneid]	
	# if(length(idx) == 0)(return(NULL))
	
	# The hub hosts open access data from the GDC Data Release v41.0 - August 28, 2024.
	cohorts <-
		UCSCXenaTools::XenaData |>
		dplyr::filter(XenaHostNames == "gdcHub") |> 
		dplyr::filter(Label == "Gene Level Copy Number (ASCAT2)") |>
		dplyr::filter(!(XenaCohorts %in% c(
			"GDC TCGA Acute Myeloid Leukemia (LAML)",
			"GDC TARGET-AML",
			"GDC TARGET-ALL-P2",
			"GDC TCGA Large B-cell Lymphoma (DLBC)",
			"GDC TARGET-OS",
			"GDC TCGA Ocular melanomas (UVM)",
			"GDC TCGA Thymoma (THYM)",
			"GDC TCGA Pheochromocytoma & Paraganglioma (PCPG)",
			"GDC TCGA Testicular Cancer (TGCT)",
			"GDC TARGET-CCSK"
		)))
	# Filter to those of interest in phenotype_out_tb
	pool <- gsub(".gene-level_ascat2.tsv", "", cohorts$XenaDatasets) |> 
		janitor::make_clean_names()
	cohorts <-
		cohorts |> 
		dplyr::select(XenaCohorts) |>
		dplyr::distinct(.keep_all = TRUE) |>
		unlist()
	scna_ls <- vector("list", length(cohorts))
	names(scna_ls) <- cohorts

	lookup <- function(cohort_i, label_i) {
		target_i <-
			UCSCXenaTools::XenaData |>
			dplyr::filter(XenaHostNames == "gdcHub") |> 
			dplyr::filter(Label == label_i) |> 
			dplyr::filter(XenaCohorts == cohort_i) 
		tmp <-
			tryCatch(
			{
				UCSCXenaTools::fetch_dense_values(
					host = target_i$XenaHosts,
					dataset = target_i$XenaDatasets,
					identifiers = geneid, 
					use_probeMap = FALSE 
				) |>
				t() |>
				as.data.frame() |>
				tibble::rownames_to_column(var = "sample")
			}, error = function(e) {
				logger::log_error(paste("No data for:", geneid, target_i$XenaDatasets))
				return(NULL)
			}, finally = {
				# logger::log_info("Processed:", geneid, target_i$XenaDatasets)
			}
			)
		return(tmp)
	}


	for (cohort in cohorts) {
		## Get per cohort SCNA data -------------------------------------------
		scna_tmp <-
			lookup(cohort_i = cohort, label_i = "Gene Level Copy Number (ASCAT2)")
		ge_tmp <-
			lookup(cohort_i = cohort, label_i = "STAR - TPM")	
		if(is.null(scna_tmp) | is.null(scna_tmp)){next()}
		tmp0 <-
			scna_tmp |>
			tidyr::pivot_longer(!sample, names_to = "GENEID", values_to = "ASCAT2")
		tmp1 <-
			ge_tmp |>
			tidyr::pivot_longer(!sample, names_to = "GENEID", values_to = "TPM")
		tmp2 <- 
			dplyr::left_join(tmp0, tmp1, by = c("sample", "GENEID"))	
		
		## Cohort level association confirmation, Sanity check: SCNA ~ mRNA, The Jonckheere-Terpstra test is a non-parametric statistical procedure used to detect whether an ordered trend exists among the medians of three or more independent groups (e.g., increasing dosage levels).  
		verification <- 
			DescTools::JonckheereTerpstraTest(TPM ~ ASCAT2, data = tmp2, alternative = "increasing") 
		scna_ls[[cohort]] <- broom::tidy(verification)

	}
	scna_tb <-
		scna_ls |>
		purrr::compact() |>
		dplyr::bind_rows(.id = "xena_id") 

	return(scna_tb)
}

verify_scna_lme_batch <- function(x) {

	# tar_load(scna_lme_plt); x = scna_lme_plt; 
	
	xena_ids <- 
		x$tb |>
		dplyr::filter(mdl == "scna_lme_tb" & !in_portfolio) |>
		dplyr::select(SYMBOL, GENEID, log10p) |>
		dplyr::arrange(desc(log10p)) |>
		dplyr::distinct(GENEID) |>
		dplyr::pull(GENEID) |>
		as.character()

	predicted_runtime_hrs <- ((length(xena_ids) * 1) / 60)

	out_ls <- vector("list", length(xena_ids))
	names(out_ls) <- xena_ids
	pb <- progress::progress_bar$new(total = length(xena_ids))
	for(xena_id in xena_ids) {
		pb$tick()
		start_time <- Sys.time()
		out_ls[[xena_id]] <- 
		
			tryCatch(
			{
				suppressMessages(verify_scna_lme(geneid = xena_id))
			}, error = function(e) {
				logger::log_error(paste("No data for:", xena_id))
				return(NULL)
			}, finally = {
				# logger::log_info("Processed:", geneid, target_i$XenaDatasets)
			}
			)		
		end_time <- Sys.time()
		print(end_time - start_time)	
	}

	out_tb <-
		out_ls |>
		purrr::compact() |>
		dplyr::bind_rows(.id = "cohort") |>
		dplyr::mutate(p_adj_fdr = p.adjust(`p.value`, method = "fdr")) |>
		dplyr::relocate(p_adj_fdr, .after = p.value) 		
	
	return(out_tb)
}


verify_scna_lme_plt <- function(x, y) {

	# tar_load(scna_rank); x = scna_rank; tar_load(scna_mrna_verify); y = scna_mrna_verify; 

	to_plot <- 
		y |>
		dplyr::left_join(x, by = c("cohort" = "GENEID"), suffix = c(".jt", ".lme"))

	## Bubble plot ------------------------------------------------------------
	msg <- glue::glue("Data: NCI GDC")
	
	a_plt <-
		to_plot |>
		dplyr::filter(log10p > 150) |>
		ggplot2::ggplot(aes(x = SYMBOL, y = xena_id)) +
		geom_point(aes(fill = -log10(p_adj_fdr.jt + 0.000000000000001), size = log10p), shape = 21, alpha = 0.75) +
		paletteer::scale_fill_paletteer_c(palette = "grDevices::TealRose", direction = -1) +
		theme_minimal() +
		theme(
			legend.position = 'top',
			text = element_text(color = 'grey40')
		) +
		theme(
			plot.background = element_rect(color = NA, fill = "grey97"),
			axis.text.x = element_text(angle = 45, vjust = 1, hjust=1, size = 10),
			axis.text.y = element_text(size = 16)
		) +
		scale_size_area(
			limits = range(150, max(to_plot$log10p)), 
			max_size = 5,
			breaks = seq(150, max(to_plot$log10p), 20),
			labels = seq(150, max(to_plot$log10p), 20),
			guide  = legendry::guide_circles(vjust = 0.5, hjust = 0, text_position = "bottom")
		) +
		labs(
			x = element_blank(), 
			y = element_blank(), 
			fill = 'JT, -log10(adjusted p-value)',
			size = "LME, -log10(adjusted p-value)",
			caption = msg
		) +
		guides(
			col = guide_none(),
			#size = guide_none(),
			fill = guide_colorbar(
			  barheight = unit(0.5, 'cm'),
			  barwidth = unit(10, 'cm'),
			  title.position = 'top'
			)
		) 


	
	## Indication expansion potential: which targets have broad coverage?
	ind_exp <-
		y |>
		dplyr::rename("ENSGID" = "cohort") |>
		dplyr::select(ENSGID, xena_id, p_adj_fdr) |>
		dplyr::filter(p_adj_fdr <= 0.001) |>
		dplyr::group_by(ENSGID) |>
		dplyr::count()
		

}


get_btx_palette <- function() {
	BTX_COL <-
		list(
			blue_d_in = c(189, 197, 255),
			blue_d_out = c(0, 62, 193),
			blue_l_in = c(179, 223, 255),
			blue_l_out = c(0, 151, 229),
			green_in = c(195, 249, 195),
			green_out = c(0, 169, 0),
			pink_in = c(254, 195, 252),
			pink_out = c(184, 56, 180),
			purple_in = c(212, 178, 255),
			purple_out = c(151, 73, 254),
			gray_in = c(214, 214, 214),
			gray_out = c(0, 0, 0)	
		)
	tmp <- rep(NA, length(BTX_COL))	
	for (i in 1:length(BTX_COL)) {
	  tmp[i] <- 
		rgb(
			red = (BTX_COL[[i]][1]), 
			green = (BTX_COL[[i]][2]), 
			blue = (BTX_COL[[i]][3]),
			maxColorValue = 255
		)
	}
	names(tmp) <- names(BTX_COL)
	BTX_COL <- as.list(tmp)	
	return(BTX_COL)

}

get_palette <- function(annot, max_val = NULL) {
	#paletteer::palettes_d_names |> dplyr::filter(length == length(phase_cols) & type == "sequential") |> View()

	## Target Type --------------------------------------------------------
	BTX_COL <- get_btx_palette()
	color_type <-
		c(
			"amplicon" = BTX_COL$green_out,             
			"portfolio" = BTX_COL$blue_d_in,             
			"positive_control_adc" = BTX_COL$blue_d_out, 
			"positive_control_radio" = BTX_COL$blue_l_out,
			"additional_targets" = BTX_COL$pink_out 
		)
	## Target Phase -------------------------------------------------------
	color_phase <- levels(annot$`Highest Phase of Development`)
	color_phase <- paletteer::paletteer_d("MoMAColors::Ernst", n = length(color_phase))
	names(color_phase) <- levels(annot$`Highest Phase of Development`)
	## Target Level -------------------------------------------------------
	if (!is.null(max_val)) {
		hokusai_heatmap <- as.character(paletteer::paletteer_d("MetBrewer::Hokusai3"))		
		breaks <- seq(0, round(max_val), length.out = length(hokusai_heatmap))
		hokusai_heatmap <- circlize::colorRamp2(breaks = breaks, colors = hokusai_heatmap)		
		
		tealrose_heatmap <- as.character(paletteer::paletteer_c(palette = "grDevices::TealRose", direction = -1, n = 300))
		breaks_1 <- seq(0, round(max_val), length.out = length(tealrose_heatmap))
		tealrose_heatmap <- circlize::colorRamp2(breaks = breaks_1, colors = tealrose_heatmap)

		# grDevices::Blues 3
		# grDevices::Purples 2
		# grDevices::Purple-Blue
		purple_heatmap <- as.character(paletteer::paletteer_c(palette = "grDevices::Purples 3", direction = -1, n = 300))		
		breaks <- seq(0, round(max_val), length.out = length(purple_heatmap))
		purple_heatmap <- circlize::colorRamp2(breaks = breaks, colors = purple_heatmap)				
	}else{
		hokusai_heatmap = NULL
		tealrose_heatmap = NULL
		purple_heatmap = NULL
	}
	## Amplicon incidence
	amp_cols <-	circlize::colorRamp2(breaks = c(0, 100), colors = c(BTX_COL$gray_in, BTX_COL$gray_out))

	return(list(color_type = color_type, color_phase = color_phase, hokusai_heatmap = hokusai_heatmap, tealrose_heatmap = tealrose_heatmap, purple_heatmap = purple_heatmap, amp_cols = amp_cols))	
}
	


get_xls <- function(filepath, required_col = "Target gene", ...) {
	#' Read All Sheets from an Excel Workbook
	#'
	#' This function takes the file path of an Excel workbook and reads all sheets
	#' into a named list of tibbles (data frames).
	#'
	#' @param filepath A string specifying the path to the Excel file. The
	#'   function will stop if the file does not exist.
	#' @param required_col A string specifying a column name that must be present
	#'   in every sheet. If `NULL`, no column validation is performed.
	#'   Defaults to `"Target gene"`.
	#' @param ... Additional arguments to be passed to `readxl::read_excel()`.
	#'   This allows for customization of the reading process (e.g., `col_names`, `skip`).
	#'
	#' @return A tibble of HUGO gene symbols 
	#'
	#' @examples
	#' \dontrun{
	#'   # Create a dummy excel file for testing
	#'   library(writexl)
	#'   dummy_data1 <- data.frame(ID = 1:5, Value = rnorm(5))
	#'   dummy_data2 <- data.frame(Gene = c("BRCA1", "TP53"), FoldChange = c(1.5, -2.1))
	#'   sheets_to_write <- list("DataSet1" = dummy_data1, "GeneExpression" = dummy_data2)
	#'   write_xlsx(sheets_to_write, "dummy_workbook.xlsx")
	#'
	#'   # Use the function to read the workbook
	#'   all_sheets <- read_all_excel_sheets("dummy_workbook.xlsx")
	#'
	#'   # Access a specific sheet
	#'   print(all_sheets$DataSet1)
	#' }

	# --- Input Validation ---
	# 1. Check if the filepath is a single, non-missing string.
	# 2. Check if the file actually exists at the given path.
	assertions::assert_string(filepath)
	assertions::assert_file_exists(filepath)

	# --- Reading the Workbook ---
	sheet_names <- readxl::excel_sheets(filepath)
	all_targets <- 
		lapply(X = sheet_names, FUN = function(x) readxl::read_excel(filepath, sheet = x)) 
		
	# --- Column Validation ---
	if (!is.null(required_col)) {
		test <- 
			lapply(
				X = all_targets, 
				FUN = function(x) required_col %in% colnames(x)
			)
		if( !all(unlist(test)) ) {
        logger::log_error(
          glue::glue(
            "Validation Error: The required column {required_col} was not found in all sheets.") 
          )
		}
	}
		
	all_targets <- 
		lapply(X = all_targets, FUN = function(x){dplyr::select(x, all_of("Target gene"))}) |>
		dplyr::bind_rows() |>
		dplyr::select(`Target gene`) |>
		dplyr::distinct()

	# Return the HUGO gene symbols
	logger::log_info(glue::glue("Loaded {nrow(all_targets)} targets"))
	return(all_targets)

}


prepare_ensembl_ids <- function(x) {

	# Convert from gene.symbol to ensembl.gene
	library(EnsDb.Hsapiens.v86)
	output <- 
		ensembldb::select(
			EnsDb.Hsapiens.v86, 
			keys = x, 
			keytype = "SYMBOL", 
			columns = columns(EnsDb.Hsapiens.v86)
		) |>
		dplyr::filter(grepl("ENSG", GENEID)) |>
		dplyr::filter(TXBIOTYPE == "protein_coding") |>
		dplyr::select(GENEID, SYMBOL, UNIPROTID) |>
		dplyr::distinct()

	# Collapse entries
	output <-
		output |>
		dplyr::group_by(SYMBOL) |>
		dplyr::summarise(
			"ENSGID" = paste0(unique(GENEID), collapse = ";"),
			"UNIPROTID" = paste0(unique(UNIPROTID), collapse = ";")
		)

	# Get all synonyms for entries
	library(org.Hs.eg.db)
	synonyms <- 
		AnnotationDbi::select(
			org.Hs.eg.db,
			keys = output$SYMBOL,
			columns = c("SYMBOL", "ALIAS"),
			keytype = "SYMBOL"
		) |>
		tidyr::drop_na(ALIAS) |>
		dplyr::filter(SYMBOL != ALIAS) |>
		dplyr::group_by(SYMBOL) |>
		dplyr::summarise(
			"ALIAS" = paste0(unique(ALIAS), collapse = ";"),
		)
	output <-
		output |>
		dplyr::left_join(synonyms, by = "SYMBOL")

	# Test outupt
	if(all(unlist(x) %in% output$SYMBOL)) {
		return(output)
	}else{
		logger::log_warn("Missing ensembl ID.")
		return(output)
	}
}	


get_proposal_list <- function(x, filepath) {

	# tar_load(scna_rank); x = scna_rank
	
	# Convert -----------------------------------------------------------------
	identifiers <- 
		prepare_ensembl_ids(x = x$SYMBOL) |>
		dplyr::select(SYMBOL, ENSGID, UNIPROTID, ALIAS) 
	
	# Merge with input
	output <- 
		x |>
		dplyr::left_join(identifiers, by = "SYMBOL") |>
		dplyr::select(SYMBOL, ENSGID, UNIPROTID, ALIAS, mean_score)
	
	# Write to disk
	writexl::write_xlsx(output, filepath, col_names = TRUE)	
	return(filepath)
	
}


get_amplicon_ranks2 <- function(x, seer) {

	#' Rank Amplified Genes by Incidence-Weighted Frequency
	#'
	#' This function ranks gene targets based on their amplification frequency across
	#' multiple cancer cohorts. The ranking is weighted by the incidence and mortality
	#' rates of each cancer type, using data from the SEER database. The goal is to
	#' identify top-priority targets that are frequently amplified in cancers with a
	#' high incidence rate, which may implicitly favor targets suitable for broad-use
	#' applications like imaging agents.
	#'
	#' @param x A data frame containing pre-calculated somatic copy number alteration
	#'   (SCNA) frequencies. Expected to have columns: `GENEID`, `cohort`, `scna`,
	#'   and `freq`.
	#' @param annotations A data frame containing gene annotations. Expected to have
	#'   columns: `GENEID`, `SYMBOL`, `precedent`, `highlights`, and `ind`. The `ind`
	#'   column is used to filter out certain classes of genes.
	#' @param seer A data frame containing cancer statistics from the SEER database.
	#'   Expected to have columns: `Indication`, `Incidence (ASR)`, and `Mortality`.
	#' @param top_n A numeric value specifying the number of top-ranked gene symbols
	#'   to return. Defaults to 20.
	#'
	#' @return A character vector containing the gene symbols (`SYMBOL`) of the
	#'   `top_n` highest-ranked targets, ordered by their incidence-weighted score.
	#'
	#' @details
	#' The function executes the following workflow:
	#' \enumerate{
	#'   \item It joins the input frequency data (`x`) with gene annotations (`annotations`)
	#'     and cancer statistics (`seer`).
	#'   \item It applies a series of filters to refine the dataset for ranking:
	#'     \itemize{
	#'       \item It focuses exclusively on high-level amplifications (defined as `scna == 6`).
	#'       \item It excludes liquid tumors by filtering out cohorts containing "Leukemia" or "Lymphoma".
	#'       \item It removes genes marked as "precedent" in the annotations, likely to focus
	#'         on novel or less-established targets.
	#'     }
	#'   \item It calculates two weighted scores for each gene in each cohort:
	#'     \itemize{
	#'       \item `asr`: The amplification frequency (`freq`) multiplied by the Age-Standardized
	#'         Incidence Rate (`Incidence (ASR)`).
	#'       \item `mort`: The amplification frequency (`freq`) multiplied by the mortality rate (`Mortality`).
	#'     }
	#'   \item It then aggregates these scores for each unique gene (`SYMBOL`) by summing the
	#'     `asr` and `mort` values across all relevant cancer cohorts.
	#'   \item Finally, it ranks the genes based on the total incidence-weighted score (`sigma_a`)
	#'     and returns the symbols of the top `top_n` genes.
	#' }
	#'
	#' @importFrom dplyr select distinct mutate left_join filter group_by slice_max ungroup summarise pull
	#' @importFrom tools file_path_sans_ext
	#'
	#' @examples
	#' # Conceptual example with dummy data
	#'
	#' # 1. Dummy SCNA frequency data
	#' scna_freq_data <- data.frame(
	#'   GENEID = c("GENE1.1", "GENE2.1", "GENE1.1"),
	#'   cohort = c("Breast Cancer", "Lung Cancer", "Lung Cancer"),
	#'   scna = c(6, 6, 6),
	#'   freq = c(0.15, 0.20, 0.05)
	#' )
	#'
	#' # 2. Dummy annotation data
	#' annotation_data <- data.frame(
	#'   GENEID = c("GENE1.1", "GENE2.1"),
	#'   SYMBOL = c("GENE1", "GENE2"),
	#'   precedent = c("No", "No"),
	#'   highlights = c("A", "B"),
	#'   ind = c("discovery", "discovery")
	#' )
	#'
	#' # 3. Dummy SEER data
	#' seer_data <- data.frame(
	#'   Indication = c("Breast Cancer", "Lung Cancer"),
	#'   `Incidence (ASR)` = c(40.0, 35.0),
	#'   Mortality = c(10.0, 15.0),
	#'   check.names = FALSE
	#' )
	#'
	#' # Run the function to get the top 2 ranked genes
	#' top_targets <- get_amplicon_ranks2(
	#'   x = scna_freq_data,
	#'   annotations = annotation_data,
	#'   seer = seer_data,
	#'   top_n = 2
	#' )
	#'
	#' print(top_targets)
	#'

	# Given a matrix of amplicon frequencies, rank targets across indications, weighted by incidence using a simple proportion of incididence. By weighting by incidence as expressed in ASR, this implies a preference towards imaging agents.

	# tar_load(scna_lme_plt); x = scna_lme_plt; tar_load(seer_tb); seer = seer_tb

	seer_y <-
		seer |>
		dplyr::mutate(XenaCohorts = gsub("GDC ", "", Indication))

	test <-
		x$tb |>
		dplyr::filter(mdl == "scna_lme_tb" & !in_portfolio) |>
		dplyr::select(SYMBOL, contains("TCGA")) |>
		tidyr::pivot_longer(!SYMBOL, names_to = "XenaCohorts", values_to = "amp_prop") |>		
		dplyr::filter(!(XenaCohorts %in% c(
			"TCGA Acute Myeloid Leukemia (LAML)",
			"TARGET-AML",
			"TARGET-ALL-P2",
			"TCGA Large B-cell Lymphoma (DLBC)",
			"TARGET-OS",
			"TCGA Ocular melanomas (UVM)",
			"TCGA Thymoma (THYM)",
			"TCGA Pheochromocytoma & Paraganglioma (PCPG)",
			"TCGA Testicular Cancer (TGCT)",
			"TARGET-CCSK"
		)))	|>
		dplyr::left_join(seer_y, by = "XenaCohorts") |>
		dplyr::mutate(
			sigma_i = amp_prop * `Incidence (ASR)`,
			sigma_m = amp_prop * `Mortality`,
		)
	
	# out0 <- 
		# test |>
		# dplyr::group_by(SYMBOL) |>
		# dplyr::summarise(
			# sum_i = sum(sigma_i, na.rm = TRUE),
			# sum_m = sum(sigma_m, na.rm = TRUE)
		# ) |>
		# dplyr::arrange(desc(sum_i)) |>
		# dplyr::mutate(seer_rn = dplyr::row_number())
		
	out <- 
		test |>
		dplyr::group_by(SYMBOL) |>
		tidyr::drop_na(`Incidence (ASR)`) |>
		tidyr::drop_na(`Mortality`) |>
		dplyr::summarise(
			weighted_avg_i = weighted.mean(amp_prop, w = `Incidence (ASR)`, na.rm = TRUE),
			weighted_avg_m = weighted.mean(amp_prop, w = `Mortality`, na.rm = TRUE)
		) |>
		dplyr::ungroup() |>
		dplyr::arrange(desc(weighted_avg_i)) |>
		dplyr::mutate(seer_rn = dplyr::percent_rank(weighted_avg_i))

	final_out <-
		x$tb |>	
		dplyr::left_join(out, by = "SYMBOL") |>
		dplyr::filter(mdl == "scna_lme_tb" & !in_portfolio) |>		
		dplyr::select(SYMBOL, GENEID, p.value, p_adj_fdr, log10p, estimate, std.error, statistic, conf.low, conf.high, df, prop, weighted_avg_i, seer_rn) |>
		dplyr::arrange(desc(log10p)) |>
		dplyr::mutate(assoc_rank = dplyr::percent_rank(log10p)) |>
		dplyr::rowwise() |>
		dplyr::mutate(mean_score = sum(seer_rn, assoc_rank) / 2) |>
		dplyr::arrange(desc(mean_score))

	return(final_out)
}


rank_amplicon_frequency <- function(x) {

	# TODO: How closely does the amplicon frequency ranking per indication match the incidence ranking for that indication? Less impacted by incidence

}

