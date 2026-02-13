
core_data_ls <- 
	list(
		tar_target(param_file, "target_params.json", format = "file"),
		tar_target(param_ls, jsonlite::read_json(param_file, simplifyVector = TRUE)),
		tar_target(hpa_location_f, "../../input/compartments/protein_class_predicted_hpa.tsv", format = "file"),
		tar_target(hpa_location, get_hpa_location(hpa_location_f)),
		tar_target(surfy_f, "../../input/compartments/pnas.1808790115.sd01.xls", format = "file"),	
		tar_target(compartments_f, "../../input/compartments/human_compartment_knowledge_full.tsv", format = "file"),			
		tar_target(compartments_location, get_compartments(compartments_f)), 
		tar_target(surfy_location, get_surfy(surfy_f)), 
		tar_target(brca_file, "../../input/brca/1-s2.0-S2666979X21000835-mmc2.xlsx", format = "file"),
		tar_target(brca_hist, readxl::read_excel(brca_file)),
		tar_target(seer_file, "../../input/who/cancer_prevalence.xlsx", format = "file"),
		tar_target(seer_tb, readxl::read_excel(seer_file)),
		tar_target(current_targets_f, "../../input/Bicycle_Merged_Target_List_Reserved_targets_06_02_26_FINAL.xlsx", format = "file"),
		tar_target(current_targets, readxl::read_excel(current_targets_f)),
		tar_target(globocan_data, get_globocan_data()),		
		tar_target(target_set, aggregate_targets(x = hpa_location, y = surfy_location, z = compartments_location)),
		tar_target(ensembl_ids, get_ensembl_ids(x = target_set))
	)


amplicon_ls <- 
	list(
		tar_target(tcga_purity, get_purity_data()),
		tar_target(ensembl_amp, get_max_scna_freq(ensembl_id_df = ensembl_ids)),
		tar_target(scna_mrna_assoc, get_scna_mrna_assoc_batch(ensembl_id_df = ensembl_amp, brca = brca_hist, purity = tcga_purity)), # (~1 min/target)
		tar_target(scna_lme_plt, plot_scna_lme(x = scna_mrna_assoc, y = ensembl_amp, z = current_targets)),
		tar_target(scna_mrna_verify, verify_scna_lme_batch(x = scna_lme_plt)),
		tar_target(scna_rank, get_amplicon_ranks2(x = scna_lme_plt, seer = seer_tb)),
		tar_target(name = proposal_list, command = get_proposal_list(x = scna_rank, filepath = "../../output/proposal_list.xlsx"), format = "file"),
		tar_target(report_amplicons_t, class(scna_lme_plt)[1] == "list"),		
	    tarchetypes::tar_quarto(
			report_amplicons,
			path = "report_amplicons.qmd",
			quiet = FALSE,
			execute_params = list(dummy_param = report_amplicons_t)
		)			
	)
