# Amplicons impacting gene and protein expression

## Aim 

To identify recurrent and frequent amplicons that are associated with robust increases in mRNA and/or protein levels for proteins in the surfaceome.


## Deliverables
* Gene list for BD

## Stakeholders
* Targeted Sciences
* BD

## Reproducibility

:white_check_mark: Code repository (GitHub)

:x: Software Container (Docker)

:white_check_mark: Workflow engine (Targets)

:x: Dataset Documentation (Confluence)

:x: Dataset Storage (BigQuery)


## Directory Organization
* input: Input files
* output: Output files
* code: all code


# Requirements

Please note, that the datasets involved are large and you are advised to run this on a dedicated machine (not your laptop).

## Protocol


1) Aggregate surfaceome targets from Human Protein Atlas, Surfy and COMPARTMENTS
2) Filter targets to a "confident" subset (i.e. relatively strong evidence that the sub-cellular location is plasma membrane)
3) Filter to targets with a minimum amplicon frequency of 50% in any indication
4) Rank by aggregate frequency: filter to top-n due to time pressure and to reduce computational burden
5) Test association between SCNA and mRNA expression, accounting for tumour purity as a covariate
6) Rank by strength of association
7) Select top 79 (unprecedented) targets for the top-up list




## Release History
* 0.0.1
	* Work in progress


## Authors

Max Salm - max.salm@bicycletx.com




