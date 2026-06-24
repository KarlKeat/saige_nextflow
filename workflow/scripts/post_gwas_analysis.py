import pandas as pd
import numpy as np
import gwaslab as gl
import matplotlib.pyplot as plt
import logging
import sys
import os

# Set the logging level to ERROR to hide DEBUG/WARNING messages from the font manager
logging.getLogger('matplotlib.font_manager').setLevel(logging.ERROR)

pheno_name = sys.argv[1]
IDP_GWAS_DIR = "sumstats/"
OUT_DIR="."

def process_sumstats(pheno_name, verbose=False):

    # Load single-chromosome sumstats and concatenate, specifying SAIGE to gwaslab column mappings
    eur_ss = gl.Sumstats(f"{IDP_GWAS_DIR}/saige_step2_{pheno_name}_EUR_chr*.txt", chrom="CHR", pos="POS", p="p.value", ref="Allele1", alt="Allele2", ea="Allele2", eaf="AF_Allele2", beta="BETA", se="SE", n="N", build="38", verbose=verbose)
    afr_ss = gl.Sumstats(f"{IDP_GWAS_DIR}/saige_step2_{pheno_name}_AFR_chr*.txt", chrom="CHR", pos="POS", p="p.value", ref="Allele1", alt="Allele2", ea="Allele2", eaf="AF_Allele2", beta="BETA", se="SE", n="N", build="38", verbose=verbose)

    # Write the reformatted and merged sumstats
    eur_ss.to_format(path=f"{OUT_DIR}/{pheno_name}_EUR", fmt='gwaslab', tab_fmt="tsv", gzip=False, verbose=verbose, output_log=False)
    afr_ss.to_format(path=f"{OUT_DIR}/{pheno_name}_AFR", fmt='gwaslab', tab_fmt="tsv", gzip=False, verbose=verbose, output_log=False)

    # Fixed-effects meta analysis
    multi_ss = gl.SumstatsPair(eur_ss, afr_ss, verbose=verbose)
    meta_result = multi_ss.run_meta_analysis(random_effects=False)
    meta_result.set_build("38")
    meta_result.to_format(path=f"{OUT_DIR}/{pheno_name}_META", fmt='gwaslab', tab_fmt="tsv", gzip=False, verbose=verbose, output_log=False)

    eur_ss.get_lead(anno=True, verbose=False).to_csv(f"{OUT_DIR}/{pheno_name}_EUR_leadsnps.tsv", sep="\t", index=False, header=True)
    afr_ss.get_lead(anno=True, verbose=False).to_csv(f"{OUT_DIR}/{pheno_name}_AFR_leadsnps.tsv", sep="\t", index=False, header=True)
    meta_result.get_lead(anno=True, verbose=False).to_csv(f"{OUT_DIR}/{pheno_name}_META_leadsnps.tsv", sep="\t", index=False, header=True)

    # Plotting - Create Manhatthan + QQ Plots (MQQ)
    plot_eur = eur_ss.plot_mqq(title=f"{pheno_name} EUR", anno="GENENAME", verbose=verbose, save=f"{OUT_DIR}/{pheno_name}_EUR_mqq_plot.png", stratified=True)
    plt.close()
    plot_afr = afr_ss.plot_mqq(title=f"{pheno_name} AFR", anno="GENENAME", verbose=verbose, save=f"{OUT_DIR}/{pheno_name}_AFR_mqq_plot.png", stratified=True)
    plt.close()
    plot_meta = meta_result.plot_mqq(title=f"{pheno_name} META", anno="GENENAME", verbose=verbose, save=f"{OUT_DIR}/{pheno_name}_META_mqq_plot.png", stratified=True)
    plt.close()

    # LDSC h2 estimation
    ## Clean up data by dropping indels and sex chromosome, filter to hapmap3 SNPs
    eur_ss = eur_ss.filter_out(eq={"CHR": "X"}, verbose=verbose)
    eur_ss = eur_ss.fix_chr(verbose=verbose)
    eur_ss = eur_ss.filter_snp(mode="in", verbose=verbose)
    eur_ss = eur_ss.filter_hapmap3(verbose=verbose)
    eur_ss.estimate_h2_by_ldsc(
         build="38",
         verbose=verbose,
         match_allele=True,
         how="right",
         ref_ld_chr="/project/verma_shared/projects/idp_gwas/1000G_LDScores/EUR/ALL_ensemble_1000G_hg38_EUR_chr", # Using 1000 genomes EUR LD scores
         w_ld_chr="/project/verma_shared/projects/idp_gwas/1000G_LDScores/EUR/ALL_ensemble_1000G_hg38_EUR_chr",
         munge=False,
         munge_kwargs={"info": 0.9, "maf": 0.01, "exclude_hla": True},
         print_coefficients="ldsc"
    )
    eur_ss.ldsc_h2.to_csv(f"{OUT_DIR}/{pheno_name}_EUR_ldsc.tsv", sep="\t", index=False, header=True) # Write LDSC outputs to file

    afr_ss = afr_ss.filter_out(eq={"CHR": "X"})
    afr_ss = afr_ss.fix_chr()
    afr_ss = afr_ss.filter_snp(mode="in")
    afr_ss = afr_ss.filter_hapmap3()
    afr_ss.estimate_h2_by_ldsc(
         build="38",
         verbose=verbose,
         match_allele=True,
         how="right",
         ref_ld_chr="/project/verma_shared/projects/idp_gwas/1000G_LDScores/AFR/ALL_ensemble_1000G_hg38_AFR_chr", # Using 1000 genomes AFR LD scores
         w_ld_chr="/project/verma_shared/projects/idp_gwas/1000G_LDScores/AFR/ALL_ensemble_1000G_hg38_AFR_chr",
         munge=True,
         munge_kwargs={"info": 0.9, "maf": 0.01, "exclude_hla": True},
         print_coefficients="ldsc"
    )
    afr_ss.ldsc_h2.to_csv(f"{OUT_DIR}/{pheno_name}_AFR_ldsc.tsv", sep="\t", index=False, header=True) # Write LDSC outputs to file

process_sumstats(pheno_name)
