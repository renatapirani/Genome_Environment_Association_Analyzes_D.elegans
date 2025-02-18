#!/bin/bash
# Filtering SNPs by MAF and then extracting one SNP per locus for SNMF analyses
# From Ipyrad VCF format output file

# Opening a loop to repeat over species:
for s in Deleg # List target taxa and assembly settings
do
    # Create a folder and change directory to that new folder
    mkdir -p /home/piranir/Deleg_ipyrad/VCFtools_SNMF_${s} 
    cd /home/piranir/Deleg_ipyrad/VCFtools_SNMF_${s}

    # Filter by MAF = 2 using VCF Tools
    vcftools --vcf /home/piranir/Deleg_ipyrad/Final_outfiles/Final.vcf \
             --recode --out ${s}_filtered --min-alleles 2 --max-missing 0.7 --mac 2

    # Extract headers and save them
    grep "#" ${s}_filtered.recode.vcf > ${s}_headers.vcf  

    # Ensure sample names don't contain underscores (replacing with hyphens)
    sed -i '/^#CHROM/ s/_/-/g' ${s}_filtered.recode.vcf

    # Step 1: Perform LD pruning on filtered SNPs (without thinning by physical distance)
    plink --vcf ${s}_filtered.recode.vcf --allow-extra-chr \
          --indep-pairwise 50 5 0.2 --out ${s}_pruned_snps

    # Extract only pruned SNPs from the filtered dataset
    plink --vcf ${s}_filtered.recode.vcf --allow-extra-chr --extract ${s}_pruned_snps.prune.in \
          --recode vcf --out ${s}_pruned_final

    # Convert final VCF to 012 format
    vcftools --vcf ${s}_pruned_final.vcf --out ${s}_pruned_final --012

    # Replace -1 with 9 to indicate missing sites
    sed -e 's/-1/9/g' ${s}_pruned_final.012 > ${s}_pruned_final_tmp.012
    mv ${s}_pruned_final_tmp.012 ${s}_pruned_final.012

done
