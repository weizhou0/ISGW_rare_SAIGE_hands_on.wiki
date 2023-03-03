In this tutorial, we will perform single-variant association tests using SAIGE, which accounts for sample relatedness, unbalanced case-control ratios in binary phenotypes, and is scalable for large data sizes. <br/>
We will use **Rstudio terminal to run Linux commands** first and then use **Rstudio console to run R scripts** to generate the QQ plots. 


Table of Contents
=================

* [Get Ready](#get-ready)
* [Running SAIGE for single variant association tests](#running-saige-for-single-variant-association-tests)
   * [SAIGE has two steps](#saige-has-two-steps)
   * [Step 1: fitting the null logistic/linear mixed model](#step-1-fitting-the-null-logisticlinear-mixed-model)
      * [Input files](#input-files)
      * [Fit the null logistic mixed model for binary traits (<em>--traitType=binary</em>)](#fit-the-null-logistic-mixed-model-for-binary-traits---traittypebinary)
      * [Output files](#output-files)
   * [Step 2: performing single-variant association tests](#step-2-performing-single-variant-association-tests)
      * [Input files](#input-files-1)
      * [Perform single-variant association tests](#perform-single-variant-association-tests)
      * [Output file](#output-file)
   * [Generate QQ plots for association p-values](#generate-qq-plots-for-association-p-values)
   * [Other useful options and notes](#other-useful-options-and-notes)
      * [Useful options specifically for binary phenotypes](#useful-options-specifically-for-binary-phenotypes)

# Get Ready
1. Go to https://workshop.colorado.edu/rstudio and login with your username and password (**SKIP if you are already on the Rstudio from Part 1**)
2. Click the terminal tab </br>

![](https://github.com/weizhou0/ISGW_rare_SAIGE_hands_on/blob/main/img/terminal_Rstudio2.png)


3. Copy the example data folder to your home directory and go to the folder extdata
```
cd
cp -r /home/weiz/extdata ./
cd extdata
```
4. Run the following command to call the singularity container of SAIGE/SAIGE-GENE.
```
singularity run /usr/local/lib/singularity/saige.sif
```
![](https://github.com/weizhou0/ISGW_rare_SAIGE_hands_on/blob/main/img/Singularity.png)

After this session is done, type *exit* to quit the singularity

# Running SAIGE for single variant association tests
## SAIGE has two steps
![2 steps in SAIGE](https://github.com/weizhou0/ISGW_rare_SAIGE_hands_on/blob/main/img/SAIGE_outline.png)

## Step 1: fitting the null logistic/linear mixed model
* For **binary traits**, a null logistic mixed model will be fitted (*--traitType=binary*).  <br/>
* For **quantitative traits**, a null linear mixed model will be fitted (*--traitType=quantitative*) and needs to be inverse normalized (*--invNormalize=TRUE*) <br/>


### Input files
1. Genotype file for constructing the genetic relationship matrix (GRM)  <br/>
SAIGE takes the PLINK binary file for the genotypes and assumes the file prefix is same for .bed, .bim. and .fam. This example plink file contains genotypes for 128,868 genetic markers of 1,000 samples (100 families, each family has 10 members)  <br/>
./input/nfam_100_nindep_0_step1_includeMoreRareVariants_poly.v2.bed
./input/nfam_100_nindep_0_step1_includeMoreRareVariants_poly.v2.bim
./input/nfam_100_nindep_0_step1_includeMoreRareVariants_poly.v2.fam


2. Phenotype file (contains non-genetic covariates if any, such as gender and age)
The file can be either space or tab-delimited with a header. It is required that the file contains one column for sample IDs and one column for the phenotype. It may contain columns for non-genetic covariates. <br/>
Note: Current version of SAIGE does not support categorical covariates that have more than two categories. For categorical covariates, please use dummy variables.
```
#To take a look at the file
head ./input/pheno_1000samples.txt_withdosages_withBothTraitTypes.txt
```
![2 steps in SAIGE](https://github.com/weizhou0/ISGW_rare_SAIGE_hands_on/blob/main/img/pheno_head.png)


### Fit the null logistic mixed model for binary traits (*--traitType=binary*):

```
step1_fitNULLGLMM.R     \
        --plinkFile=./input/nfam_100_nindep_0_step1_includeMoreRareVariants_poly.v2 \
        --phenoFile=./input/pheno_1000samples.txt_withdosages_withBothTraitTypes.txt \
        --phenoCol=y_binary \
        --covarColList=x1,x2 \
        --sampleIDColinphenoFile=IID \
        --traitType=binary        \
        --outputPrefix=./output/example_binary \
        --IsOverwriteVarianceRatioFile=TRUE \
        --nThreads=4
```
* --plinkFile Path to plink file for creating the genetic relationship matrix (GRM)
* --phenoFile Path to the phenotype file
* --phenoCol Column name for phenotype to be tested in the phenotype file
* --covarColList List of covariates (comma separated), matching column names in the phenotype file
* --sampleIDColinphenoFile Column name of sample IDs in the phenotype file
* --traitType binary/quantitative
* --outputPrefix Path and prefix of the output files
* --IsOverwriteVarianceRatioFile Whether to overwrite the variance ratio file if the file already exists
* --nThreads number of CPUs to be used for Step 1. **Note:** the computation time linearly decreases as the nThreads increases

For more detailed parameter list. You may run

step1_fitNULLGLMM.R --help


The screen output ends with the following text if the job above has been run successfully  <br/>

**The values in the decimal might be different due to the rounding errors of different machines** <br/>
![screen output](https://github.com/weizhou0/ISGW_rare_SAIGE_hands_on/blob/main/img/ScreenShot_Step1_SAIGE_new_log.png)

Note for Quantitative traits, if not normally distributed, inverse normalization needs to be specified to be TRUE *--invNormalize=TRUE* and *--traitType=quantitative*

### Output files

1. model file containing the null model fitting results in an R list named modglmm (**input for step 2**) <br/>
./output/example_binary.rda

<!-- ```
#To check the results
#open R
R
```
```
#Following are R scripts
#load the model file in R
load("./output/example_binary.rda")
#check what items are in the modglmm
names(modglmm)
#check items by their names
modglmm$theta
q() #quit R
#Save workspace image? [y/n/c]
#no need to save the workspace
n
```

![2 steps in SAIGE-GENE](https://github.com/weizhou0/ISGW_rare_SAIGE_hands_on/blob/main/img/SAIGE-step1-output.png)
-->

2. variance ratio file(**input for step 2**) <br/>
./output/example_quantitative.varianceRatio.txt

<!--
```
less -S ./output/example_binary.varianceRatio.txt
```
-->

3. association result file for the subset of randomly selected markers for estimate the variance ratio (temp file, won't be used next) <br/>
./output/example_quantitative_30markers.SAIGE.results.txt


<!--
```
less -S ./output/example_binary_30markers.SAIGE.results.txt
```
-->



## Step 2: performing single-variant association tests
* For **binary traits**, saddlepoint approximation will used to account for case-control imbalance.
* File formats for dosages/genotypes of genetic variants to be tested can be used: VCF, [BGEN](https://bitbucket.org/gavinband/bgen/overview), [SAV](https://github.com/statgen/savvy)


### Input files
1. Dosage/genotype file containing dosages or gentoypes of markers to test <br/>
SAIGE supports different formats for dosages: VCF, BCF, [BGEN](http://www.well.ox.ac.uk/~gav/bgen_format/bgen_format_v1.2.html) and [SAV](https://github.com/statgen/savvy). We will use BGEN in the example today

<!--
* VCF containing dosages
```
zcat ./input/dosage_10markers.vcf.gz | less -S
./input/dosage_10markers.vcf.gz.csi
```
-->


* BGEN <br/>
```
./input/nfam_1000_n.index_1_MAF_0.01.bgen
./input/nfam_1000_n.index_1_MAF_0.01.bgen.bgi
```


<!--
* VCF containing genotypes
```
zcat ./input/genotype_10markers.vcf.gz | less -S
./input/genotype_10markers.vcf.gz.csi
```

* VCF containing dosages
```
zcat ./input/dosage_10markers.vcf.gz | less -S
./input/dosage_10markers.vcf.gz.csi
```

* SAV
```
./input/dosage_10markers.sav
./input/dosage_10markers.sav.s1r
```
-->

2. Sample file <br/>
This file contains one column for sample IDs corresponding to the sample order in the dosage file. **No header is included.**
The file is ONLY for BGEN input.
```
head ./input/samplelist.txt
```

3. Model file **from step 1**
./output/example_binary.rda


4. Variance ratio file **from step 1**
./output/example_binary.varianceRatio.txt


### Perform single-variant association tests
<!--
```
#VCF input with genotypes --vcfField=GT
Rscript step2_SPAtests.R        \
        --vcfFile=./input/genotype_100markers.vcf.gz    \
        --vcfFileIndex=./input/genotype_100markers.vcf.gz.csi     \
        --vcfField=GT   \
        --SAIGEOutputFile=./output/genotype_100markers_marker_vcf.txt \
        --chrom=1       \
        --minMAF=0 \
        --minMAC=20 \
        --LOCO=FALSE \
        --GMMATmodelFile=./output/example_binary.rda \
        --varianceRatioFile=./output/example_binary.varianceRatio.txt   \
        --is_output_moreDetails=TRUE
#VCF input with dosages (--vcfField=DS)
step2_SPAtests.R \
        --vcfFile=./input/dosage_10markers.vcf.gz \
        --vcfFileIndex=./input/dosage_10markers.vcf.gz.csi \
        --vcfField=DS \
        --chrom=1 \
        --minMAF=0.0001 \
        --minMAC=4 \
        --GMMATmodelFile=./output/example_binary.rda \
        --varianceRatioFile=./output/example_binary.varianceRatio.txt \
        --SAIGEOutputFile=./output/example_binary.SAIGE.vcf.dosage.txt \
        --numLinesOutput=2 \
        --IsOutputAFinCaseCtrl=TRUE
#BGEN input for dosages, --sampleFile is required for BGEN
Rscript step2_SPAtests.R        \
        --bgenFile=./input/genotype_100markers.bgen    \
        --bgenFileIndex=./input/genotype_100markers.bgen.bgi \
        --sampleFile=./input/samplelist.txt \
        --AlleleOrder=ref-first \
        --SAIGEOutputFile=./output/genotype_100markers_marker_bgen_fullGRMforNull_with_vr.txt    \
        --chrom=1       \
        --minMAF=0 \
        --minMAC=20 \
        --GMMATmodelFile=./output/example_binary.rda \
        --varianceRatioFile=./output/example_binary.varianceRatio.txt \
        --is_Firth_beta=TRUE    \
        --pCutoffforFirth=0.05 \
        --is_output_moreDetails=TRUE    \
        --LOCO=TRUE
#PLINK input: Using –bedFile, –bimFile, –famFile, –AlleleOrder for PLINK input
Rscript step2_SPAtests.R        \
        --bedFile=./input/genotype_100markers.bed       \
        --bimFile=./input/genotype_100markers.bim       \
        --famFile=./input/genotype_100markers.fam       \
        --AlleleOrder=alt-first \
        --SAIGEOutputFile=./output/genotype_100markers_marker_plink.txt \
        --chrom=1       \
        --minMAF=0 \
        --minMAC=20 \
        --GMMATmodelFile=./output/example_binary.rda \
        --varianceRatioFile=./output/example_binary.varianceRatio.txt   \
        --LOCO=TRUE \
        --is_output_moreDetails=TRUE

```
-->
```
Rscript step2_SPAtests.R        \
        --bgenFile=./input/nfam_1000_n.index_1_MAF_0.01.bgen    \
        --bgenFileIndex=./input/nfam_1000_n.index_1_MAF_0.01.bgen.bgi \
        --sampleFile=./input/samplelist.txt \
        --AlleleOrder=ref-first \
        --SAIGEOutputFile=./output/example_binary.SAIGE.bgen.txt    \
        --chrom=1       \
        --minMAF=0 \
        --minMAC=20 \
        --GMMATmodelFile=./output/example_binary.rda \
        --varianceRatioFile=./output/example_binary.varianceRatio.txt \
        --is_Firth_beta=TRUE    \
        --pCutoffforFirth=0.05 \
        --is_output_moreDetails=TRUE    \
        --LOCO=TRUE
```
* --bgenFile Path to bgen file.
* --bgenFileIndex Path to the .bgi file (index of the bgen file)
* --sampleFile Path to the file that contains one column for IDs of samples in the dosage file
* --chrom chromosome of the markers in bgen. **Note** only one chromosome can be tested in each job.
* --minMAF Minimum minor allele frequency for markers to be tested
* --minMAC Minimum minor allele count for markers to be tested
* --GMMATmodelFile Path to the input file containing the glmm model, which is output from step 1
* --varianceRatioFile Path to the input file containing the variance ratio, which is output from the step 1
* --SAIGEOutputFile Path to the output file containing assoc test results
* --numLinesOutput Number of markers to be output to the file each time
* --is_output_moreDetails  Whether to output heterozygous and homozygous counts in cases and controls. By default, FALSE. If True, the columns homN_Allele2_cases, hetN_Allelelogical2_cases, homN_Allele2_ctrls, hetN_Allele2_ctrls will be output [default=FALSE]

For more detailed parameter list. You may run

step2_SPAtests.R --help


The screen output ends with the following text if the job above has been run successfully
**numPassMarker: 4950** indicates that 4950 markers that pass the filtering (--minMAF, --minMAC) have been tested  <br/>
![screen output](https://github.com/weizhou0/ISGW_rare_SAIGE_hands_on/blob/main/img/ScreenShot_Step2_SAIGE_new_log.png)


### Output file
A file with association test results
```
#To take a look at the file
head ./output/example_binary.SAIGE.bgen.txt
```
NOTE:
> Association results are with regard to Allele2.
> For binary traits, the header of the output file:

* CHR: chromosome
* POS: genome position
* SNPID: variant ID
* Allele1: allele 1
* Allele2: allele 2
* AC_Allele2: allele count of allele 2
* AF_Allele2: allele frequency of allele 2
* MissingRate: missing rate (If the markers in the dosage/genotype input are imputed with is_imputed_data=TRUE, imputationInfo will be output instead of MissingRate)
* imputationInfo: imputation info (output with is_imputed_data=TRUE). If not in dosage/genotype input file, will output 1
* BETA: effect size of allele 2
* SE: standard error of BETA
* Tstat: score statistic of allele 2
* var: estimated variance of score statistic
* p.value: p value (with SPA applied for binary traits)
* p.value.NA: p value when SPA is not applied (only for binary traits)
* Is.SPA.converge: whether SPA is converged or not (only for binary traits)

if --condition= is used for conditioning analysis, the conditional analysis results will be output
* BETA_c, SE_c, Tstat_c, var_c, p.value_c, p.value.NA_c


* AF_case: allele frequency of allele 2 in cases (only for binary traits)
* AF_ctrl: allele frequency of allele 2 in controls (only for binary traits)
* N_case: sample size in cases (only for binary traits)
* N_ctrl: sample size in controls (only for binary traits)

if --is_output_moreDetails=TRUE
* homN_Allele2_cases, hetN_Allele2_cases, homN_Allele2_ctrls, hetN_Allele2_ctrls will be output for sample sizes with different genotypes in cases and controls (only for binary traits)


## Generate QQ plots for association p-values
**We need to use R script for plotting, so please switch to the console in Rstutio**
![console_Rstudio](https://github.com/weizhou0/ISGW_rare_SAIGE_hands_on/blob/main/img/console_Rstudio.png)

The output results contain the p values with (p.value) and without (p.value.NA) SPA adjustment. Now, we generate QQ plots for Score tests with and without SPA. 

```
#Set the working directory in Rstudio console to the extdata folder. Please change the path if the extdata folder is not in your home directory on the cluster
setwd("~/extdata/") 
```

```

#read in the output file in the output folder in extdata
data = read.table("./output/example_binary.SAIGE.bgen.txt", header=T)

#function to generate a QQ plot
plot_qq<-function(pval,title)
{
	pval.ord<-pval[order(pval)]
	p.unif<-(1:length(pval))/length(pval)
	plot(-log10(p.unif),-log10(pval.ord),xlab="-log10(Expected p-values)",ylab="-log10(Observed p-values)",main=title,pch=16)
	abline(a=0,b=1)
}

par(mfrow=c(1,2))
plot_qq(data$p.value.NA,title="SAIGE without SPA")
plot_qq(data$p.value,title="SAIGE with SPA")
```

![QQ plot](https://github.com/weizhou0/ISGW_rare_SAIGE_hands_on/blob/main/img/output_SAIGE_plot.png)


<!--
Tstat_cond, p.value_cond, varT_cond, BETA_cond, SE_cond: summary stats for conditional analysis


### An example with a signal
* p.value in Step 2 for the marker is ~5.46 x 10^-7
```
##the phenotype has case-control ratio 1:9 for 1000 samples in 100 families.
step1_fitNULLGLMM.R     \
        --plinkFile=./input/nfam_100_nindep_0_step1_includeMoreRareVariants_poly.v2 \
        --phenoFile=./input/Prev_0.1_nfam_1000.pheno_positive_pheno.txt \
        --phenoCol=y \
        --covarColList=x1,x2 \
        --sampleIDColinphenoFile=IID \
        --traitType=binary        \
        --outputPrefix=./output/example_binary_positive_signal \
        --nThreads=1
step2_SPAtests.R        \
        --vcfFile=./input/nfam_1000_MAF0.2_nMarker1_nseed200.vcf.gz \
        --vcfFileIndex=./input/nfam_1000_MAF0.2_nMarker1_nseed200.vcf.gz.tbi \
        --vcfField=GT \
        --chrom=1 \
        --minMAF=0.0001 \
        --minMAC=1 \
        --GMMATmodelFile=./output/example_binary_positive_signal.rda \
        --varianceRatioFile=./output/example_binary_positive_signal.varianceRatio.txt \
        --SAIGEOutputFile=./output/example_binary_positive_signal.assoc.step2.txt \
        --numLinesOutput=2 \
        --IsOutputAFinCaseCtrl=TRUE
## take a look at the output association results
less -S ./output/example_binary_positive_signal.assoc.step2.txt
#p.value = 5.46 x 10^-7, p.value.NA = 1.98x 10^-7 (without SPA to account for unbalanced case-control ratio)
```
-->

### Other useful options and notes
* --minMAC, --minMAF Minimum minor allele frequency and Minimum minor allele count for markers to be tested. The higher threshold between minMAC and minMAF will be used
* --minInfo Minimum imputation score for imputed markers to be tested
* --condition = Genetic marker ids (**chr:pos:ref:alt**) separated by comma. e.g.chr3:101651171:C:T,chr3:101651186:G:A
* conditioning markers MUST be specified in the same order as stored in the dosage file (e.g. in the VCF file)
* To query and test a subset of markers
* * both variant IDs (chr:pos:ref:alt) and range of chromosome positions (chr start end) (--idstoIncludeFile=./input/includeID.list_1, --rangestoIncludeFile=./input/includerange.txt)
* * for VCF and SAV input, when query with chromosome range,  only one range of chromosome positions can be specified (--rangestoIncludeFile=./input/includerange_oneline.txt)
* --markers_per_chunk can be used to specify the number of markers to test and output as one chunk. default=10000. Note that a small number may slow down the job. It is required that this number is >= 1000.
* If LOCO=TRUE (by default), --chrom MUST be specified, so genotype/dosage file should only contain one chromosome
* For VCF/BCF/SAV input, --vcfField=DS to test dosages and  --vcfField=GT to test genotypes. Use --vcfFile to specify VCF, BCF or SAV files. For VCF and BCF input, a .csi index file is required in the same directory. For SAV input, a .s1r index file created with savvy is required in the same directory. Index files need to have the same name as the VCF, BCF, or SAV files with suffix: csi or s1r. Note: --vcfFileIndex is used to specify the index file. This option has been removed version >= 1.1.4.
* By default, missing genotypes/dosages will be imputed as the best guessed gentoypes/dosages (as round(2*freq) with --impute_method=best_guess). Note that currently dropping samples with missing genotypes/dosages is not supported
* --sampleFile is used specify a file with sample IDs for bgen file.

## Useful options specifically for binary phenotypes
* For binary traits, use --is_output_moreDetails=TRUE to output heterozygous and homozygous counts as well as allele frequencies in cases and controls
* For binary traits,, effect sizes can be estimated more accurately through the Firth's Bias-Reduced Logistic Regression by setting --is_Firth_beta=TRUE and --pCutoffforFirth=0.05. The effect sizes of markers with p-value <= pCutoffforFirth will be estimated through the Firth's Bias-Reduced Logistic Regression.




