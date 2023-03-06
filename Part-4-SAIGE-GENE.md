In this tutorial, we will perform set-based association tests using SAIGE-GENE, which is implemented in the SAIGE library. <br/>
We will use **Rstudio terminal to run Linux commands**


Table of Contents
=================

* [Get Ready](#get-ready) (**Skip this if you've already done Part 2, please switch to the Rstudio terminal**)
* [Running SAIGE-GENE for set-based association tests](#running-saige-gene-for-set-based-association-tests)
   * [Step 0: creating a sparse GRM](#step-0-creating-a-sparse-grm)
      * [Input file](#input-file)
      * [Output files](#output-files)
   * [Step 1: fitting the null logistic/linear mixed model](#step-1-fitting-the-null-logisticlinear-mixed-model)
      * [Input files](#input-files)
      * [Fit the null logistic mixed model for binary traits (<em>--traitType=binary</em>) and then estimate the categorical variance ratio:](#fit-the-null-logistic-mixed-model-for-binary-traits---traittypebinary-and-then-estimate-the-categorical-variance-ratio)
      * [Output files](#output-files-1)
   * [Step 2: performing the set-based association tests](#step-2-performing-the-set-based-association-tests)
      * [Input files](#input-files-1)
      * [Perform set-based association tests](#perform-set-based-association-tests)
      * [Output files](#output-files-2)
   * [Notes and other useful options for SAIGE-GENE](#notes-and-other-useful-options-for-saige-gene)
      * [More detailed doc](##additional-documentation-can-be-found-here)
      * [Pipeline to analyze UKBB WES data on DNANexus](#pipeline-to-analyze-whole-exome-sequencing-data-in-ukbb-on-dnanexus)
      * [Step 1](#step-1)
      * [Step 2](#step-2)

**Skip Get Ready if you've already done Part 2, please switch to the Rstudio terminal**
# Get Ready 
1. Go to https://workshop.colorado.edu/rstudio and login with your username and password (**SKIP if you are already on the Rstudio from Part 1**)
2. Click the terminal tab </br>

![](https://github.com/weizhou0/ISGW_rare_SAIGE_hands_on/blob/main/img/terminal_Rstudio2.png)


3. Copy the example data folder to your home directory and go to the folder extdata **Skip this if you've already done Part 2**
```
cd
cp -r /home/weiz/extdata ./
cd extdata
```
4. Run the following command to call the singularity container of SAIGE/SAIGE-GENE. **Skip this if you've already done Part 2**
```
singularity run /usr/local/lib/singularity/saige.sif
```
![](https://github.com/weizhou0/ISGW_rare_SAIGE_hands_on/blob/main/img/Singularity.png)

After this session is done, type *exit* to quit the singularity

**Skip above if you've already done Part 2, please switch to the Rstudio terminal**



# Running SAIGE-GENE for set-based association tests
![2 steps in SAIGE-GENE](https://github.com/weizhou0/ISGW_rare_SAIGE_hands_on/blob/main/img/SAIGE-GENE_outline.png)

## Step 0: creating a sparse GRM
Note: This step is only needed for region- and gene-based tests (SAIGE-GENE) <br/> The sparse GRM only needs to be created once for each data set, e.g. a biobank, and can be used for all different phenotypes as long as all tested samples are included in it.

```
#help info
createSparseGRM.R --help

createSparseGRM.R	\
	--plinkFile=./input/nfam_100_nindep_0_step1_includeMoreRareVariants_poly.v2 \
	--nThreads=4  \
	--outputPrefix=./output/sparseGRM  \
	--numRandomMarkerforSparseKin=1000 \
	--relatednessCutoff=0.125
```

* --plinkFile Path to plink file for creating the sparse genetic relationship matrix (GRM)
* --nThreads number of CPUs to be used. **Note:** the computation time linearly decreases as the nThreads increases
* --outputPrefix Path and prefix to the output files
* --numRandomMarkerforSparseKin number of randomly selected markers to be used to identify related samples for sparse GRM [default=2000]
* --relatednessCutoff The threshold to treat two samples as unrelated. Any value below this value will be set to 0 in the sparse GRM. 0.125 is the relatedness coefficient for 3rd-degree relatives (0.5^3)

### Input file

Genotype file for constructing the genetic relationship matrix  <br/>
SAIGE takes the PLINK binary file for the genotypes and assumes the file prefix is the same one for .bed, .bim. and .fam

  ./input/nfam_100_nindep_0_step1_includeMoreRareVariants_poly.bed
  ./input/nfam_100_nindep_0_step1_includeMoreRareVariants_poly.bim
  ./input/nfam_100_nindep_0_step1_includeMoreRareVariants_poly.fam

### Output files
1. a file storing the sparse GRM
  ./output/sparseGRM_relatednessCutoff_0.125_1000_randomMarkersUsed.sparseGRM.mtx

  The sparse GRM file can be opened using the *readMM* function in the R library *Matrix*

2. a file storing IDs of the samples in the sparse GRM
  ./output/sparseGRM_relatednessCutoff_0.125_1000_randomMarkersUsed.sparseGRM.mtx.sampleIDs.txt


**The screen output ends with the following text if the job above has been run successfully**

![screen output](https://github.com/weizhou0/ISGW_rare_SAIGE_hands_on/blob/main/img/ScreenShot_Step0_SAIGEGENE.png)


## Step 1: fitting the null logistic/linear mixed model

### Input files

**same as step 1 for single-variant assoc tests** <br/>
1. Genotype file for constructing the genetic relationship matrix in the plink format <br/>

2. Phenotype file (contains non-genetic covariates if any, such as gender and age)

3. Plink file (contains random markers used for variance ratio estimation)

**output by step 0**

4. a file storing the sparse GRM  <br/>
./output/sparseGRM_relatednessCutoff_0.125_1000_randomMarkersUsed.sparseGRM.mtx

5. a file storing IDs of the samples in the sparse GRM <br/>
./output/sparseGRM_relatednessCutoff_0.125_1000_randomMarkersUsed.sparseGRM.mtx.sampleIDs.txt

### Fit the null logistic mixed model for binary traits (*--traitType=binary*) using a sparse GRM (*--useSparseGRMtoFitNULL=TRUE*) and then estimate the categorical variance ratio:

```
Rscript step1_fitNULLGLMM.R     \
        --sparseGRMFile=output/sparseGRM_relatednessCutoff_0.125_1000_randomMarkersUsed.sparseGRM.mtx   \
        --sparseGRMSampleIDFile=output/sparseGRM_relatednessCutoff_0.125_1000_randomMarkersUsed.sparseGRM.mtx.sampleIDs.txt     \
        --useSparseGRMtoFitNULL=TRUE    \
        --plinkFile=./input/nfam_100_nindep_0_step1_includeMoreRareVariants_poly_22chr.forCate_vr \
        --phenoFile=./input/pheno_1000samples.txt_withdosages_withBothTraitTypes.txt \
        --isCateVarianceRatio=TRUE \
        --phenoCol=y_binary \
        --covarColList=x1,x2 \
        --qCovarColList=x2  \
        --sampleIDColinphenoFile=IID \
        --traitType=binary        \
        --outputPrefix=./output/example_binary_sparseGRM \
        --IsOverwriteVarianceRatioFile=TRUE
```

* --plinkFile Path to plink file that contains random markers used for variance ratio estimation
* --phenoFile Path to the phenotype file
* --phenoCol Column name for phenotype to be tested in the phenotype file
* --covarColList List of covariates (comma separated), matching column names in the phenotype file
* --sampleIDColinphenoFile Column name of sample IDs in the phenotype file
* --traitType binary/quantitative
* --outputPrefix Path and prefix of the output files
* --outputPrefix_varRatio Path and prefix of the output the variance ratio file. if not specified, it will be set as the outputPrefix
* --sparseGRMFile Path to the pre-calculated sparse GRM file in Step 0.
* --sparseGRMSampleIDFile Path to the sample ID file for the pre-calculated sparse GRM in Step 0
* --useSparseGRMtoFitNULL whether to use sparse GRM to fit the null model
* --isCateVarianceRatio Whether to estimate variance ratio based on different MAC categories. Needs to be TRUE for gene-based tests for rare variants
* --IsOverwriteVarianceRatioFile Whether to overwrite the variance ratio file if the file already exists

For more detailed parameter list. You may run

step1_fitNULLGLMM.R --help


**The screen output ends with the following text if the job above has been run successfully. The values in the decimal might be different due to the rounding errors of different machines**

![screen output](https://github.com/weizhou0/ISGW_rare_SAIGE_hands_on/blob/main/img/ScreenShot_Step1_SAIGEGENE_new.png)


<!--
```
##Previous null model fitting results can be re-used when --skipModelFitting=TRUE. To only estimate the new variance ratio  
step1_fitNULLGLMM.R     \
	      --plinkFile=./input/nfam_100_nindep_0_step1_includeMoreRareVariants_poly.v2 \
        --phenoFile=./input/pheno_1000samples.txt_withdosages_withBothTraitTypes.txt \
        --phenoCol=y_binary \
        --covarColList=x1,x2 \
        --sampleIDColinphenoFile=IID \
        --traitType=binary       \
        --invNormalize=TRUE     \
        --outputPrefix=./output/example_binary \
        --outputPrefix_varRatio=./output/example_binary_cate	\
        --sparseGRMFile=./output/sparseGRM_relatednessCutoff_0.125_2000_randomMarkersUsed.sparseGRM.mtx  \
        --sparseGRMSampleIDFile=./output/sparseGRM_relatednessCutoff_0.125_2000_randomMarkersUsed.sparseGRM.mtx.sampleIDs.txt \
        --nThreads=1 \
        --skipModelFitting=TRUE \
        --IsSparseKin=TRUE      \
        --isCateVarianceRatio=TRUE  \
        --IsOverwriteVarianceRatioFile=TRUE
```
-->

### Output files
**same as the step 1 output by SAIGE for single-variant association tests** <br/>


1. model file containing the null model fitting results in an R list named modglmm (**input for step 2**) <br/>
./output/example_binary_sparseGRM.rda


2. variance ratio file(**input for step 2**) <br/>
./output/example_binary_sparseGRM.varianceRatio.txt

#
## Step 2: performing the set-based association tests

### Input files
* same as [step 1 input by SAIGE for single-variant association tests

1. Dosage/genotype file containing dosages or genotypes of markers to test <br/>
SAIGE supports different formats for dosages: VCF, BCF, [BGEN](http://www.well.ox.ac.uk/~gav/bgen_format/bgen_format_v1.2.html) and [SAV](https://github.com/statgen/savvy).We will use BGEN in the example today


* BGEN
```
./input/genotype_100markers.bgen
./input/genotype_100markers.bgen.bgi
```

2. Sample file <br/>
This file contains one column for sample IDs corresponding to the sample order in the dosage file. **No header is included.**
The file is ONLY for BGEN input.
```
head ./input/samplelist.txt
```


<!--
* VCF containing genotypes
```
zcat ./input/genotype_10markers.vcf.gz | less -S
./input/genotype_10markers.vcf.gz.csi
```

* VCF containing dosages and the VCF index file
```
zcat ./input/seedNumLow_1_seedNumHigh_200.DS.vcf.gz | less -S
# press q to quit the file view
```
index file:  ./input/seedNumLow_1_seedNumHigh_200.DS.vcf.gz.csi

-->

<!--
* SAV
```
./input/dosage_10markers.sav
./input/dosage_10markers.sav.s1r
```
-->

3. Model file **from step 1**
./output/example_binary_sparseGRM.rda


4. Variance ratio file **from step 1, but has categorical variance ratios**
./output/example_binary_sparseGRM.varianceRatio.txt


**specific to SAIGE-GENE**

5. Group file <br/>
```
less -S ./input/group_new_chrposa1a2.txt
#press q to quit the file view
```
![group file](https://github.com/weizhou0/ISGW_rare_SAIGE_hands_on/blob/main/img/groupFile2_new.png)
  The group file contains at least two lines for each gene/set. The first line has the gene/set name, followed by "var" and variant ids. The second line contains the gene/set name, followed by "anno" and variant annotations. <br/>
  There can be a third line, which has the gene/set name, followed by "wegiht" and user-specified weights for variants. The third line is optional. If it is not included in the group file, the weights will be calcuated as beta(MAF, 1, 25) by default. <br/>


6. a file storing the sparse GRM (output by step 0, same input for step 1)  <br/>
./output/sparseGRM_relatednessCutoff_0.125_1000_randomMarkersUsed.sparseGRM.mtx

7. a file storing IDs of the samples in the sparse GRM (output by step 0, same input for step 1) <br/>
./output/sparseGRM_relatednessCutoff_0.125_1000_randomMarkersUsed.sparseGRM.mtx.sampleIDs.txt

### Perform set-based association tests

```
    Rscript step2_SPAtests.R        \
        --bgenFile=./input/genotype_100markers.bgen    \
        --bgenFileIndex=./input/genotype_100markers.bgen.bgi \
        --SAIGEOutputFile=./output/genotype_100markers_bgen_groupTest_out.txt \
        --chrom=1 \
        --AlleleOrder=ref-first \
        --minMAF=0 \
        --minMAC=0.5 \
        --sampleFile=./input/samplelist.txt \
        --GMMATmodelFile=./output/example_binary_sparseGRM.rda \
        --varianceRatioFile=./output/example_binary_sparseGRM.varianceRatio.txt      \
        --sparseGRMFile=output/sparseGRM_relatednessCutoff_0.125_1000_randomMarkersUsed.sparseGRM.mtx   \
        --sparseGRMSampleIDFile=output/sparseGRM_relatednessCutoff_0.125_1000_randomMarkersUsed.sparseGRM.mtx.sampleIDs.txt  \
        --groupFile=./input/group_new_chrposa1a2.txt    \
        --annotation_in_groupTest="lof,missense:lof,missense:lof:synonymous"        \
        --maxMAF_in_groupTest=0.0001,0.001,0.01 \
        --is_output_markerList_in_groupTest=TRUE \
        --LOCO=FALSE \
        --is_fastTest=TRUE
```    

* --bgenFile Path to bgen file. Path to bgen file. Currently version 1.2 with 8 bit compression is supported
* --bgenFileIndex Path to the .bgi file (index of the bgen file)
* --sampleFile Path to the file that contains one column for IDs of samples in the dosage file. For version >= 0.38, this file is only needed for bgen files.
* --SAIGEOutputFile Path to the output file containing assoc test results
* --chrom If LOCO is specified, chrom is required. chrom is also required for VCF/BCF/SAV input. Note: the string needs to exactly match the chromosome string in the vcf/sav file. For example, 1 does not match chr1.
* --AlleleOrder alt-first or ref-first for bgen or PLINK files
* --minMAF Minimum minor allele frequency for markers to be tested. The higher threshold between minMAC and minMAF will be used [default=0].
* --minMAC Minimum minor allele count for markers to be tested. The higher threshold between minMAC and minMAF will be used [default=0.5].
* --GMMATmodelFile Path to the input file containing the glmm model, which is output from Step 1. Will be used by load()
* --varianceRatioFile Path to the input file containing the variance ratio, which is output from the Step 1
* --sparseGRMFile Path to the pre-calculated sparse GRM file that was used in Step 1
* --sparseGRMSampleIDFile Path to the sample ID file for the pre-calculated sparse GRM. No header is included. The order of sample IDs is corresponding to sample IDs in the sparse GRM
* --groupFile Path to the file containing the group information for gene-based tests. Each gene/set has 2 or 3 lines in the group file. The first element is the gene/set name. The second element in the first line is to indicate whether this line contains variant IDs (var), annotations (anno), or weights (weight). The line for weights is optional. If not specified, the default weights will be generated based on beta(MAF, 1, 25). Use --weights.beta to change the parameters for the Beta distribution. The variant ids must be in the format chr:pos_ref/alt. Elements are seperated by tab or space.
* --annotation_in_groupTest annotations of markers to be tested in the set-based tests seperated by comma. using ; to combine multiple annotations in the same test, e.g. lof,missense;lof,missense;lof;synonymous will test lof variants only, missense+lof variants, and missense+lof+synonymous variants. default: lof,missense;lof,missense;lof;synonymous
* --maxMAF_in_groupTest Max MAF for markers tested in group test seperated by comma. e.g. 0.0001,0.001,0.01, [default=0.01]
* --is_output_markerList_in_groupTest Whether to output the marker lists included in the set-based tests for each mask.[default=TRUE]
* --LOCO Whether to apply the leave-one-chromosome-out option. If TRUE, --chrom is required [default=FALSE]
* --is_fastTest Whether to use the fast mode for tests

For detailed parameter list. You may run

step2_SPAtests.R --help


**The screen output ends with the following text if the job above has been run successfully**

![screen output](https://github.com/weizhou0/ISGW_rare_SAIGE_hands_on/blob/main/img/ScreenShot_Step2_SAIGEGENE_new.png)



<!--
```
step2_SPAtests.R \
        --vcfFile=./input/genotype_10markers.vcf.gz \
        --vcfFileIndex=./input/genotype_10markers.vcf.gz.tbi \
        --vcfField=GT \
        --chrom=1 \
	--minMAF=0 \
        --minMAC=0.5 \
        --maxMAFforGroupTest=0.01       \
        --sampleFile=./input/samplelist.txt \
        --GMMATmodelFile=./output/example_binary.rda \
        --varianceRatioFile=./output/example_binary_cate.varianceRatio.txt.varianceRatio.txt \
        --SAIGEOutputFile=./output/example_binary.SAIGE.gene.txt  \
        --numLinesOutput=1 \
        --groupFile=./input/groupFile_geneBasedtest_simulation.txt    \
        --sparseSigmaFile=./output/example_binary_cate.varianceRatio.txt.varianceRatio.txt_relatednessCutoff_0.125_2000_randomMarkersUsed.sparseSigma.mtx \
        --IsSingleVarinGroupTest=TRUE


##another example, conditional analysis for gene-based tests
step2_SPAtests.R \
        --vcfFile=./input/seedNumLow_126001_seedNumHigh_127000_nfam_1000_nindep_0.sav \
        --vcfFileIndex=./input/seedNumLow_126001_seedNumHigh_127000_nfam_1000_nindep_0.sav.s1r \
        --vcfField=DS \
        --chrom=chr1 \
        --minMAF=0 \
        --minMAC=0.5 \
        --maxMAFforGroupTest=0.01       \
        --sampleFile=./input/samplelist.txt \
        --GMMATmodelFile=./output/example_binary.rda \
        --varianceRatioFile=./output/example_binary_cate.varianceRatio.txt.varianceRatio.txt  \
        --SAIGEOutputFile=./output/example_binary.SAIGE.gene_conditional.txt \
        --numLinesOutput=1 \
        --groupFile=./input/groupFile_geneBasedtest.txt    \
        --sparseSigmaFile=./output/example_binary_cate.varianceRatio.txt.varianceRatio.txt_relatednessCutoff_0.125_2000_randomMarkersUsed.sparseSigma.mtx \
        --IsOutputAFinCaseCtrl=TRUE     \
        --IsSingleVarinGroupTest=TRUE \
        --condition=chr1:33856_A/C
```
-->


### Output files
1. A file with region- or gene-based association test results
```
less ./output/genotype_100markers_bgen_groupTest_out.txt
#press q to quit the file view
```

**When there are multiple annotations and MAF cutoffs are used, p-values for each set/gene are combined using the Cauchy combination method. The Cauchy p-values are shown on the rows with the second column Group "Cauchy". They can be extracted by**
```
grep "Cauchy" ./output/genotype_100markers_bgen_groupTest_out.txt > ./output/genotype_100markers_bgen_groupTest_out_Cauchy.txt
less ./output/genotype_100markers_bgen_groupTest_out_Cauchy.txt
```

* The header of the output file:
 **Region	Group	max_MAF	Pvalue	Pvalue_Burden	Pvalue_SKAT	BETA_Burden	SE_Burden	MAC	MAC_case	MAC_control	Number_rare	Number_ultra_rare**

* Region: set name
* Group: annotation mask
* max_MAF: maximum MAF cutoff
* Pvalue: p value for SKAT-O test
* Pvalue_Burden: p value for BURDEN test
* Pvalue_SKAT: p value for SKAT test
* BETA_Burden: effect size of BURDEN test
* SE_Burden: standard error of BETA_Burden

if --condition= is used for conditioning analysis, the conditional analysis results will be output
Pvalue_cond, Pvalue_Burden_cond, Pvalue_SKAT_cond, BETA_Burden_cond, SE_Burden_cond

* MAC: minor allele count in the set
* MAC_case: minor allele count in cases
* MAC_control: minor allele count in controls
* Number_rare: number of markers that are not ultra-rare with MAC > MACCutoff_to_CollapseUltraRare (=10 by default)
* Number_ultra_rare: number of markers that are ultra-rare with MAC <= MACCutoff_to_CollapseUltraRare (=


2. A file with single-variant association test results for genetic variants included in the gene-based tests 
```
less ./output/genotype_100markers_bgen_groupTest_out.txt.singleAssoc.txt
#press q to quit the file view
```
Same as the output by SAIGE for single-variant association tests


## Notes and other useful options for SAIGE-GENE

### Additional documentation can be found [here](https://saigegit.github.io/SAIGE-doc/docs/set.html)

### [Pipeline](https://saigegit.github.io/SAIGE-doc/docs/UK_Biobank_WES_analysis.html) to analyze whole-exome sequencing data in UKBB on DNANexus 

### Step 1
* Multiple variance ratios need to be estimated based on different minor allele count categories with *--isCateVarianceRatio=TRUE*
    * Different from Step 1 in SAIGE for single-variant tests in SAIGE, in which only a single variance ratio is estiamted
    * By default, two variance ratios are estiamted for 10 <= MAC < 20 and MAC >= 20.
    * Use *--cateVarRatioMinMACVecExclude* and *--cateVarRatioMaxMACVecInclude* to modify the MAC categories
    * Note that the PLINK file need to contain at least 200 variants whose MAC fall in these categories.
    * This PLINK file is ONLY used for variance ratio estimation and contains random markers extracted from the PLINK file that is LD pruned and used for GRM and variance ratio estimation


<!--
* (Optional) To prepare for the plink file with random markers used for variance ratio estimation 
    * get ids for 1000 random markers for each MAC category
    1. calcuate allele counts for each marker in the large plink file
    ```
    plink2 --bfile ./input/nfam_100_nindep_0_step1_includeMoreRareVariants_poly_22chr --freq count --out ./input/nfam_100_nindep_0_step1_includeMoreRareVariants_poly_22chr
    ```
    2. randomly extract IDs for markers falling in the two MAC categories
    ```
    cat <(tail -n +2 ./input/nfam_100_nindep_0_step1_includeMoreRareVariants_poly_22chr.acount | awk '((2*$6-$5) < 20 && (2*$6-$5) >= 10) || ($5 < 20 && $5 >= 10) {print $2}' | shuf -n 1000) \
    <(tail -n +2 ./input/nfam_100_nindep_0_step1_includeMoreRareVariants_poly_22chr.acount | awk ' $5 >= 20 && (2*$6-$5)>= 20 {print $2}' | shuf -n 1000) > ./input/nfam_100_nindep_0_step1_includeMoreRareVariants_poly_22chr.forCate_vr.markerid.list
    ```

    3. extract markers from the large plink file
    ```
    plink2 --bfile ./input/nfam_100_nindep_0_step1_includeMoreRareVariants_poly_22chr --extract ./input/nfam_100_nindep_0_step1_includeMoreRareVariants_poly_22chr.forCate_vr.markerid.list --make-bed --out ./input/nfam_100_nindep_0_step1_includeMoreRareVariants_poly_22chr.forCate_vr
    ```
-->

### Step 2

* The commands are the same as the step 2 for single-variant assoc tests, except that
    * A group file is specified (--groupFile), which contains the genetic marker IDs, annotations and weights (if any) for each set to be tested
* Allow for multiple maskes for each set (gene or region)
    * Use --annotation_in_groupTest to list different annotations, seperated by comma. Within each annotation combination, annotations are seperated by ':'
        * e.g. "lof,missense:lof,missense:lof:synonymous" is to test lof only, missense+lof, and missense+lof+synonymous
    * Use --maxMAF_in_groupTest for different max MAF cutoffs seperated by comma
        * e.g. 0.0001,0.001,0.01 (default)
    * Use --maxMAC_in_groupTest for different max MAC cutoffs seperated by comma
        * e.g. 1,2 for singletons and doubletons
        * by default, this option is not applied
        * the max MAC will be converted to max MAF and merged to --maxMAF_in_groupTest in the analysis
    * In the example, there will be 9 masks applied to each set and the 9 p-values will be combined based on the Cauchy combination
* By default, SKAT-O test will performed (with BURDEN and SKAT test results output too). Use **--r.corr=1** to only perform BURDEN test
        * If SKAT-O tests are performed (--r.corr=0), the single-variant assoc tests results are also output
        * If only BURDEN tests are performed (--r.corr=1), the single-variant assoc tests are not performed by default. Use --is_single_in_groupTest=TRUE to output the single-variant assoc tests results.
* Use --is_output_markerList_in_groupTest=TRUE to output marker list included in each test.
* By default, the program first check if per-marker-weight is provided in the group file. If not, the program calcuates weights based on MAF from the Beta distribution with paraemters weights.beta. Use --is_no_weight_in_groupTest=TRUE to not use any weights in the tests.
* The cutoffs for single markers specified using --minMAF, --minMAC, and --minInfo are also applied in the region/set-based tests
* Same as the single-variant association tests, conditional analysis based summary stats can be performed (**--condition**)

<!--


```
 step2_SPAtests.R \
        --vcfFile=./input/seedNumLow_126001_seedNumHigh_127000_nfam_1000_nindep_0.sav \
        --vcfFileIndex=./input/seedNumLow_126001_seedNumHigh_127000_nfam_1000_nindep_0.sav.s1r \
        --vcfField=DS \
        --chrom=chr1 \
        --minMAF=0 \
        --minMAC=0.5 \
        --maxMAFforGroupTest=0.01       \
        --sampleFile=./input/samplelist.txt \
        --GMMATmodelFile=./output/example_binary.rda \
        --varianceRatioFile=./output/example_binary_cate.varianceRatio.txt.varianceRatio.txt  \
        --SAIGEOutputFile=./output/example_binary.SAIGE.gene_conditional_withspecifiedWeights.txt \
        --numLinesOutput=1 \
        --groupFile=./input/groupFile_geneBasedtest_withWeights.txt    \
        --sparseSigmaFile=./output/example_binary_cate.varianceRatio.txt.varianceRatio.txt_relatednessCutoff_0.125_2000_randomMarkersUsed.sparseSigma.mtx     \
        --IsSingleVarinGroupTest=TRUE   \
        --IsOutputPvalueNAinGroupTestforBinary=TRUE     \
        --IsAccountforCasecontrolImbalanceinGroupTest=TRUE      \
        --weightsIncludeinGroupFile=TRUE        \
        --weights_for_G2_cond=3,1       \
        --condition=chr1:32302_A/C,chr1:32304_A/C
```
-->
