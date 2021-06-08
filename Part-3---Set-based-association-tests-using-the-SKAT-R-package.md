This tutorial will help people get familiar with R package SKAT and
learn how to run rare variant association tests with SKAT.<br/>
We will run all commands using Rstudio. 



Table of Contents
=================

* [Open Rstudio](#open-rstudio)
   * [Go to <a href="https://workshop.colorado.edu/rstudio" rel="nofollow">https://workshop.colorado.edu/rstudio</a> and login with the same username and password](#go-to-httpsworkshopcoloradoedurstudio-and-login-with-the-same-username-and-password)
* [1. load the package and data](#1-load-the-package-and-data)
   * [Option (1): We already pre-installed SKAT in colorado cluster, you can call the library by the following command.](#option-1-we-already-pre-installed-skat-in-colorado-cluster-you-can-call-the-library-by-the-following-command)
   * [Option (2): Alternatively, you can install and call SKAT package in your local library by the following command](#option-2-alternatively-you-can-install-and-call-skat-package-in-your-local-library-by-the-following-command)
   * [load the data](#load-the-data)
* [2. run SKAT model with a continuous trait](#2-run-skat-model-with-a-continuous-trait)
* [3. run SKAT model with a binary trait](#3-run-skat-model-with-a-binary-trait)
   * [SKATBinary function](#skatbinary-function)
   * [SKATBinary_Robust function](#skatbinary_robust-function)


# Open Rstudio

## Go to https://workshop.colorado.edu/rstudio and login with the same username and password

In this section, we will copy and paste the provided commands to the Rstudio console

# 1. load the package and data

The user needs to open R first (Just type R in the colorado terminal).

## Option (1): We already pre-installed SKAT in colorado cluster, you can call the library by the following command.

    ##call SKAT from pre-installed location 
    library(SKAT,lib.loc="/home/zhangchen/R/x86_64-pc-linux-gnu-library/4.0") 

## Option (2): Alternatively, you can install and call SKAT package in your local library by the following command

    ## install SKAT
    install.packages("SKAT")  
    ## call SKAT package from the local
    library(SKAT) 

    ## Warning: package 'SKAT' was built under R version 4.0.5

    ## Loading required package: Matrix

    ## Loading required package: SPAtest

    ## Warning: package 'SPAtest' was built under R version 4.0.3

## load the data


Within SKAT package, an example dataset (SKAT.example) has a genotype
matrix (Z) of 2000 individuals and 67 SNPs, vectors of continuous (y.c)
and binary (y.b) phenotypes, and a covariates matrix (X). Here we
include one continuous and one binary variable inside X for
illustration. In the real data analysis, we usually need to include age,
gender, first four principal components as covariates.

    data(SKAT.example)
    attach(SKAT.example)
    # show the header of first 10 columns of the genotype matrix Z 
    head(Z[,1:10])

    ##      [,1] [,2] [,3] [,4] [,5] [,6] [,7] [,8] [,9] [,10]
    ## [1,]    0    0    0    0    2    0    0    0    0     0
    ## [2,]    0    0    0    0    1    0    0    0    0     0
    ## [3,]    0    0    0    0    0    1    0    0    0     0
    ## [4,]    0    0    0    0    0    0    0    0    0     0
    ## [5,]    0    0    0    0    1    0    0    0    0     0
    ## [6,]    0    0    0    0    0    0    0    0    0     0

    # show the header of continuous phenotype 
    head(y.c) 

    ##             [,1]
    ## [1,]  0.49288979
    ## [2,] -1.21476992
    ## [3,]  0.08717471
    ## [4,] -0.38198332
    ## [5,]  1.08541204
    ## [6,]  1.44127983

    # show the header of binary phenotype 
    head(y.b) 

    ## [1] 1 0 0 0 1 1

    #show the header of covariates matrix. In the real data analysis, we usually need to include age, gender, first four principal components as covariates. 
    head(X)

    ##      [,1]        [,2]
    ## [1,]    0 -0.11464087
    ## [2,]    0 -1.02057835
    ## [3,]    0 -0.29705130
    ## [4,]    0  0.16815003
    ## [5,]    0  1.41987233
    ## [6,]    0 -0.09952507

# 2. run SKAT model with a continuous trait

To test for associations, SKAT Null Model function should be used in
prior to run SKAT to estimate parameters under the null model of no
associations. Then SKAT, burden and SKAT-O p-values can be calculated
through the function SKAT.

A test statistic of SKAT-O is
*Q*<sub>*ρ*</sub> = (1 − *ρ*)*Q*<sub>*S*</sub> + *ρ**Q*<sub>*B*</sub>,
where *Q*<sub>*S*</sub> is a test statistic of SKAT, and
*Q*<sub>*B*</sub> is a score test statistic of the burden test. The *ρ*
value can be specified by using the r.corr parameter (default:
r.corr=0).

    # continuous trait 
    obj<-SKAT_Null_Model(y.c ~ X, out_type="C")

    SKAT(Z,obj,method="SKATO")$p.value ##SKAT-O p.value

    ## [1] 0.003849451

    SKAT(Z, obj, r.corr=0)$p.value ##SKAT p.value

    ## [1] 0.002877041

    SKAT(Z, obj, r.corr=1)$p.value ##Burden p.value

    ## [1] 0.01507979

# 3. run SKAT model with a binary trait


## SKATBinary function


Similarly to continuous trait, SKAT Null Model function should be used
in prior. We can also get SKAT, burden and SKAT-O p-values through the
function SKATBinary.

    # binary trait
    obj<-SKAT_Null_Model(y.b ~ X, out_type="D")

    SKATBinary(Z,obj,method="SKATO")$p.value ##SKAT-O p.value

    ## [1] 0.1008976

    SKATBinary(Z, obj, method="SKAT")$p.value ##SKAT p.value

    ## [1] 0.1401991

    SKATBinary(Z, obj, method="Burden")$p.value ##Burden p.value

    ## [1] 0.06095529

## SKATBinary\_Robust function

We have recently developed a more scalable and accurate method for binary
traits, which is implemented in SKATBinary\_Robust function. This method
utilizes saddlepoint approximation and efficient resampling to address
the inflation of type I error rates when the case control ratio is
unbalanced. SKATBinary\_Robust is superior to SKATBinary in all
circumstances. Detailed description of these methods can be found in the
following reference:

Zhao, Z., Bi, W., Zhou, W., VanderHaar, P., Fritsche, L.G., Lee, S.
(2019) UK Biobank WholeExome Sequence Binary Phenome Analysis with
Robust Region-based Rare-Variant Test. AJHG,
<a href="doi:https://doi.org/10.1016/j.ajhg.2019.11.012" class="uri">doi:https://doi.org/10.1016/j.ajhg.2019.11.012</a>

    # binary trait
    obj<-SKAT_Null_Model(y.b ~ X, out_type="D")
    # Robust approach
    SKATBinary_Robust(Z,obj,method="SKATO")$p.value ##SKAT-O p.value

    ## [1] 0.1008945

    SKATBinary_Robust(Z, obj, method="SKAT")$p.value ##SKAT p.value

    ## [1] 0.1402212

    SKATBinary_Robust(Z, obj, method="Burden")$p.value ##Burden p.value

    ## [1] 0.06094939

    #if you want to see single variant p.values for each SNP. 
    out<-SKATBinary_Robust(Z,obj,method="SKATO")
    out$p.value_singlevariant

    ##  [1] 0.517613606 0.267641023 0.243077968 0.094016952 0.989691146 0.936386031
    ##  [7] 0.291974436 0.176706684 0.383320809 0.738232250 0.219492169 0.206559460
    ## [13] 0.020277599 0.473101582 0.115212906 0.396682924 0.560219245 0.647266039
    ## [19] 0.487980259 0.536108939 0.144425687 0.365599645 0.702173626 0.983502511
    ## [25] 0.946365707 0.914337580 0.009984454 0.652630421 0.107337341 0.468446688
    ## [31] 0.235160562 0.304920908 0.377231508 0.144361221 0.473101582 0.334130011
    ## [37] 0.039511323 0.884141086 0.978912011 0.656644233 0.703430384 0.237177144
    ## [43] 0.868655979 0.866219854 0.156724602 0.150575719 0.342754228 0.978912011
    ## [49] 0.294863269 0.322791389 0.926483989 0.406053418 0.926483989 0.281433914
    ## [55] 0.412104806 0.941459133 0.506060887 0.860153580 0.473086576 0.422886892
    ## [61] 0.657159566 0.484026157 0.264087222 0.322005078 0.454747534 0.292616715
    ## [67] 0.495359538
