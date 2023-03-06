* In this section, we will go over how to run the Saddlepoint Approximation Test (SPA test) on binary phenotypes with unbalanced case-control ratios. <br/>
* This section was made by Rounak Dey <br/>
* We will run all commands using Rstudio.


Table of Contents
=================

* [Set up the pre-requisites](#set-up-the-pre-requisites)
   * [Go to <a href="https://workshop.colorado.edu/rstudio" rel="nofollow">https://workshop.colorado.edu/rstudio</a> and login with the same username and password](#go-to-httpsworkshopcoloradoedurstudio-and-login-with-the-same-username-and-password)
   * [Install and load the SPAtest package](#install-and-load-the-spatest-package)
   * [Functions to generate the data and generate QQ plots](#functions-to-generate-the-data-and-generate-qq-plots)
* [Generate data and run SPA test](#generate-data-and-run-spa-test)
   * [Example 1: First, generate a balanced (prevalence 50%) phenotype, and common variants (MAF 10%):](#example-1-first-generate-a-balanced-prevalence-50-phenotype-and-common-variants-maf-10)
   * [Example 2: Now, try a moderately unbalanced phenotype (prevalence 5%), and low-frequency variants (MAF 1%)](#example-2-now-try-a-moderately-unbalanced-phenotype-prevalence-5-and-low-frequency-variants-maf-1)
   * [Example 3: Extremely unbalanced phenotype (prevalence 1%) and low-frequency variants (MAF 5%)](#example-3-extremely-unbalanced-phenotype-prevalence-1-and-low-frequency-variants-maf-5)
* [Other useful options](#other-useful-options)



# Set up the pre-requisites

## Go to https://workshop.colorado.edu/rstudio and login with the same username and password

In this section, we will copy and paste the provided commands to the Rstudio console and check the output plots in the Rstudio plots panel on the right

![Rstudio_console_plot](https://github.com/weizhou0/ISGW_rare_SAIGE_hands_on/blob/main/img/console_Rstudio3.png
)

## Load the SPAtest package

The SPAtest package is pre-installed in the workshop cluster. 
Load the SPAtest package:

	library("SPAtest")

You can also install it on your local machine using: install.packages("SPAtest")


## Functions to generate the data and generate QQ plots

Function to generate the genotypes and phenotypes under no association:

	generate_data_null<-function(nSamples=1000,nSNPs=10000,prevalence,MAF)
	{
		genos<-matrix(rbinom(nSamples*nSNPs,2,MAF),nSNPs,nSamples)

		#Simulate a binary covariate (eg. sex), and a continuous covariate (eg. BMI)
		X1<-rbinom(nSamples,1,0.5)	#Binary covariate with 0.5 success probability.
		X2<-rnorm(nSamples,0,1)		#Continuous covariate with mean=0 and SD=1.
		cov<-cbind(X1-mean(X1),X2-mean(X2))		#Centering covariates for convenience

		lin.comp<-log(prevalence/(1-prevalence))+cov%*%c(0.5,0.5)
		mu<-exp(lin.comp)/(1+exp(lin.comp))	
		pheno<-rbinom(nSamples,1,mu)
		return(list(pheno=pheno,genos=genos,cov=cov))
	}
Function to generate the QQ plots:

	plot_qq<-function(pval,title)
	{
		pval.ord<-pval[order(pval)]
		p.unif<-(1:length(pval))/length(pval)
		plot(-log10(p.unif),-log10(pval.ord),xlab="-log10(Expected p-values)",ylab="-log10(Observed p-values)",main=title,pch=16)
		abline(a=0,b=1)
	}


# Generate data and run SPA test

## Example 1: First, generate a balanced (prevalence 50%) phenotype, and common variants (MAF 10%):
        #set a random number generator so the same results will be generated every time we randomly simulate the data
	set.seed(1)
	data<-generate_data_null(prevalence=0.5,MAF=0.1)
Run SPA test:

	results<-ScoreTest_SPA(genos=data$genos,pheno=data$pheno,cov=data$cov)

The output results contains the p values with (`p.value`) and without (`p.value.NA`) SPA adjustment. Now, we generate QQ plots for Score tests with and without SPA:
<!--
	png("QQplots_workshop_SPAtest1.png",height=800,width=1200,pointsize=25)
-->
	par(mfrow=c(1,2))
	plot_qq(results$p.value.NA,title="Score test without SPA")
	plot_qq(results$p.value,title="Score test with SPA")
<!--
	dev.off()
-->

Example output:
![QQ plots for Example 1](https://github.com/weizhou0/ISGW_rare_SAIGE_hands_on/blob/main/img/QQplots_workshop_SPAtest1.png)

Notice that both results in calibrated QQ plots.

## Example 2: Now, try a moderately unbalanced phenotype (prevalence 5%), and low-frequency variants (MAF 1%)
	set.seed(1)
	data<-generate_data_null(prevalence=0.05,MAF=0.01)
	results<-ScoreTest_SPA(genos=data$genos,pheno=data$pheno,cov=data$cov)
<!--
	png("QQplots_workshop_SPAtest2.png",height=800,width=1200,pointsize=25)
-->
	par(mfrow=c(1,2))
	plot_qq(results$p.value.NA,title="Score test without SPA")
	plot_qq(results$p.value,title="Score test with SPA")
<!--
	dev.off()
-->	
Example output:
![QQ plots for Example 2](https://github.com/weizhou0/ISGW_rare_SAIGE_hands_on/blob/main/img/QQplots_workshop_SPAtest2.png)

Now, we see the inflation in score test when not using SPA adjustment. But SPA adjustment results in no inflation.
## Example 3: Extremely unbalanced phenotype (prevalence 1%) and low-frequency variants (MAF 5%)
	set.seed(1)
	data<-generate_data_null(prevalence=0.01,MAF=0.05)
	results<-ScoreTest_SPA(genos=data$genos,pheno=data$pheno,cov=data$cov)
<!--
	png("QQplots_workshop_SPAtest3.png",height=800,width=1200,pointsize=25)
-->
	par(mfrow=c(1,2))
	plot_qq(results$p.value.NA,title="Score test without SPA")
	plot_qq(results$p.value,title="Score test with SPA")
<!--
	dev.off()
-->
Example output:
![QQ plots for Example 3](https://github.com/weizhou0/ISGW_rare_SAIGE_hands_on/blob/main/img/QQplots_workshop_SPAtest3.png)

Later, you may play around with different prevalences and MAFs to see how they affect the type I error inflation in the Score test, and evaluate the performance of SPA test.

# Other useful options

* Effect sizes can be estimated using Firth’s method, and thus computationally expensive. Therefore,
it is recommended that beta parameters are only to be estimated when the p-value is very small
(denoted by beta.out = TRUE, and beta.Cutoff = 5*10^-7). 
* More information for the package can be found [here](https://cran.rstudio.com/web/packages/SPAtest/SPAtest.pdf) 
