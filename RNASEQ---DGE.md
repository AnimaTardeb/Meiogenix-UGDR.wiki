
## Why?

This wiki is considered as notes of my work. However, it could be useful for some beginners in differential gene analysis (DGE).
Several tutorials are present to help in the DGE analysis. Following those tutorials, I was able to create my own pipeline to analyse RNASeq data. The most relevant for me are: 

* [HBC-DGE-workshop](https://hbctraining.github.io/DGE_workshop_salmon/schedule/)
* [DESeq2 tutorial ](http://bioconductor.org/packages/devel/bioc/vignettes/DESeq2/inst/doc/DESeq2.html)


Many tools/methods are available to analyse differential gene expression and each is build on specific model. Various studies described comparisons between those tools/methods [see this article](https://bmcbioinformatics.biomedcentral.com/articles/10.1186/1471-2105-14-91).

In this wiki I will be using DESeq2 to analyse my RNASeq data for DGE. 

## How ?
1. I like loading all the packages, inputs and outputs (files and folders) before starting my analysis
```R

source("http://www.Bioconductor.org/biocLite.R")
#biocLite( c("ShortRead","DESeq", "edgeR") )

library( "DESeq2" )
library("RColorBrewer")
library("ggplot2") #Best plots
library("ggrepel") #Avoid overlapping labels
library("ggpubr")

#/////////////////
#Read input file
inputcondition = "smooth_muscle_contractility3.csv"
inputMcount = "MergedCounts.csv"
inputlengthgene= "genelengthMeng.txt"
gf = "Homo_sapiens.GRCh37.75.gtf"

outputcpm  = "2019_ABgorupsCPM2.txt"
outputrpkm = "2019_ABgorupsrpkm2.txt"

#read metadata
sri = read.csv(inputcondition, stringsAsFactors=FALSE, sep=";")
sri = sri[order(sri$donors),]

#read counts matrix
MergedCount=read.table(inputMcount, header=T,sep=";",row.names = 1)
gene=read.table(inputlengthgene, header=T,sep="\t",row.names = 1)
```