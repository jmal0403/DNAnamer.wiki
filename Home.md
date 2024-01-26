# _DNA N-gram Analysis Framework (DNAnamer)_
Author: John Stephen Malamon, PhD
<br>
Date: January 18, 2024 

# Table of contents
* [Introduction](#Introduction)
* [Overview](#Overview)
* [Getting-Started](#Getting-Started)
* [Demonstration 1](#Demonstration-1)
* [Demonstration 2](#Demonstration-2)
* [Benchmarking](#Benchmarking)

## Introduction

The discrete information source of DNA, nucleotide sequences, can be adequately represented as a stochastic process similar to Claude Shannon’s language model published in 1948, where nucleotides [A,C,G,T] are analogous to the letters of a word and nucleotide sequence N-grams are analogous to the words of a sentence. DNA N-grams are unique, iterative sequences of adjacent nucleotides. The total number of N-gram sequences in a set is equal to $4^N$, where N is the order or the number of consecutive nucleotide sequences. For example, the second-order DNA N-gram sequence set is:

[AA,AC,AG,AT,CA,CC,CG,CT,GA,GC,GG,GT,TA,TC,TG,TT]. 

This methodology relies on two additional hypotheses. $H_2$ requires that DNA N-grams such as bi-, tri-, and tetra-nucleotide pairings do not occur randomly, and $H_3$ requires that these N-gram frequency patterns are conserved and identifiable. In fact, it has been well-demonstrated that di-, tri-, and poly-nucleotide repeats are not random and highly conserved. Given $H_2$ and $H_3$, DNA N-gram frequency patterns can be leveraged to construct a generalized stochastic model which can be used to efficiently solve a variety of supervised classification and data reduction problems relevant to genomics and genetics. 

## Overview

A graphic illustration of this methodology and experimental design was provided below in **Figure 1**, where continuous DNA segments ranging from 10 to 100kb in length were randomly selected from each of the five species’ (human, bat, elephant, koala, and dolphin) reference genomes to develop a training and validation sets, each consisting of 20Mb of continuous DNA sequence. The main goal of this experiment was to classify unknown sequence fragments based on established DNA N-gram frequency patterns. This experiment also examined the relationship between this model’s classification performance as a function of N-gram order and segment length. Therefore, second, third, fourth, and fifth order N-grams can be analyzed and compared. Specifically, unknown human DNA segments totaling 20Mb and ranging from 10 to 100kb were classified against each of the four mammals. The five sequence lengths tested were 10, 20, 40, 80, and 100kb. The number of validation tests was equal to the total sequence length (20Mb) divided by the segment length. DNAnamer provides a highly generalized, efficient, and extensible analytical framework that can be readily applied to take on a variety of classification and data reduction problems in the fields of genomics and genetics.  
<br>
### Figure 1. Overview of DNAnamer methodology and experimental design. 
<img src="https://github.com/jmal0403/DNAnamer/blob/ec38b1534d6a8c1a7a34b7e135ba50b82f3a7dcd/vignettes/Figure_01.png" width="100%" height="100%">

## Getting Started

To get started, install and load the DNAnamer library. First, you'll need the "devtools", "remotes", and "githubinstall" packages.

```
# Install and Load "devtools"
install.packages("devtools")
library("devtools")

# Install and Load "remotes"
install.packages("remotes")
library("remotes")

# Install and Load "githubinstall"
install.packages("githubinstall")
library("githubinstall")

# Finally! We can install and load "DNAnamer"
remotes::install_git("https://github.com/jmal0403/DNAnamer", dependencies=TRUE, force=TRUE)
library(DNAnamer)
```

## Demonstration 1 
## Supervised Binary Classification
In this demonstration, we will:
  * Analyze 20MB of DNA sequence from the human and bat reference genomes
  * Calculate fifth-order N-gram frequency tables
  * Train a Support Vector Machine (SVM) model for binary classification
  * Classify unknown DNA sequence fragments 100kb in length from two species, totaling 10MB of sequence each

### Download reference genomes from the NCBI's Genome Resource Database
The Genome Resource Database can be found [here](https://www.ncbi.nlm.nih.gov/genome/browse/#!/overview/).
To get started with the analysis, we need to download the reference genomes for both species.
This is accomplished using the 'biomartr' package. These functions take a minute or so to complete.
Once this has been run, you can load the reference genomes from memory.

``` 
# Load Human Reference Genome
human.genome <- DNAnamer::loadRefGenome("Homo sapiens")

# Check that the human reference genome loaded correctly
sum(width(human.genome))

# Load Bat Reference Genome
bat.genome <- DNAnamer::loadRefGenome("Miniopterus natalensis")

# Check that the bat reference genome loaded correctly
sum(width(bat.genome))
```

### Set the experimental parameters
```
# Total Sequence of 20Mb
total.seq = 20000000

# N-gram Order
order = 5

# DNA segment length of 100kb
segment.length = 100000

# Number of Tests (N=200)
no.tests <- total.seq/segment.length
```

### Randomly pull sequence from reference genomes
```
# Get sequence data.frame from the human reference genome
human.seq.df <- DNAnamer::getSequence("Homo sapiens", human.genome, total.seq, segment.length)

# Check the resulting data.frame
dim(human.seq.df)

# Load bat reference genome
bat.seq.df <- DNAnamer::getSequence("Miniopterus natalensis", bat.genome, total.seq, segment.length)

# Check the resulting data.frame
dim(bat.seq.df)
```

The getSequences() function returns a data.frame with 200 rows of contiguous sequences 100kb in length 'segment.length'. In this demonstration, the data.frame should be 200 by 1. Next, we will calcuate the N-gram frequency tables for all DNA segments.

### Calculate N-gram frequency tables and construct test-frequency data.frames.
The number of columns is equal to number of cumulative N-grams or $4^2$ + $4^3$ + $4^4$ + $4^5$ plus one. The last column contains a variable called 'class', which indicates the species type. The test-frequency data.frame is 200 by 1361. 

``` 
# Calculate human test-frequency matrices
human.df <- DNAnamer::getFreqDF(human.seq.df, total.seq, segment.length, order, "H")

# Calculate bat test-frequency matrices
bat.df <- DNAnamer::getFreqDF(bat.seq.df, total.seq, segment.length, order, "B")
```

### Plot N-gram frequency data.frame
``` 
### 'ggpubr' is needed the ggboxplot() function
library(ggpubr)

# Extract only the second-order N-grams
human.df.2 <- getFreqTables(human.df, 2, "human")
bat.df.2 <- getFreqTables(bat.df, 2, "bat")

# Set boundaries
end <- ncol(human.df.2)-1
cols = c(2:end)

# Row-bind the two test-frequency matrices
df <- as.data.frame(dplyr::bind_rows(human.df.2, bat.df.2))

# Calculate frequency means and standard deviations
df1  = transform(df, mean=rowMeans(df[cols]), sd=apply(df[cols],1, sd))

# Convert to long format for plotting
df.long <- melt(df1, id=c('seq', 'organism', 'mean', 'sd'))

# Now we can plot 
y.upper = 0.16
dev.new(width=8, height=6, unit="in")
df.long$organism <- factor(df.long$organism, levels = c('human', 'bat'))
p <- ggboxplot(df.long, x = "seq", y = "value", color = "organism", palette = "jco", xlab="Sequence", ylab="Frequency", ylim=c(0,y.upper), notch=TRUE) + font("legend.title", face = "bold", size=18)+ font("legend.text", size=18) + font("xlab", size = 18, face = "bold")+ font("ylab", size = 18, face = "bold")

p + stat_compare_means(aes(group = organism), label = "p.signif", size=6) +  font("xy.text", size = 16)
```

### Figure 2. Plot second-order N-gram frequencies for human versus bat
<img src="https://github.com/jmal0403/DNAnamer/blob/81cfccb69342d0a5d5fc5c43c6f6e072317591dd/vignettes/Figure_02A.png" width="50%" height="50%">

### Run SVM (binary) classification

The Support Vector Machine (SVM) methodology was selected for the binary classification experiments. 
Specifically, a radial kernel was selected with a cost of 3 and a sigma value of 0.2. 

``` 
# Join the human and bat test-frequency data.frames
final.df.1 <- dplyr::bind_rows(human.df[1:no.tests,], bat.df[1:no.tests,])

# run SVM classification with 50/50 sample hold-out validation
roc.1 <- DNAnamer::runSVM(final.df.1)
roc.1$auc

# Plot the AUC
plot(roc.1) 
``` 
### Figure 3. Area under the reciever operating characteristic curve 
<img src="https://github.com/jmal0403/DNAnamer/blob/1057c4a6c4e86a2492a1f7a0b4f3679133b14553/vignettes/Figure_03.png" width="50%" height="50%">

### Conclusion - Demonstration 1
You should see the SVM validation results with an AUC of 1. This experiment can be repeated by changing the experimental parameters and re-analyzing. Next, we will classify three species using Random Forests. 

## Demonstration 2
## Supervised Multi-class Classification
In this demonstration, we will:
  * Analyze 20MB of DNA sequence from the human, bat, and elephant reference genomes
  * Calculate fifth-order N-gram frequency tables
  * Train a Random Forest (RF) model for multi-class (greater than 2 groups) classification
  * Classify unknown DNA sequence fragments 100kb in length from three species 

### Download the elephant reference genome to use a the third species
``` 
# Load Elephant Reference Genome
elephant.genome <- loadRefGenome("Elephas maximus")

# Check that the genome loaded correctly
sum(width(elephant.genome))
```

### Set the experimental parameters
```
# Total Sequence of 20Mb
total.seq = 20000000

# N-gram Order
order = 5

# DNA segment length of 100kb
segment.length = 100000

# Number of Tests (N=200)
no.tests <- total.seq/segment.length
```

### Randomly pull sequence data.frames from reference genomes
```
# Get Sequence Human Reference Genome
elephant.seq.df <- DNAnamer::getSequence("Elephas maximus", elephant.genome, total.seq, segment.length)
```

### Calculate N-gram frequency tables and construct test-frequency data.frames
``` 
# Calculate human test-frequency data.frames
elephant.df <- DNAnamer::getFreqDF(elephant.seq.df, total.seq, segment.length, order, "E")
```
### Run RF classification

The Random Forest methodology was used to classify human, bat, and elephant sequences. Specifically, 300 trees, an mtry value of 40, and 100 permutations were used. 
``` 
# Join the human, bat, and elephant test-frequency data.frames
final.df.2 <- dplyr::bind_rows(human.df, bat.df, elephant.df)

# Run Random Forest
rf.fit <- DNAnamer::runRF(final.df.2)
```

### Table 1. RF contingency table
| | Bat | Elephant | Human |
|---|---|---|---|
| Bat | 94 | 0 | 6 |
| Elephant | 0 | 100 | 0 |
| Human | 5 | 0 | 95 |

### Out-of-bag error
``` 
# Create data.frame for RF results
oob.err.data <- data.frame(
  Trees = rep(1:nrow(rf.fit$err.rate), 4), 
  Type = rep(c("OOB","B","E", "H"), each = nrow(rf.fit$err.rate)),
  Error = c(rf.fit$err.rate[,"OOB"], rf.fit$err.rate[,"B"], rf.fit$err.rate[,"E"], rf.fit$err.rate[,"H"]))

# Plot OOB Error for each class
ggplot(data = oob.err.data, aes(x = Trees, y= Error)) + geom_line(aes(color = Type)) + theme_bw() + theme(strip.background =element_rect(fill="royalblue3")) + theme(text=element_text(size=18)) + ylim(0, 0.3) 

```
### Figure 4. Out-of-bag error 
<img src="https://github.com/jmal0403/DNAnamer/blob/a275fd9a77df481a05650db2c0aa016a07f98ae9/vignettes/Figure_04.png" width="50%" height="50%">

### Conclusion - Demonstration 2

You can see the RF validation results (3 by 3 contingency table) with at least 95% accuracy.
The OOB estimate of error rate is 3.67%. 

## Benchmarking 

A computational performance benchmarking was performed on the human reference genome. Total runtimes (seconds), the number of iterations per second (iterations/second), the total memory allocated (GB), and core seconds (runtime/cores) were recorded on a 2.4 GHz 8-Core Intel Core i9 processor with 64GB of available memory. Performance benchmarks were provided for all necessary functions and the five DNA segment lengths. 20Mb of DNA sequences were processed for each of the eight benchmark experiments. Fifth-order N-gram analysis was performed to provide a realistic estimation of the computational resources required to replicate these experiments. 

### Table 2. Computational performance benchmarks for fifth-order N-gram analysis

Fifth-order N-grams were used to provide an approximation of this model’s computational performance using a total of 20Mb of DNA sequence for each benchmark. Three functions were required to perform supervised classification. They were getSequence(), getFreqDF(), and binaryClassification(). 

| Function | Segment Length (kb) | Total Runtime (seconds) | Core Seconds | Maximum Memory (GB) | Iterations per second |
|---|---|---|---|---|---|
| getSequence | 10 | 19.2 | 2.40 | 4.75 | 0.052 |
| getSequence | 20 | 18.7 | 2.34 | 4.77 | 0.054 |
| getSequence | 40 | 18.8 | 2.35 | 4.74 | 0.053 |
| getSequence | 80 | 18.5 | 2.31 | 4.77 | 0.054 |
| getSequence | 100 | 18.9 | 2.36 | 4.76 | 0.053 |
| getFreqDF | 10 | 69.6 | 8.70 | 32.3 | 0.014 |
| getFreqDF | 20 | 45.4 | 5.68 | 16.7 | 0.022 |
| getFreqDF | 40 | 34.4 | 4.3 | 12.7 | 0.029 |
| getFreqDF | 80 | 32.6 | 4.08 | 11.7 | 0.031 |
| getFreqDF | 100 | 30.8 | 3.85 | 11.5 | 0.033 |
| binaryClassification | 10 | 44.2 | 5.53 | 1.4 | 0.022 |
| binaryClassification | 20 | 10.4 | 1.3 | 0.74 | 0.096 |
| binaryClassification | 40 | 2.57 | 0.32 | 0.39 | 0.389 |
| binaryClassification | 80 | 0.89 | 0.11 | 0.22 | 0.112 |
| binaryClassification | 100 | 0.71 | 0.09 | 0.19 | 0.14 |

### Conclusion - Benchmarking

On average, the getSequence() function required 19 seconds to process 20MB of DNA using 4.7GB of memory. The getFreqDF() function calculated the N-gram frequency tables and required between 30 and 70 seconds to complete while using 12 to 32GB of memory. The average combined processing time for a fifth-order binary classification experiment was only 90 seconds or 12 seconds per processing core.