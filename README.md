# **PlasmidHawk**

DOI:
https://doi.org/10.5281/zenodo.4405001

Sequence alignment-based lab-of-origin prediction software. Scripts and results for the [publication](https://www.biorxiv.org/content/10.1101/2020.05.22.110270v1) are in the [data/ branch](https://gitlab.com/treangenlab/plasmidhawk/-/tree/data).

## 1. System Requirements

### a. Dependencies
**Dependencies:** In order to run PlasmidHawk, you will need [Python 3.x](https://www.python.org/download/releases/3.0/), [biopython](https://biopython.org/), [plaster](https://anaconda.org/bioconda/pan-plaster), `tqdm` and [mummer-4.0.0beta2](https://github.com/mummer4/mummer/releases). Note that if installing through `conda`, you are only required to install `plaster` as the rest of the dependencies will ship with it as well.

### b. Versions

We use Plaster v1.0.0. to benchamark PlasmidHawk, which can be installed via 
```
conda install pan-plaster=1.0.0
```

### c. Hardware

No special requirement in hardware

## 2. Installation Guide

### a. Conda Install
```
conda create --name plasmidhawk python=3.7 mummer4 tqdm biopython pan-plaster=1.0.0
```
To acitvate the PlasmidHawk environment, 
```
conda activate plasmidhawk
```

### b. Install Time

It takes few minutes to install the software

## 3. Instructions for Use

### a. Usage

**Note**: The file path used in PlasmidHawk/Plaster should **NOT** contain any space. 
Otherwise, there will be an error message. 

#### **Step1** Pan-genome Construction
```
usage: plaster [-h] [-r] [-t TEMPLATE] [-o OUTPUT] [-w WORK_DIR] [-p THREADS]
               [-l LENGTH] [-i ID_CUTOFF] [-v]
               input-files [input-files ...]

positional arguments:
  input-files           a list of input fasta file names. If there is one
                        file, it is assumed that this file contains a list of
                        input files separated by a newline

optional arguments:
  -h, --help            show this help message and exit
  -r, --realign         Realign all input genomes to the resulting pangenome
                        to get a more accurate fragment mapping
  -t TEMPLATE, --template TEMPLATE
                        seed genome to use
  -o OUTPUT, --output OUTPUT
                        output pan-genome fasta and metadata file stem (does
                        not include file extension)
  -w WORK_DIR, --work-dir WORK_DIR
                        Directory to save nucmer outputs.
  -p THREADS, --threads THREADS
                        Number of threads
  -l LENGTH, --length LENGTH
                        Minimum length of sequence attached to the pan-genome
  -i ID_CUTOFF, --id-cutoff ID_CUTOFF
                        Minimum identity to record alignment in metadata
  -v, --verbose         Print verbose output

```

#### **Step2** Pan-genome Annotation

Next we will want to annotate each fragment with its known lab(s) of origin. The following command will output a file with the `_lab.tsv` suffix that contains a mapping from each lab to all of the fragments.

```
./plasmidhawk annotate [Flags]
```


```
./plasmidhawk annotate -h
usage: plasmidhawk annotate [-h] [-o OUTPUT] frag-metadata plasmid-metadata

positional arguments:
  frag-metadata         The TSV metadata generated from plaster
  plasmid-metadata      File containing information on which labs ordered
                        which plasmids

optional arguments:
  -h, --help            show this help message and exit
  -o OUTPUT, --output OUTPUT
                        output file prefix

```


#### **Step3** Lab-of-origin Prediction

We can now run the prediction mode of `plasmidhawk` and predict the source lab of input plasmids. 
```
./plasmidhawk predict [Flags]
```

```
./plasmidhawk predict -h
usage: plasmidhawk predict [-h] [-o OUTPUT] [-s] [-w WORK_DIR] [-t THREAD]
                           [-d IDENTITY] [-v]
                           [{max,supermax,correct}] input-pangenome-fasta
                           input-pangenome-annotated-meta input-files
                           [input-files ...]

positional arguments:
  {max,supermax,correct}
                        Choose prediction mode (max, supermax, correct),
                        default max. supermax is max mode, but output top 50
                        labs
  input-pangenome-fasta
                        input pan-genome fasta file
  input-pangenome-annotated-meta
                        Lab ownership metadata file
  input-files           a list of input fasta file names. If there is one file
                        and it ends with a non-fasta suffix it is assumed that
                        this file contains a list of input files separated by
                        a newline

optional arguments:
  -h, --help            show this help message and exit
  -o OUTPUT, --output OUTPUT
                        output lab-of-origin prediction
  -s, --skip            Use nucmer results already present in work-dir instead
                        of rerunning
  -w WORK_DIR, --work-dir WORK_DIR
                        output lab-of-origin prediction
  -t THREAD, --thread THREAD
                        Number of threads, default 20
  -d IDENTITY, --identity IDENTITY
                        Minimum alignment identity [0,100], default 0
  -v, --verbose         Print verbose output

```
### b. Reproduction Instructions

We use default settings in the publication. 

## 4. Demo

### a. Instructions

**1. Pan-genome Construction**


The following command will run `plaster` on each file listed in `Demo/exp_input.txt` and output two files:
`example/example_pangenome.fasta` and `example/example_pangenome.tsv`

```
plaster Demo/exp_input.txt -o Demo/example_pangenome -r
```

Alternatively, if you wish to run plaster on all files in some directory, you can pass in a list of files:
```
plaster Demo/example_train*.fasta -o Demo/example_pangenome -r
```

**2. Pan-genome Annotation**

```
./plasmidhawk annotate Demo/example_pangenome.tsv Demo/exp_lab_plasmid.txt
```

**3. PlasmidHawk Prediction (CORRECT mode)**
```
./plasmidhawk predict correct Demo/example_pangenome.fasta Demo/example_pangenome_lab.tsv Demo/exp_pred*.fasta -o Demo/example_correct_results.txt
```
### b. Expected Output

Expected Output files can be found in Demo/Expected_output

### c. Run Time

The Demo should take less than 5 minutes to finish the whole process. 


## Description

### Pipeline

![](image/plasmidhawk_pipeline.png)

### Paper

**PlasmidHawk approach:**

plasmidhawk: plasmidhawk software

plasmidhawk_pvalue: plasmidhawk software with p-value calculation

experiment/plasmidhawk_prediction_metric.py: benchmarking plasmidhawk MAX mode prediction results 
(input file: set?_supermax_results)
experiment/plasmidhawk_prediction_metric_correct.py: benchmarking plasmidhawk CORRECT mode prediction results 
(input file: set?_correct_results)

**CNN approach:**

experiment/ML_data_preprocess.py: pre-process data

experiment/CNN_trainining.py: training CNN

experiment/CNN_test.py: testing CNN

**Paper Figure**

experiment/figures.py : script used to generate figures in the paper
Supplementary: all figures used in the paper

**Paper Results**

results/benchmark_results: 
1) CNN_prediction_?.txt: CNN prediction results 
2) set?_correct_pvalue_results_metrics: PlasmidHawk CORRECT mode prediction results metrics
3) set?_supermax_results_metrics: PlasmidHawk MAX mode prediction results metrics
4) set?_correct_pvalue_results: PlasmidHawk CORRECT mode prediction results
5) set?_supermax_results: PlasmidHawk MAX mode prediction results 
6) train?.txt: plasmids in the training set
7) test?.txt: plasmids in the testing set

results/negative_control: 
1) *query.delta.mcoords: plasmid 116938 or 105687 alignment to the set2 pan-genome sequence
2) true_neg_correct_prediction.txt: PlasmidHawk CORRECT mode prediction for 116938 or 105687
3) true_neg_correct_prediction_results_metrics.txt: PlasmidHawk CORRECT mode prediction results metrics for 116938 or 105687

results/pCI_YFP: 
1) *query.delta.mcoords: pCI_YFP alignment to the complete pan-genome sequence
2) pCI_YFP_max_prediction: PlasmidHawk MAX mode prediction 
3) pCI_YFP_supermax_prediction: PlasmidHawk MAX mode prediction (top 50 labs)
4) SEP19_pCI_YFP_correct_prediction: PlasmidHawk CORRECT mode prediction 

Other files in results folder:
1) lab_host_type.txt: lab vector host types
2) col_ssupport_tree_name_inst.newick: lab-relatedness tree
3) lab_jaccard_distance.txt: lab jaccard distances
4) neighbot_jd_895lab_score.txt: 
lab name ; averaged lab jaccard distance; averaged lab score
5) within_lab_research_diversity.txt: within-lab research diversity score
6) normalized_within_lab_research_diversity.txt: normalized within-lab research diversity score

**Example**

Demo/ : Naive example files are provided to test plasmidhawk program

Demo/exp_input.txt: a list of training sequences file names, which are separted by tab ; plaster.py input file

Demo/exp_lab_plasmid.txt: plasmids and their depositing labs metadata; plasmidhawk_annotation.py input file

Demo/exp_prerdiction_input.txt: a list of testing sequences file names, which are separted by tab; plasmidhawk_prediction.py input file 

Demo/exp_truth.txt: testing plasmids and their depositing labs; plasmidhawk_prediction_[max,supermax,correct]_check.py input file 

Demo/exp_pred*.fasta: testing sequence fasta file

Demo/exp_train*.fasta: training sequence fasta file

Demo/Expected_output: expected output files for the naive example
