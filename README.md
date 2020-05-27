# **PlasmidHawk**

sequence alignment-based lab-of-origin prediction software

## Dependencies
**Dependencies:** In order to run PlasmidHawk, you will need [Python 3.x](https://www.python.org/download/releases/3.0/), GCC compiler (g++ version >= 4.7), 
and other essential tools for compilation (Install `build-essentials` on Debian or Ubuntu derivatives). 
You also need to satisfy the requirements to compile the [mummer-4.0.0beta2](https://github.com/mummer4/mummer/releases).

## **Installation**

``
sudo sh setup.sh
``

## **Usage**

### **Step1** Pan-genome construction
``
python plaster.py [Flags]
``
```
usage: plaster.py [-h] [-i INPUT_FILE_NAME] [-o OUTPUT_FILE_NAME]
                        [-t THREAD] [-l LENGTH]

optional arguments:
  -h, --help            show this help message and exit
  -i INPUT_FILE_NAME, --input_file_name INPUT_FILE_NAME
                        a list of tab-separated input fasta file name
  -o OUTPUT_FILE_NAME, --output_file_name OUTPUT_FILE_NAME
                        output pan-genome fasta file name
  -t THREAD, --thread THREAD
                        Number of threads
  -l LENGTH, --length LENGTH
                        Minimum length of sequence attached to the pan-genome
```

**Example:**

``
python plaster.py -i exp_input.txt -o exp_pangenome
``


### **Step2** Pan-genome annotation
``
python plasmidhawk_annotation.py [Flags]
``


```
usage: plasmidhawk_annotation.py [-h] [-i INPUT_FILE_NAME]
                                 [-r INPUT_PAN_GENOME] [-m INPUT_METADATA]
                                 [-o OUTPUT_FILE_NAME] [-t THREAD]
                                 [-d IDENTITY]

optional arguments:
  -h, --help            show this help message and exit
  -i INPUT_FILE_NAME, --input_file_name INPUT_FILE_NAME
                        List of comma-separated input query sequence fasta
                        file
  -r INPUT_PAN_GENOME, --input_pan_genome INPUT_PAN_GENOME
                        input pan-genome fasta file
  -m INPUT_METADATA, --input_metadata INPUT_METADATA
                        input lab-plasmid metadata
  -o OUTPUT_FILE_NAME, --output_file_name OUTPUT_FILE_NAME
                        output pan-genome lab-of-origin annotation
  -t THREAD, --thread THREAD
                        Number of threads
  -d IDENTITY, --identity IDENTITY
                        Minimum alignment identity [0,100], default 0
```

**Example:**

``
python plasmidhawk_annotation.py -i exp_input.txt -r exp_pangenome.fasta -m exp_lab_plasmid.txt -o exp_annotation
``

### **Step3** Lab-of-origin Prediction
``
python plasmidhawk_prediction.py [Flags]
``
```
usage: plasmidhawk_prediction.py [-h] [-i INPUT_FILE_NAME]
                                 [-r INPUT_PAN_GENOME] [-m INPUT_ANNOTATION]
                                 [-o OUTPUT_FILE_NAME] [-t THREAD]
                                 [-d IDENTITY]
                                 [{max,supermax,correct}]

positional arguments:
  {max,supermax,correct}
                        Choose prediction mode (max, supermax, correct),
                        default max. supermax is max mode, but output top 50
                        labs

optional arguments:
  -h, --help            show this help message and exit
  -i INPUT_FILE_NAME, --input_file_name INPUT_FILE_NAME
                        list of comma-separated input query sequence fasta
                        file
  -r INPUT_PAN_GENOME, --input_pan_genome INPUT_PAN_GENOME
                        input pan-genome fasta file
  -m INPUT_ANNOTATION, --input_annotation INPUT_ANNOTATION
                        input pan-genome lab annotation
  -o OUTPUT_FILE_NAME, --output_file_name OUTPUT_FILE_NAME
                        output lab-of-origin prediction
  -t THREAD, --thread THREAD
                        Number of threads, default 20
  -d IDENTITY, --identity IDENTITY
                        Minimum alignment identity [0,100], default 0

```

**Example:**

``
python plasmidhawk_prediction.py correct -i exp_prediction_input.txt -r exp_pangenome.fasta -m exp_annotation -o exp_prediction
``

### **Option** Lab-of-origin Prediction Check
``
python plasmidhawk_prediction_[max,supermax,correct]_check.py [Flags]
``

```
uusage: plasmidhawk_prediction_supermax_check.py [-h]
                                                [-i INPUT_PREDICTION_FILE]
                                                [-r INPUT_GROUND_TRUTH]
                                                [-o OUTPUT_FILE_NAME]

optional arguments:
  -h, --help            show this help message and exit
  -i INPUT_PREDICTION_FILE, --input_prediction_file INPUT_PREDICTION_FILE
                        input lab-of-origin prediction results file
  -r INPUT_GROUND_TRUTH, --input_ground_truth INPUT_GROUND_TRUTH
                        input lab-of-origin metadata
  -o OUTPUT_FILE_NAME, --output_file_name OUTPUT_FILE_NAME
                        output lab-of-origin prediction recall rate
```

**Example:**

``
python plasmidhawk_annotation.py -i exp_prediction -r exp_truth.txt -o exp_recall
``

### **Note** 
For now, to accelerate the annotation and prediction steps, you can use experiment/plasmidhawk_alignment.py script to parallelize the alignment procedure. 
To do that, you need to first comment out the dnadiff() step in plasmidhawk_annotation.py and plasmidhawk_prediction.py scripts.
You then can run experiment/plasmidhawk_alignment.py 

## **Description**

**Pipeline**

![](image/plasmidhawk_pipeline.png)

## **Paper**

**PlasmidHawk approach:**

plaster.py: build pan-genome using Plaster

plasmidhawk_annotation.py: annotate pan-genomes with lab information

plasmidhawk_prediction.py: PlasmidHawk prediction (MAX, SUPERMAX, CORRECT)

experiment/plasmidhawk_prediction_[max,supermax,correct]_check.py: 

check PlasmidHawk prediction accruacy [MAX,SUPERMAX,CORRECT]

experiment/plasmidhawk_alignment.py: align plasmids to the pan-genome in parallel

experiment/plasmidhawk_experiment.py: command lines used to run all the scripts above.  

**CNN approach:**

experiment/ML_data_preprocess.py: pre-process data

experiment/CNN_trainining.py: training CNN

experiment/CNN_test.py: testing CNN

**Paper Figure**

experiment/plot.py : generate linear regression, PCA plots etc. in the paper 

experiment/create_nbj_file.py : create jaccard distance matrix to build neighbor joining tree 

**Example**

example/ : Naive example files are provided to test plasmidhawk program

example/exp_input.txt: a list of training sequences file names, which are separted by tab ; plaster.py input file

example/exp_lab_plasmid.txt: plasmids and their depositing labs metadata; plasmidhawk_annotation.py input file

example/exp_prerdiction_input.txt: a list of testing sequences file names, which are separted by tab; plasmidhawk_prediction.py input file 

example/exp_truth.txt: testing plasmids and their depositing labs; plasmidhawk_prediction_[max,supermax,correct]_check.py input file 

example/exp_pred*.fasta: testing sequence fasta file

example/exp_train*.fasta: training sequence fasta file
