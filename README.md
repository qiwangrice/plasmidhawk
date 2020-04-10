![](image/plasmidhawk_logo.png)

# **PlasmidHawk**

sequence alignment-based lab-of-origin prediction software

## Dependencies
**Dependencies:** In order to run PlasmidHawk, you will need [Python 3.x](https://www.python.org/download/releases/3.0/), GCC compiler (g++ version >= 4.7), 
and other essential tools for compilation (Install `build-essentials` on Debian or Ubuntu derivatives). You also need to satisfy the requirements to compile the [SWIG script bindings](swig/INSTALL.md).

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

### **Step3** Lab-of-origin Prediction
``
python plasmidhawk_prediction.py [Flags]
``
```
usage: plasmidhawk_prediction.py [-h] [-i INPUT_FILE_NAME]
                                 [-r INPUT_PAN_GENOME] [-m INPUT_ANNOTATION]
                                 [-o OUTPUT_FILE_NAME] [-t THREAD]
                                 [-d IDENTITY]
                                 [{max,correct}]

positional arguments:
  {max,correct}         Choose prediction mode (max, correct), default max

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

## **Description**

**Pipeline**

![](image/plasmidhawk_pipeline.png)

## **Paper**

pan_genome_construction_plsater.py: build pan-genome using Plaster

pan_genome_annotation.py: annotate pan-genome with lab information

pan_genome_alignment.py: align plasmid to synthetic plasmid pan-genome

prediction_MAX.py: PlasmidHawk MAX mode

prediction_SCORE.py: PlasmidHawk Score mode

**CNN approach:**


ML_data_preprocess.py: pre-process data

CNN_trainining.py: training CNN

CNN_test.py: testing CNN


plot.py : generate PCA, hierarchical clustering plots in the paper 
