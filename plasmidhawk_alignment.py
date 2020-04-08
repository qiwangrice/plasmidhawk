import os,sys,string,glob
from Bio import SeqIO
from multiprocessing import Pool
import argparse 

list_filename = "plasmidhawk_test_1"
ref = "plasmidhawk_pangenome_train_1.fasta"

def dnadiff(filename):

    if os.path.isfile(filename):
        print(filename)
        os.system("./mummer-4.0.0beta2/nucmer -t 80 --maxmatch %s %s -p %s.align"%(ref,filename,filename))
        deltaname = "%s.align.delta"%filename
        os.system("./mummer-4.0.0beta2/delta-filter -i 0 %s > %s.delta-filter"%(deltaname,deltaname))
        deltafilter = "%s.delta-filter"%deltaname
        print(deltafilter)
        os.system("./mummer-4.0.0beta2/dnadiff -d %s -p %s"%(deltafilter,deltaname))




pool = Pool(30)
f1 = open(list_filename)
for line in f1:
    train_list = line.split("\t")
train_list = list(filter(None, train_list))
print(train_list[:10])
pool.map(dnadiff,train_list)
