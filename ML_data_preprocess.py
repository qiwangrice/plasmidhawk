import numpy as np
import json
import random
import re
import string
import itertools
from sklearn.svm import LinearSVC
from sklearn.feature_selection import SelectFromModel
import time
import pickle
from pubmed_lookup import PubMedLookup, Publication
from Bio import SeqIO


#
def convert_seq_to_atgcn(seq):
    for ch in seq:
        if ch not in ['A','T','G','C','a','t','g','c','N']:
            #print(str(ch))
            seq=seq.replace(ch,"N")
    return seq.upper()

#STEP1: convert sequence characters to "A","T","G","C","N"
f1 = open("public_user_full_plasmid.fasta")
handle = open("public_user_full_plasmid_converted.fasta","w")

for line in f1:
    if ">" in line:
        handle.write(line)
    else:
        seq = convert_seq_to_atgcn(line[:-1])
        handle.write(seq+"\n")
        

# STEP2: pad DNA sequence to 8000bp 
maxlen = 8000
records = list(SeqIO.parse("public_user_full_plasmid_converted.fasta","fasta"))
handle = open("public_user_full_plasmid_geq10_8000len.fasta","w")
for record in records:
    idname = record.id.split("_")[0]
    if idname in plid_geq10:
        handle.write(">"+str(record.id)+"\n")
        if len(record.seq) > 8000:

            handle.write(str(record.seq[:8000])+"\n")
        else:
            handle.write(str(record.seq)+ "N" * (maxlen - len(record.seq))+"\n")

# STEP3a: convert sequences to  3D matrix
def convert_onehot2D(list_of_seqs):
    # list_of_onehot2D_seqs dimension: number of sequences, 4, length of the sequence (8000)
    list_of_onehot2D_seqs = np.zeros((len(list_of_seqs),4,len(list_of_seqs[0])))
    nt_dict = {'A':[1,0,0,0],'T':[0,1,0,0],'G':[0,0,1,0],'C':[0,0,0,1], 'N':[0,0,0,0]}
    count = 0
    for seq in list_of_seqs:
        if len(seq) > 1:
            for letter in range(len(seq)):
                for i in range(4):
                    list_of_onehot2D_seqs[count][i][letter] = (nt_dict[seq[letter]])[i]
        count += 1
    return list_of_onehot2D_seqs

# STEP3b: convert pi to 2D matrix
def convert_pi_labels_onehot(pi_labels):
    sorted_pis = sorted(pi_labels)
    # a list of labs (name)
    set_pis = list(sorted_pis for sorted_pis,_ in itertools.groupby(sorted_pis))
    # a vectors * no. of labs
    labels_onehot = np.zeros((len(pi_labels),len(set_pis)))
    for i in range(len(pi_labels)):
        labels_onehot[i][set_pis.index(pi_labels[i])] = 1
    return [set_pis, labels_onehot]

#STEP3c: connect forward/reverse sequence
def append_rc(seqs,filter_length):
    rc_dict = {'A':'T','T':'A','G':'C','C':'G','N':'N'}
    complement_seq = ''
    for j in seqs:
        if j in ['A','T','G','C','N']:
            complement_seq += rc_dict[j]
        else:
            print(seqs)
    full_seqs = seqs + 'N'*filter_length + complement_seq #[::-1] reverses string 
    return full_seqs
    
#STEP3d: Split data set into training, testing and validation

f1 = open("lab_plasmids_geq10.text")
pi_labels = []
validation = {}
test = {}
train = {}

for line in f1:
    lab = line.split(":")[0]
    pi_labels.append(lab)
    entry = line.split("\t")[1:-1]
    val = random.sample(entry, 3)
    validation[lab] = val
    
    for item in val:
        entry.remove(item)
    
    testval = random.sample(entry, 3)
    test[lab] = testval

    
    for item in testval:
        entry.remove(item)
    
    train[lab] = entry


# Execute STEP3: convert lab pi into matrix 

records = list(SeqIO.parse("public_user_full_plasmid_geq10_8000len.fasta","fasta"))
# plseq: {sequence_id : sequence values}
plseq = {}
for record in records:
    idpl = record.id.split("_")[0]
    plseq[idpl] = append_rc(str(record.seq),48)
print(len(plseq))

[sorted_pi_names, pi_labels_onehot] = convert_pi_labels_onehot(pi_labels)

# save matrix
pickle.dump(sorted_pi_names, open("sorted_pi_names.out", "wb"))


#STEP4a: convert training sequences into matrix
# no of total training plasmids
num_training_rows = len(plseq) - 3* len(pi_labels) - 3* len(pi_labels)
print("total number of training plasmids",num_training_rows)
train_pi_labels = [''] * num_training_rows
train_pi_labels_onehot = np.zeros((num_training_rows,len(pi_labels_onehot[0])))
train_dna_seqs = [''] * num_training_rows
#train: {lab: pl1,pl2,pl3}
train_row = 0 
for k,v in train.items():
    seqlist = []
    for value in v:
        seq = plseq[value]   
        train_pi_labels[train_row] = k
        train_pi_labels_onehot[train_row] = pi_labels_onehot[pi_labels.index(k)]
        train_dna_seqs[train_row] = seq
        train_row +=1


# save training-data in chunks to fit into GPU memory
num_training_plasmids = len(train_dna_seqs)
num_chunks = 6
chunk_size = int(num_training_plasmids/num_chunks)
for z in range(num_chunks):
    np.save("data"+str(z),np.transpose(convert_onehot2D(train_dna_seqs[z*chunk_size:(z+1)*chunk_size]), axes=(0,2,1)))
    np.save("labels"+str(z),train_pi_labels_onehot[z*chunk_size:(z+1)*chunk_size])



#STEP4b: convert validation sequences into matrix
num_val_rows = 3* len(pi_labels) 
print("total number of validation plasmids",num_val_rows)
val_pi_labels = [''] * num_val_rows 
val_pi_labels_onehot = np.zeros((num_val_rows,len(pi_labels_onehot[0])))
val_dna_seqs = [''] * num_val_rows
#validation  => lab: pl1,pl2,pl3
val_row = 0 
for k,v in validation.items():
    seqlist = []
    for value in v:
        seq = plseq[value]   
        val_pi_labels[val_row] = k
        train_pi_labels_onehot[val_row] = pi_labels_onehot[pi_labels.index(k)]
        val_dna_seqs[val_row] = seq
        val_row +=1

pickle.dump(val_pi_labels, open("val_pi_labels.out", "wb"))
np.save('val_pi_labels_onehot.out', val_pi_labels_onehot)
pickle.dump(val_dna_seqs, open("val_dna_seqs.out", "wb"))

#STEP4c: convert testing sequences into matrix
num_test_rows = 3* len(pi_labels) 
print("total number of test plasmids",num_test_rows)
test_pi_labels = [''] * num_test_rows 
test_pi_labels_onehot = np.zeros((num_test_rows,len(pi_labels_onehot[0])))
test_dna_seqs = [''] * num_test_rows
test_row = 0 
for k,v in test.items():
    seqlist = []
    for value in v:
        seq = plseq[value]   
        test_pi_labels[test_row] = k
        test_pi_labels_onehot[test_row] = pi_labels_onehot[pi_labels.index(k)]
        test_dna_seqs[test_row] = seq
        test_row +=1

pickle.dump(test_pi_labels, open("test_pi_labels.out", "wb"))
np.save('test_pi_labels_onehot.out', test_pi_labels_onehot)
pickle.dump(test_dna_seqs, open("test_dna_seqs.out", "wb"))


#STEP5: weight for each lab (based on number of plasmids in the lab)
cl_weight = {}
# no. of pi in train dataset (896)
for i in range(train_pi_labels_onehot.shape[1]):
    cl_weight[i] = 0
# no. of plasmids in train dataset 
for x in range(train_pi_labels_onehot.shape[0]):
    # total no. of plasmids one lab have in training data set
    cl_weight[np.argmax(train_pi_labels_onehot[x,:])] += 1
    # total no. of plasmid
    # sumval = train_pi_labels_onehot.shape[0]
    sumval = sum(cl_weight.values())
for y in cl_weight.keys():
    # cl_weight: no. of labs * no of pl in the lab/ total no. of pl in training data set
    cl_weight[y] = len(cl_weight)*float(cl_weight[y])/float(sumval)

pickle.dump(cl_weight, open("class_weight.out", "wb"))


