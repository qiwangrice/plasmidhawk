import os,sys,string,glob
from Bio import SeqIO
import time
#previous: temp file index
f1 = open("geq10_plasmid_file.text")
#f1 = open("plaster_train.text")
for line in f1:
    filelist = line.split("\t")

train_file = []
for i in filelist[:-1]:
    if i != "" or " ":
        train_file.append(int(i))

#print("train files",train_file)
train_file = sorted(train_file)
print("train files",train_file[:10])
init = train_file[0]
init_file = "adp_full_length_%s.fasta"%init
print(str(init_file))
os.system("scp %s temp_-1.fasta"%init_file)


previous = -1

#loop through all the input fasta file
for INDEX in range(init+1,51057):
   
    print(INDEX)
        
    #reference file
    ref = "temp_%i.fasta"%previous
    print("ref",ref)

    #check if it is in the 1 fold
    if INDEX in train_file:
        #run dnadiff against current reference sequence
        filename = "adp_full_length_%i.fasta"%INDEX
        if os.path.isfile(filename):
            #MUMmer 3
            #os.system("nucmer --maxmatch %s %s -p %s.nucmer"%(ref,filename,filename))
            #MUMmer 4
            #os.system("/scratch/software/mummer-4.0.0beta/nucmer -t 80 --maxmatch %s %s -p %s.nucmer"%(ref,filename,filename))
            #deltaname = "adp_full_length_%i.fasta.nucmer.delta"%INDEX
            #os.system("delta-filter -i 99 %s > %s.delta-filter"%(deltaname,deltaname))
            #deltafilter = "adp_full_length_%i.fasta.nucmer.delta.delta-filter"%INDEX
            #os.system("/scratch/software/mummer-4.0.0beta/dnadiff -d %s -p %s"%(deltafilter,deltaname))
            
            
            os.system("/scratch/software/mummer-4.0.0beta/nucmer -t 80 --maxmatch %s %s -p %s.nucmer"%(ref,filename,filename))
            deltaname = "adp_full_length_%i.fasta.nucmer.delta"%INDEX
            os.system("/scratch/software/mummer-4.0.0beta/dnadiff -d %s -p %s"%(deltaname,deltaname))
    
            #check if the fasta file is unalinged 
            if os.path.isfile("adp_full_length_%i.fasta.nucmer.delta.report"%INDEX):
            
                # extract alignment percentage 
                with open("adp_full_length_%i.fasta.nucmer.delta.report"%INDEX) as f1:
                    i = 0
                    for line in f1:
                        if i == 11:
                            print(str(line))
                            entry = line.split()
                            alig = entry[2]
                            temp = alig.split('(')
                            percentage = temp[1][:-2]
                            print("percentage",str(percentage))
                            break
                        else:
                            i +=1
                    
                #
                #begining writing 
                with open("temp_%i.fasta"%INDEX,"w") as handle:
                
                    # copy previous sequence to the new file
                    with open("temp_%i.fasta"%previous) as f2:
                        for line in f2:
                            handle.write(line)
                
                #add delimiter sequence
                    handle.write("NNNNNNNNNN")
                
                
            
                #unaligned sequence
                #add whole partial sequence onto the reference sequence
                    if percentage == "0.00":
                
                        print("attach the whole sequence")
                
                        #extract the whole sequence from file 
                        string = ""
                        with open(filename) as f1:
                            next(f1)
                            for line in f1:
                                string = string + line[:-1]
                    
                        #print("string",string)

                        start = 0
                        for N in range(sys.maxsize**10):

                            if start == 0:
                                end = start +70
                            else:
                                end = start + 80

                            if start in range(0,len(string)):
                        
                                if end in range(0,len(string)):
                                    entry = string[start:end]
                                    #print(entry)
                                    handle.write(entry + "\n")
                                    start = end
                                else:
                                    entry = string[start:]
                                    #print(entry)
                                    handle.write(entry + "\n")
                                    break
                            else:
                                break
    
                    else:
        
                        # add part of sequence to the panref sequence 
                        if os.path.isfile("adp_full_length_%i.fasta.nucmer.delta.qdiff"%INDEX):
                    
                            print("attach the broken sequence")
               
                            #write down attached fragments
                            record_dict = SeqIO.to_dict(SeqIO.parse(filename, "fasta"))
                            with open("adp_full_length_%i.fasta.nucmer.delta.qdiff"%INDEX) as f2:

                                for line in f2:
                                
                                    item = line.split('\t')
                                    id_number = str(item[0])
                                    strtype = str(item[1])
                                    start = int(item[2])
                                    end = int(item[3])
                                    length = end - start
                                
                                    # only attach "BRK" and "GAP" fragments

                                    if strtype == "BRK" or strtype == 'GAP':
                                    
                                        # only attach fragments w/ length longer than 50bp
                                        if length > 50:
                                            sequence = str(record_dict[id_number].seq)
                                            output_sequence = sequence[start:end+1]
                                            #print(str(output_sequence))
                                            handle.write(output_sequence +"NNNNNNNNNN")
                
                previous = INDEX
    else:
        print("%i not included in the pan-genome"%INDEX)
