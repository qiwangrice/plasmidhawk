import os,sys,string
from Bio import SeqIO
        
def plaster(train_file):

    # train_file: list of input synthetic plasmid sequence file names 
    # inital file (first sequence for synthetic plasmid pan-genome) 
    init_file = train_file[0]
    # temp.fasta: intermediate pan-genome sequence file
    os.system("scp %s temp_-1.fasta"%init_file)

    previous = -1

    #loop through all the input fasta file
    for file in train_file[1:]:
        
        #reference file: previous intermediate pan-genome file
        ref = "temp_%i.fasta"%previous

        #run dnadiff against current reference sequence
        # check the file is in the folder
        if os.path.isfile(file):

            ##MUMmer 4
            
            # OPTION1 default sequence identity     
            os.system("/scratch/software/mummer-4.0.0beta/nucmer -t 80 --maxmatch %s %s -p %s.nucmer"%(ref,file,file))
            deltaname = "%s.nucmer.delta"%file
            os.system("/scratch/software/mummer-4.0.0beta/dnadiff -d %s -p %s"%(deltaname,deltaname))
    
        
            ## OPTION2 sequence identity 99%
            ## only input sequence with 99% identity as pan-genome is considered as "common sequence"
        
            #os.system("/path/mummer-4.0.0beta/nucmer -t 80 --maxmatch %s %s -p %s.nucmer"%(ref,file,file))
            #deltaname = "%s.nucmer.delta"%file
            #os.system("delta-filter -i 99 %s > %s.delta-filter"%(deltaname,deltaname))
            #deltafilter = "%s.delta-filter"%deltaname
            #os.system("/path/mummer-4.0.0beta/dnadiff -d %s -p %s"%(deltafilter,deltaname))
            
            
            #check if the fasta file is unaligned 
            if os.path.isfile("%s.nucmer.delta.report"%file):
            
                # extract alignment percentage 
                f1 =  open("%s.nucmer.delta.report"%file)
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
                index = previous + 1
                handle = open("temp_%i.fasta"%index,"w")
                
                # copy previous sequence to the new file
                f2 = open("temp_%i.fasta"%previous)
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
                    seq_file = open(file)
                    next(seq_file)
                    for line in seq_file:
                        string = string + line[:-1]
                    
                    start = 0
                    for N in range(sys.maxsize**10):

                        if start == 0:
                            end = start +70
                        else:
                            end = start + 80

                        if start in range(0,len(string)):
                        
                            if end in range(0,len(string)):
                                entry = string[start:end]
                                handle.write(entry + "\n")
                                start = end
                            else:
                                entry = string[start:]
                                handle.write(entry + "\n")
                                break
                        else:
                            break
    
                else:
        
                    # add part of sequence to the panref sequence 
                    if os.path.isfile("%s.nucmer.delta.qdiff"%file):
                    
                        print("attach the broken sequence")
               
                        #write down attached fragments
                        record_dict = SeqIO.to_dict(SeqIO.parse(file, "fasta"))
                        qdiff_file =  open("%s.nucmer.delta.qdiff"%file)
                        for line in qdiff_file:
                                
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
                                    output_sequence = sequence[start-1:end]
                                    handle.write(output_sequence +"NNNNNNNNNN")
                
                previous = index
            
            else:
                print("%i is not included in the pan-genome"%file)
    
    # rename the final pan-genome file
    os.system("mv temp_%i.fasta final_pan_genome.fasta"%previous)
    # remove all the intermediate files
    os.system("rm temp*")