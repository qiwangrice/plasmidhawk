import os,sys,string,glob
from multiprocessing import Pool

def dnadiff(filename):
    #ref = "adp_full_partial_pan.fasta"
    #ref = "adg_reverse_panref.fasta"
    #ref = "adp_full_pan.fasta"
    #ref = "adp_full_pangenome_train.fasta"
    ref = "adp_full_pangenome_geq10.fasta" 
   # ref = "adp_full_pangenome_train_alig99_add20.fasta"

    #if os.path.isfile("%s.snps"%filename):
    if os.path.isfile("%s.nucmer.delta"%filename):
        return True
    else:
    #    os.system("/scratch/software/mummer-4.0.0beta/nucmer -t 80 --maxmatch %s %s -p %s.nucmer"%(ref,filename,filename))
     #   deltaname = "%s.nucmer.delta"%filename
      #  os.system("delta-filter -i 99 %s > %s.delta-filter"%(deltaname,deltaname))
       # deltafilter = "%s.nucmer.delta.delta-filter"%filename
        #os.system("/scratch/software/mummer-4.0.0beta/dnadiff -d %s -p %s"%(deltafilter,deltaname))
            
        os.system("/scratch/software/mummer-4.0.0beta/nucmer --maxmatch %s %s -p %s.nucmer"%(ref,filename,filename))
        os.system("/scratch/software/mummer-4.0.0beta/dnadiff -d %s.nucmer.delta -p %s.nucmer.delta"%(filename,filename))

pool = Pool(10)
#plasmids = glob.glob("*.fasta")
#ref = "addgene_full_15542.fasta"
list_filename = []
#for i in range(0,51046):
#f1 = open("plaster_train.text")
f1 = open("geq10_plasmid_file.text")
for line in f1:
    plasmid_list = line.split("\t")

for i in plasmid_list:

    filename = "adp_full_length_%s.fasta"%i
#    filename = "adp_full_length_%s.fasta.nucmer.delta"%i
    
    if os.path.isfile("%s.nucmer.delta"%filename):
    #if os.path.isfile("%s.1coords"%filename):
        continue
    else:
    #    filename = "adp_full_length_%i.fasta"%i
        if os.path.isfile("%s"%filename):
            print(str(filename))
            list_filename.append(filename)

pool.map(dnadiff,list_filename)
    


