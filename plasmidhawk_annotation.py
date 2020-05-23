import os
import argparse
from Bio import SeqIO

class pan_genome_annotation():
    def __init__(self, list_filename, ref, lab_list, align_identity, thread, output_file):
        self.ref = ref
        self.identity = align_identity
        self.thread = thread
        self.metadata = lab_list
        self.output_name = output_file
        file1 = open(list_filename)
        for line in file1:
            train_list = line.split("\t")
        train_list = list(filter(None, train_list))
        self.train = train_list
    # STEP1 align query sequence to final pan-genome     
    def dnadiff(self):
        for filename in self.train:
            if os.path.isfile(filename):
                print(filename)
                os.system("./mummer-4.0.0beta2/nucmer -t %s --maxmatch %s %s -p %s.align" \
                          %(self.thread, self.ref, filename, filename))
                deltaname = "%s.align.delta"%filename
                os.system("./mummer-4.0.0beta2/delta-filter -i %i %s > %s.delta-filter" \
                          %(self.identity, deltaname, deltaname))
                deltafilter = "%s.delta-filter"%deltaname
                os.system("./mummer-4.0.0beta2/dnadiff -d %s -p %s" \
                          %(deltafilter, deltaname))
    #STEP2 get pan-genome fragment positions
    def pan_genome_frag_position(self):
        record = SeqIO.read("%s"%self.ref, "fasta")
        pan_genome = str(record.seq).upper()
        pos_list = []
        start = 0
        end = 0
        while end < len(pan_genome):
            if (end + 11 < len(pan_genome)) and (pan_genome[end+1:end+11] == "NNNNNNNNNN"):
                n_pos = end + 10
                while (n_pos + 1 < len(pan_genome)) and (pan_genome[n_pos + 1] == "N"):
                    n_pos += 1
                pos_list.append((start, end))
                start = n_pos + 1
                end = start
            else:
                end += 1
        if pan_genome[-1] != "N":
            pos_list.append((start, end-1))
        pos_list.sort()
        return pos_list
    #STEP3 query sequences' pan-genome fragments 
    #{(file_name,plasmid_id):[align_frag1,align_frag2,...]}
    def get_align_frag(self, pan_genome_pos_list):
        name_dict = {"pAAV-minCMV-mCherry":"27970", "pCMV5B-TGFbeta":"11763", \
        "pMJ922":"78312", "pSYC-181":"31566", "pMJ923":"78313", "pRSF-KpDcr1":"32022"}
        align_frag_dict = {}
        for filename in self.train:
            deltaname = "%s.align.delta"%filename
            #3.a get query sequence alignment positions at pan-genome
            if os.path.isfile("%s.1coords"%deltaname):
                align_pos = []
                file2 = open("%s.1coords"%deltaname)
                print("%s.1coords"%deltaname)
                for line in file2:
                    entry = line.split()
                    if float(entry[10]) > 0.5:
                        # make sure start position is smaller than end position
                        if int(entry[0]) < int(entry[1]):
                            new_pos = (int(entry[0]), int(entry[1]))
                        else:
                            new_pos = (int(entry[1]), int(entry[0]))
                        align_pos.append(new_pos)
                    idname = entry[-1]
                if idname in name_dict.keys():
                    idname = name_dict[idname]
                #3.b get overlapping fragments in the pan-genome, which align to the query sequence
                frag_pos = set()
                for idx1 in range(len(align_pos)):
                    for idx2 in range(len(pan_genome_pos_list)):
                        # aligned plasmids start pos < pan-genome fragment end position &
                        # aligned plasmids end pos > pan-genome fragment start position
                        if (align_pos[idx1][1] >= pan_genome_pos_list[idx2][0]) and (align_pos[idx1][0] <= pan_genome_pos_list[idx2][1]):
                            frag_pos.add(pan_genome_pos_list[idx2])
                        else:
                            continue
                # sort the tuples based on the first element
                aligned_frag_pos = list(frag_pos)
                aligned_frag_pos.sort()
                #print(aligned_frag_pos)
                align_frag_dict[(filename, idname)] = aligned_frag_pos
        #print(align_frag_dict)
        return align_frag_dict
    #STEP4: pan-genome fragements' lab-of-origin  
    #{pan_genome_frag1: [plasmid1,plasmid2,...]}
    def get_lab_dict(self, align_frag_dict):
        frag_origin = {}
        for key, val in align_frag_dict.items():
            # plasmsid id
            id = key[1]
            if "_" in id:
                #customized id process plasmidID_user or plasmidID_addgene
                num = id.split("_")[0]
            else:
                num = id

            for frag in val:
                if frag in frag_origin.keys():
                    frag_origin[frag].add(num)
                else:
                    frag_origin[frag] = {num}
        return frag_origin
    #STEP5: read lab-plasmids metadata
    #format: lab_name: pl1 pl2 pl3 
    # frag_lab_dict frag: [(lab1,no. of pl),(lab2,no. of pl) ...]
    def read_authors(self, frag_origin):
        labdict = {}
        authors = open(self.metadata)
        for line in authors:
            entry = line.rstrip().split(":")
            lab = entry[0]
            pl_list = entry[1].split("\t")
            for pl in pl_list:
                if pl not in (" ", ""):
                    labdict[pl] = lab
        frag_lab_dict = {}
        for key, vals in frag_origin.items():
            lab_dict = {}
            for pl in vals:
                lab = labdict[pl]
                if lab in lab_dict.keys():
                    lab_dict[lab] += 1
                else:
                    lab_dict[lab] = 1            
            frag_lab_dict[key] = sorted(lab_dict.items(), key=lambda kv: kv[1], reverse=True)
        return frag_lab_dict
    #write annotation
    def write_annotation(self, frag_lab_dict):
        handle = open(self.output_name, "w")
        for key in sorted(frag_lab_dict.keys()):
            val = frag_lab_dict[key]
            handle.write(">"+str(key) + "\n")
            for lab_pl in val[:-1]:
                handle.write(str(lab_pl) + "; ")
            handle.write(str(val[-1]) + "; ")
            handle.write("\n")

#main function
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input_file_name", \
                        help="List of comma-separated input query sequence fasta file")
    parser.add_argument("-r", "--input_pan_genome", \
                        help="input pan-genome fasta file")
    parser.add_argument("-m", "--input_metadata", \
                        help="input lab-plasmid metadata")
    parser.add_argument("-o", "--output_file_name", default="pan_genome_annotation", \
                        help="output pan-genome lab-of-origin annotation")
    parser.add_argument("-t", "--thread", default=20, \
                        help="Number of threads")
    parser.add_argument("-d", "--identity", default=0, \
                        help="Minimum alignment identity [0,100], default 0")
    options = parser.parse_args()
    annotation = pan_genome_annotation(list_filename=options.input_file_name, \
                                       ref=options.input_pan_genome, lab_list=options.input_metadata, \
                                       align_identity=options.identity, thread=options.thread, \
                                       output_file=options.output_file_name)
    #Options: if you are using plasmidhawk_alignment.py, annotation.dnadiff() can be commented out                                  
    annotation.dnadiff()
    pan_genome_pos_list = annotation.pan_genome_frag_position()
    align_frag_dict = annotation.get_align_frag(pan_genome_pos_list)
    frag_origin = annotation.get_lab_dict(align_frag_dict)
    frag_lab_dict = annotation.read_authors(frag_origin)
    annotation.write_annotation(frag_lab_dict)

#run main function
main()


