import os 
name = "_geq10"
def read_file (filename):
    """
    Input: a .fasta file containing a pan-genome sequence 
    Output: a string representation of the sequence
    """
    file = open(filename, "r")
    line = file.readline()
    sequence = ""
    while line:
        line = line.rstrip('\n')
        if '>' not in line:
            sequence += line 
        line = file.readline()
    file.close()
    return sequence

def get_frag_positions(pan_genome):
    """
    Input: the string representation of the pan-genome  
    Output: a list of tuples containing the start and end position of all fragments in order in the pan-genome 
    """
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

def get_align_position(plasmid_name):
    """
    Input: the name of the plasmid file (adp_full_length_x.fasta)
    Output: a list of tuples containing the start and end positions of the aligned parts
            a string of the plasmid's fasta ID: x_user
    """
    align_pos = []
    with open("%s.nucmer.delta.1coords"%(plasmid_name)) as f:
        for line in f:
            entry = line.split()
            if float(entry[10]) > 0.5:
                new_pos = (int(entry[0]),int(entry[1]))
                align_pos.append(new_pos)
            idname = entry[-1]
            
            # correct some ids in the wrong format        
            if idname == "pAAV-minCMV-mCherry":
                idname = "27970"
            if idname == "pCMV5B-TGFbeta":
                idname = "11763"
            if idname == "pMJ922":
                idname = "78312"
            if idname == "pSYC-181":
                idname = "31566"
            if idname == "pMJ923":
                idname = "78313"
            if idname == "pRSF-KpDcr1":
                idname = "32022"
      
    return align_pos, idname

def convert_to_fragments(aligned_pos,pan_list):
    """
    Input: a list of tuples containing the start and end position of parts in the pan-genome;
           a list of tuples containing the start and end position of all fragments in the pan-genome 
    Output: a list of tuples containing the start and end position of fragments in the pan-genome
    (arranged in order with respect to the start position)
    """
    # make sure all the start position is smaller than the end position
    new_pos_list = []
    for item in aligned_pos:
        if item[1] < item[0]:
            new_pos_list.append((item[1],item[0]))
        else:
            new_pos_list.append(item)
    
    frag_pos = set()
    for idx1 in range(len(new_pos_list)):
        for idx2 in range(len(pan_list)):
            # aligned plasmids start pos < pan-genome fragment end position &
            # aligned plasmids end pos > pan-genome fragment start position
            if (new_pos_list[idx1][1] >= pan_list[idx2][0]) and (new_pos_list[idx1][0] <= pan_list[idx2][1]):                
                frag_pos.add(pan_list[idx2])
            else:
                continue
    # sort the tuples based on the first element
    frag_pos = list(frag_pos) 
    frag_pos.sort()
    return frag_pos


def get_pos_dict(pan_list, plasmid_nums):
    """
    Input: a list of tuples containing the start and end position of all fragments in the pan-genome, the input plasmids' file numbers
    Output: a dictionary where keys are tuples containing file name and id of synthetic plasmids (filename, id) and values are lists
    that contain the start and end position of fragments in the pan-genome that align with the plasmids
    """
    align_frag_dict = {}
    for num in plasmid_nums:
        
        # input training plasmid file name

        plasmid_name = "adp_full_length_%i.fasta"%num
        
        if os.path.isfile(plasmid_name):
            """
            --------Get Aligned Plasmids Position---------
            """
            align_pos = []
            # input training plasmid alignment results
            with open("%s.nucmer.delta.1coords"%(plasmid_name)) as f:
                for line in f:
                    entry = line.split()
                    if float(entry[10]) > 0.5:
                        new_pos = (int(entry[0]),int(entry[1]))
                        align_pos.append(new_pos)
                    idname = entry[-1]

                    # correct some ids in the wrong format        
                    if idname == "pAAV-minCMV-mCherry":
                        idname = "27970"
                    if idname == "pCMV5B-TGFbeta":
                        idname = "11763"
                    if idname == "pMJ922":
                        idname = "78312"
                    if idname == "pSYC-181":
                        idname = "31566"
                    if idname == "pMJ923":
                        idname = "78313"
                    if idname == "pRSF-KpDcr1":
                        idname = "32022"
            
            aligned_frags = convert_to_fragments(align_pos,pan_list)
            align_frag_dict[(str(plasmid_name),str(idname))] = aligned_frags

    return align_frag_dict


def get_lab_dict(pos_dict):
    """
    Input: a dictionary where keys are tuples containing file name and id of synthetic plasmids (filename, id) and values are lists
    that contain the start and end position of fragments in the pan-genome that align with the plasmids
    Output: a dictionary where keys are tuples containing the position of a fragment in the pan-genome and values are their lab-of-origin
    """
    frag_origin = {}

    for key, val in pos_dict.items():
        # plasmsid id
        id = key[1]
        num = id.split("_")[0]

        for frag in val:
            if frag in frag_origin.keys():
                frag_origin[frag].add(num)
            else:
                frag_origin[frag] = {num}
    return frag_origin

def read_authors(filename):
    """
    Input: the filename of the author information .text file
    Output: a dictionary where keys are plasmids ids and
    values are their corresponding lab-of-origins
    """
    labdict = {}
    with open(filename, "r") as f:
        for line in f:
            entry = line.split(":")
            lab = entry[0]
            pl_list = entry[1].replace("\n","").split("\t")
            for pl in pl_list:
                if pl != " " and pl != "":
                    labdict[pl] = lab
    f.close()
    return labdict

def frag_to_author (labdict, frag_origin):
    """
    Input: the dictionary that maps plasmids ids to their
    lab-of-origins and a dictionary that maps fragments to their
    annotated plasmids ids
    
    Output: (frag start pos, frag end pos) : [lab1,lab2,lab3]
    """
    frag_lab_dict = {}
    for key, vals in frag_origin.items():
        lab = set([])
        for pl in vals:
            lab.add(labdict[pl])
        frag_lab_dict[key] = list(lab)

    return frag_lab_dict

def write_annotation(frag_lab_dict, filename):
      with open(filename,"w") as handle:
        for key in sorted(frag_lab_dict.keys()):
            val = sorted(frag_lab_dict[key])
            handle.write(">"+str(key) + "\n")
            for idx in range(len(val)):
                if idx == len(val) - 1:
                    handle.write(val[idx])
                else:
                    handle.write(val[idx] + "; ")
            handle.write("\n")

def generate_annotation(plasmid_lst):
    """
    Input: a list of plasmids' file numbers, annotation file name
    The function writes a file containing the annotation
    """
    #pan_genome_seq = read_file("adp_full_pangenome_train%s.fasta"%name)
    pan_genome_seq = read_file("adp_full_pangenome_geq10.fasta")
    authors = read_authors("lab_plasmids_geq10.text")
    print ("Step 1: all files read")

    pan_list = get_frag_positions(pan_genome_seq)
    print ("Step 2: pan-genome fragments read")

    plasmid_frag_dict = get_pos_dict(pan_list, plasmid_lst)
    print ("Step 3: plasmids paired with fragments")

    frag_id_dict = get_lab_dict(plasmid_frag_dict)
    print ("Step 4: fragments annotated with plasmids' ids")

    frag_lab_dict = frag_to_author(authors, frag_id_dict)
    print ("Step 5: fragments annotated with labs information")
    
    with open("lab_annotation_train%s.txt"%name,"w") as handle:
        for key in sorted(frag_lab_dict.keys()):
            val = sorted(frag_lab_dict[key])
            handle.write(">"+str(key) + "\n")
            for idx in range(len(val)):
                if idx == len(val) - 1:
                    handle.write(val[idx])
                else:
                    handle.write(val[idx] + "; ")
            handle.write("\n")
    
    print ("Step 6: annotation file (lab) written")

    with open("pl_annotation_train%s.txt"%name,"w") as handle2:
        for key in sorted(frag_id_dict.keys()):
            val = sorted(frag_id_dict[key])
            handle2.write(">"+str(key) + "\n")
            for idx in range(len(val)):
                if idx == len(val) - 1:
                    handle2.write(val[idx])
                else:
                    handle2.write(val[idx] + "; ")
            handle2.write("\n")
    print ("Step 7: annotation file (plasmid) written")

"""
------------------ RUN THE PROGRAM ----------------------------
"""
# Select training plasmids from all the Addgene plasmids
#f1 = open("plaster_train.text")
f1 = open("geq10_plasmid_file.text")

for line in f1:
    pl_train = line.split("\t")

plasmid_list = []

# loop through all thd Addgene plasmids files and select the training plasmids
#files for annotations
for i in range(0,51046):
    if str(i) in pl_train:
        plasmid_list.append(i)
print("total no. trained pl included",len(plasmid_list))
generate_annotation(plasmid_list)
