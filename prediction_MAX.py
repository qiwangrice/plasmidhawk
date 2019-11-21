import os 
name = "_alig95_loose"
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

def get_align_position(plasmid_name):
    """
    Input: the name of the plasmid file (adp_full_length_x.fasta)
    Output: a list of tuples containing the start and end positions of the aligned parts
            a string of the plasmid's fasta ID: x_user
    """
    align_pos = []
    with open("%s.nucmer.delta.1coords"%plasmid_name) as f:
        for line in f:
            entry = line.split()
            new_pos = (int(entry[0]),int(entry[1]))
            align_pos.append(new_pos)
            id = entry[-1]
    return align_pos, id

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
    Output: (filename, id) : ( pan-genome start aliged pos, pan-genome end aliged pos) 
    """
    align_frag_dict = {}
    for num in plasmid_nums:

        plasmid_name = "adp_full_length_%i.fasta"%num
        
        if os.path.isfile(plasmid_name):
            """
            --------Get Aligned Plasmids Position---------
            """
            align_pos = []
            with open("%s.nucmer.delta.1coords"%plasmid_name) as f:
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

def read_authors(filename):
    """
    Input: the filename of the author information .text file
    Output: plasmids ids : lab-of-origins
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


def read_annotation(filename):
    # (frag start,frag end): [lab1,lab2,lab3...]
    ann_dict = {}
    with open(filename, "r") as f:
        for line in f:
            if line [1] == "(":
                entry = line.split(", ")
                id = (int(entry[0][2:]), int(entry[1][:-2]))
                lst = []
            else:
                entry = line.split("; ")
                for idx in range(len(entry)):
                    item = entry[idx].replace("\n","")
                    if item != "":
                        lst.append(item)

                ann_dict[id] = lst

    return ann_dict


def get_author_list(authors_dict):
    authors = set([])
    for author in authors_dict.values():
        for a in author:
            authors.add(a)
    return list(authors)


def predict_lab(frag_pos, annotation_result):
    """
    Input: a list of tuples containing the start and end position of fragments in the pan-genome
    (arranged in order with respect to the start position)
    Output: A list of lab predictions
    """

    prediction = []
    lab_score = {}

    for frag in frag_pos:
        if frag in annotation_result.keys():
            #labs: list of labs that aligned to that fragments
            labs = annotation_result[frag]
            
            for lab in labs:
                if lab in lab_score.keys():
                    lab_score[lab].append(frag)
                else:
                    lab_score[lab] = [frag]
    
    if (lab_score == {}):
        return [], {},0
    
    # labs aligned to most no. of the fragments
    max_score = max(len(val) for val in lab_score.values())

    for lab, score in lab_score.items():
        if len(score) == max_score:
            prediction.append(lab)

    # optional change to the prediction: only make predictions
    # when the prediction list is short enough

    #if len(prediction) > 2:
     #   return [],{},0

    return prediction, lab_score, max_score

def make_prediction(prediction_list):
    pan = read_file("adp_full_pangenome_train_alig95.fasta")
    frags_pan_genome = get_frag_positions(pan)
    print("STEP1 get pan-genome fragments")
    annotation_result = read_annotation("lab_annotation_train%s.txt"%name)
    print("STEP2 get annotation results")
    authors_info = read_authors("lab_plasmids_geq10.text")
    author_list = get_author_list(annotation_result)

    count_predicted = 0
    result = {}
    correct = {}
    in_frag = 0
    in_lab_list = 0
    unpredicted_result = {}
    no_occurrence = {}
    no_oc = 0
    unpredicted = 0
    no_prediction_lst = []

    for num in prediction_list:
        
        plasmid_name = "adp_full_length_%s.fasta" %num
        if os.path.isfile(plasmid_name):
            #print(str(plasmid_name))
            """
            ---------------Get Aligned Pos-----------------------
            """
            
            aligned_pos = []
            with open("%s.nucmer.delta.1coords"%plasmid_name) as f:
                for line in f:
                    entry = line.split()
                    new_pos = (int(entry[0]),int(entry[1]))
                    aligned_pos.append(new_pos)
                    id = entry[-1]
                    id = id.split("_")[0]
        
            # correct some ids in the wrong format        
            if id == "pAAV-minCMV-mCherry":
                id = "27970"
            if id == "pCMV5B-TGFbeta":
                id = "11763"
            if id == "pMJ922":
                id = "78312"
            if id == "pSYC-181":
                id = "31566"
            if id == "pMJ923":
                id = "78313"
            if id == "pRSF-KpDcr1":
                id = "32022"
            
            """
            ---------------------------END--------------------------------
            """
            frag_pos = convert_to_fragments(aligned_pos, frags_pan_genome)
            #lab_predictions: list of labs that predicted as true lab
            #lab_score: max.no frag. aligned
            lab_predictions, lab_score, max_score = predict_lab(frag_pos, annotation_result)
        
            if lab_predictions == []:
                # print num
                no_prediction_lst.append(num)
                # could have multiple real lab origins
            
            real_lab = authors_info[id]
            #print(type(real_lab))
            result[plasmid_name] = (real_lab, id, lab_predictions)

            flag = False
            for lab in lab_predictions:
                if lab in real_lab:
#                    print(id,str(real_lab))
                    flag = True
            if flag:
                count_predicted += 1
                correct[plasmid_name] = (real_lab, id, lab_predictions)
            else:
                unpredicted += 1
                flag2 = False
        
                
                # Check lab in prediction list 
                
            
                if real_lab in author_list:
                    #print("lab in author list",lab)
                    flag2 = True
                
                if flag2:
                    in_lab_list += 1

                flag3 = False
                real_score = []
                
                if real_lab in lab_score.keys():
                    #print("lab in lab_score",lab)
                    flag3 = True
                    real_score.append(lab_score[lab])
        
                if flag3:
                    in_frag += 1
                    unpredicted_result[plasmid_name] = (real_lab, id, max_score, real_score)

                else:
                    #print("lab not in lab_score",real_lab)
                    no_oc += 1
                    no_occurrence[plasmid_name] = (real_lab, id)


    # remove the predict_num at the back of the file name if not doing cross validation
    with open("correct_plaster_test%s.text"%name, "w") as f:
        f.write(str(count_predicted) + "\n")
        for key, val in correct.items():
            f.write("Plasmid No. " + key + "; ID No. " + val[1] + "\n")
            f.write("Actual Lab: " + str(val[0]) + "\n")
            f.write("Predicted: ")
            for lab in val[2]:
                f.write(lab + "; ")
            f.write("\n \n")
        f.close()

    with open("unpredicted_plaster_test%s.text"%name, "w") as f:
        f.write("Unpredicted but whose lab is in fragments: " + str(in_frag) + "\n")
        f.write("Unpredicted but whose lab is in annotation: " + str(in_lab_list) + "\n")
        for key, val in unpredicted_result.items():
            f.write("Plasmid No. " + key + "; ID No. " + val[1] + "\n")
            f.write("Actual Lab: " + str(val[0]) + "\n")
            f.write("Actual Lab Ocurrence: " + str(len(val[3][0]))+ "\n")
            f.write("Maximum occurrence: " + str(val[2]) + "\n \n")
        f.close()

    with open("no_occurence_plaster_test%s.text"%name, "w") as f:
        f.write(str(len(no_occurrence)) + str(no_oc) + "\n")
        for key, val in no_occurrence.items():
            f.write("Plasmid No. " + key + "; ID No. " + val[1] + "\n")
            f.write("Actual Lab: " + str(val[0]) + "\n")
        f.close()

    with open("no_prediction_plaster_test%s.text"%name, "w") as f:
        for i in no_prediction_lst:
            f.write(str(i) + "\n")
        
        f.close()

    print ("unpredicted: " + str(unpredicted))
    print ("unpredicted but lab in fragments: " + str(in_frag))
    print ("unpredicted and lab not in fragments: " + str(no_oc))
    print ("unpredicted but lab in annotation: " + str(in_lab_list))
    print ("predicted: " + str(count_predicted))
    print ("unpredicted because prediction list is empty: " + str(len(no_prediction_lst)))



"""
------------------ RUN THE PROGRAM ----------------------------
"""

f1 = open("plaster_test.text")

for line in f1:
    plasmid_list = line.split("\t")

print("total no. pl included",len(plasmid_list))
make_prediction(plasmid_list)



