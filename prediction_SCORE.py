import os 
import math
folder = ""
batch = ""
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
    with open("test_dnadiff_results%s/%s.nucmer.delta.1coords"%(folder,plasmid_name)) as f:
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
            with open("test_dnadiff_results%s/%s.nucmer.delta.1coords"%(folder,plasmid_name)) as f:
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
    # lab1:[frag1,frag2...]
    # all the labs in the annotation
    lab_frag = {}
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
                        if item in lab_frag.keys():
                            lab_frag[item].append(id)
                        else:
                            lab_frag[item] = [id]

                ann_dict[id] = lst

    return ann_dict, lab_frag


def get_author_list(authors_dict):
    authors = set([])
    for author in authors_dict.values():
        for a in author:
            authors.add(a)
    return list(authors)


def predict_lab(frag_pos, annotation_result,lab_frag):
    """
    Input: a list of tuples containing the start and end position of fragments in the pan-genome
    (arranged in order with respect to the start position)
    Output: A list of lab predictions
    """

    prediction = []
    final_prediction = []
    #labA: entropy1,entropy2
    lab_entropy = {}
    #labA: frag1,frag2
    lab_score = {}
    for frag in frag_pos:
        if frag in annotation_result.keys():
            #labs: list of labs that aligned to that fragments
            
            # only count fragment with less/equal to 10 labs annotation:
            
            labs = annotation_result[frag]
    
            entropy = len(labs)
            
            # each lab in aligned fragments has value pi:
            # probability that lab i has the fragment j :
            # 1/total no. of labs labelled under frag j
            for lab in labs:
                if lab in lab_entropy.keys():
                    lab_entropy[lab].append(entropy)
                    lab_score[lab].append(frag)
                else:
                    lab_entropy[lab] = [entropy]
                    lab_score[lab] = [frag]
        
    if (lab_score == {}):
        return [], {},0
    
    # labs aligned to most no. of the fragments
    max_score = 0
    prediction = []
    total_score_lab = {}
    for lab, scores in lab_score.items():
        print(lab,scores)
        # total number of fragmens each lab has
        total_score = len(scores)
        
        #avg_score = total_score/len(score)
        total_score_lab[lab] = total_score

        if total_score > max_score:
            max_score = total_score
    
    #labs w/ max. number of fragments
    for k,v in total_score_lab.items():
        if v == max_score:
            prediction.append(k)
    
    max_prob_score = 100000000000000000000000000000000000000000
    final_prediction_score = {}
    # output more than one labs

    for p in prediction:
        # calculate the lab score for each prediction
        print(p)
        total_lab_score = 0
        
        num_frag_lab = len(lab_frag[p]) # number of frag labA has in pan-genome
        print("number of frag lab has", len(lab_frag[p]))
        entropy_list = lab_entropy[p]   # number of labs aligned fragment has
    
        for e in entropy_list:
            print("entropy",e)
            # normalized_e_score: weight for fragment j lab i
            weight = num_frag_lab*e
            print(weight)
            normalized_e_score = - math.log10(1/weight)
            total_lab_score += normalized_e_score


        final_prediction_score[p] = total_lab_score
        if total_lab_score < max_prob_score:
            # update minimum lab_score
            max_prob_score = total_lab_score

    for lab,score in final_prediction_score.items():
        if score == max_prob_score:
            final_prediction.append(lab)

    return final_prediction, lab_score, final_prediction_score

def make_prediction(prediction_list):
    pan = read_file("adp_full_pangenome_train%s.fasta"%batch)
#    pan = read_file("adp_full_pangenome_geq10.fasta")  
    frags_pan_genome = get_frag_positions(pan)
    print("STEP1 get pan-genome fragments")
    annotation_result,lab_frag = read_annotation("lab_annotation_train%s.txt"%batch)
    print("STEP2 get annotation results")
    authors_info = read_authors("lab_plasmids_geq10.text")
    author_list = get_author_list(annotation_result)
    

    h1 = open("plaster_test_correct_score_normalization_not_zero_summary_modified%s.txt"%batch,"w")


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
        
        # name of test plasmid file
        plasmid_name = "adp_full_length_%s.fasta" %num
        if os.path.isfile(plasmid_name):
            #print(str(plasmid_name))
            """
            ---------------Get Aligned Pos-----------------------
            """
            
            aligned_pos = []
            with open("test_dnadiff_results%s/%s.nucmer.delta.1coords"%(folder,plasmid_name)) as f:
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
            #final_predictions: list of labs that predicted as true lab in CORRECTmode
            #lab_score: lab score for all the labs identified in MAXmode
            #final_prediction_score: lab score for labs in CORRECTmode
            final_prediction, lab_score, final_prediction_score = predict_lab(frag_pos, annotation_result,lab_frag)
        
            if final_prediction == []:
                no_prediction_lst.append(num)
                # could have multiple real lab origins
            
            real_lab = authors_info[id]
            
            h1.write("Plasmid ID:"+str(id)+"\n")
            h1.write("Actual Lab:"+str(real_lab)+"\n")
            
            result[plasmid_name] = (real_lab, id, final_prediction)
             
            if len(final_prediction) != 0:
        
                h1.write("Predicted:")
                sorted_predicted_lab_final_entropy = sorted(final_prediction_score.items(), key=lambda kv: kv[1])
                for sp in sorted_predicted_lab_final_entropy:
                    h1.write(str(sp[0])+"\t"+str(sp[1])+";")
                h1.write("\n"+"\n")
            else:
                print("empty final prediction score",id)
                
            
            #Part1: check right prediction

            flag = False
            
            
            if real_lab in final_prediction:
                flag = True

            if flag:
                count_predicted += 1
                correct[plasmid_name] = (real_lab, id, final_prediction)

            else:
                #print("unpredicted",id,str(final_prediction_score))
                unpredicted += 1
                flag2 = False
        
                
                # Part2: Check lab in prediction list
                
                
                if real_lab in author_list:
                    flag2 = True
                
                if flag2:
                    in_lab_list += 1

                #Part3: check lab in MAXmode

                flag3 = False
                
                if real_lab in lab_score.keys():
                    flag3 = True
        
                if flag3:
                    in_frag += 1
                    unpredicted_result[plasmid_name] = (real_lab, id)

                else:
                    no_oc += 1
                    no_occurrence[plasmid_name] = (real_lab, id)


    with open("correct_plaster_test_correct_score_normalization_not_zero_modified%s.text"%batch, "w") as f:
        f.write(str(count_predicted) + "\n")
        for key, val in correct.items():
            f.write("Plasmid No. " + key + "; ID No. " + val[1] + "\n")
            f.write("Actual Lab: " + str(val[0]) + "\n")
            f.write("Predicted: ")
            for lab in val[2]:

                f.write(lab + "; ")
            f.write("\n \n")
        f.close()

    with open("unpredicted_plaster_test_correct_score_normalization_not_zero_modified%s.text"%batch, "w") as f:
        f.write("Unpredicted but whose lab is in fragments: " + str(in_frag) + "\n")
        f.write("Unpredicted but whose lab is in annotation: " + str(in_lab_list) + "\n")
        for key, val in unpredicted_result.items():
            f.write("Plasmid No. " + key + "; ID No. " + val[1] + "\n")
            f.write("Actual Lab: " + str(val[0]) + "\n")
        f.close()

    with open("no_occurence_plaster_test_correct_score_normalization_not_zero_modified%s.text"%batch, "w") as f:
        f.write(str(len(no_occurrence)) + str(no_oc) + "\n")
        for key, val in no_occurrence.items():
            f.write("Plasmid No. " + key + "; ID No. " + val[1] + "\n")
            f.write("Actual Lab: " + str(val[0]) + "\n")
        f.close()

    with open("no_prediction_plaster_test_correct_score_normalization_not_zero_modified%s.text"%batch, "w") as f:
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
#f1 = open("geq10_plasmid_file.text") 
f1 = open("plaster_test%s.text"%batch)
for line in f1:
    plasmid_list = line.split("\t")

print("total no. pl included",len(plasmid_list))
make_prediction(plasmid_list)


