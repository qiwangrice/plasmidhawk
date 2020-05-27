"""
This is the script for creating a neighbor joining tree file
"""
def read_annotation(filename):
    dict = {}
    with open(filename, "r") as file1:
        for line in file1:
            if line[0] == "(":
                entry = line.split(", ")
                id = (int(entry[0][1:]), int(entry[1][:-2]))
                lst = []
            else:
                entry = line.split("; ")
                for idx in range(len(entry)):
                    item = entry[idx].replace("\n", "")
                    if item != "":
                        lst.append(item)
                dict[id] = lst
    return dict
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
annotation_result = read_annotation("annotation.text")
# get a dictionary where keys are lab-of-origins and values are
# lists of fragments
lab_frags = {}
for key, val in annotation_result.items():
    for lab in val:
        if lab in lab_frags.keys():
            lab_frags[lab].add(key)
        else:
            lab_frags[lab] = set([key])
# get the neighbor joining list
nbj = {}
for lab1 in sorted(lab_frags.keys()):
    for lab2 in sorted(lab_frags.keys()):
        frags_lab1 = lab_frags[lab1]
        frags_lab2 = lab_frags[lab2]
        shared = len(frags_lab1.intersection(frags_lab2))
        total = len(frags_lab1.union(frags_lab2))
        j_dist = float(shared)/total
        if lab1 in nbj.keys():
            nbj[lab1][lab2] = j_dist
        else:
            nbj[lab1] = {lab2: j_dist}
# write the nbj dictionary into a text file
with open("nbj_tree_grid.text", "wb") as file:
    # write the first row to indicate all the labs
    file.write("\t")
    for lab1 in sorted(nbj.keys()):
        file.write(lab1 + "\t")
    file.write("\n")

    for lab1 in sorted(nbj.keys()):
        file.write(lab1 + "\t")
        for lab2 in sorted(nbj[lab1].keys()):
            file.write(str(nbj[lab1][lab2]) + "\t")
        file.write("\n")
    file.close()
