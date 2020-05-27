import random
#file2: plasmids fasta filename and their plasmid ids
file2 = open("filename_plid_correct.txt")
plid_file = {}
for line in file2:
    entry = line.rstrip().split("\t")
    filename = entry[0]
    pl_name = entry[1].split("_")[0]
    plid_file[pl_name] = filename
for i in range(1, 6):
    handle = open("plasmidhawk_test_%i"%i, "w")
    handle2 = open("plasmidhawk_train_%i"%i, "w")
    #file1: plasmid ids and their depositing labs.
    file1 = open("lab_plasmids_geq10.text")
    for line in file1:
        entry = line.rstrip().split(":")
        lab = entry[0]
        pl_list = entry[1].split("\t")[1:]
        index = 0
        while index < 3:
            test_pl = random.sample(pl_list, 1)
            if test_pl[0] in plid_file.keys():
                handle.write(plid_file[test_pl[0]]+"\t")
                index += 1
                pl_list.remove(test_pl[0])
        for p2 in pl_list:
            if p2 in plid_file.keys():
                handle2.write(plid_file[p2]+"\t")
