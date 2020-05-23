import os 

def construct_pan_genome():
    for i in range(1,6):
        train_file = "plasmidhawk_train_%i"%i
        os.system("python plaster.py -i %s -t 80 -o plasmidhawk_pangenome_train_%i"%(train_file,i))
    return

def pan_genome_annotation():
    # 5 independent experiments
    for i in range(1,6):
        train_file = "plasmidhawk_train_%i"%i
        os.system("python plasmidhawk_annotation.py -i %s -t %i -r plasmidhawk_pangenome_train_%i.fasta \
        -m lab_plasmids_geq10.text -o plasmidhawk_annotation_%i"%(train_file,80,i,i))
    return

def plasmidhawk_prediction():
    for i in range(1,6):
        train_file = "plasmidhawk_test_%i"%i
        #Choose mode (max,correct)
        os.system("python plasmidhawk_prediction.py max -i %s -t %i -r plasmidhawk_pangenome_train_%i.fasta \
        -m plasmidhawk_annotation_%i -o plasmidhawk_prediction_lab_%i"%(train_file,80,i,i,i))
    return

def plasmidhawk_prediction_check():
    for i in range(1,6):
        train_file = "plasmidhawk_prediction_lab_%i"%i
        os.system("python plasmidhawk_prediction_lab_check.py -i %s -r lab_plasmids_geq10.text \
        -o plasmidhawk_prediction_check_lab_%i"%(train_file,i))
    return

#Choose steps to run
construct_pan_genome()
#pan_genome_annotation()
#plasmidhawk_prediction()
#plasmidhawk_prediction_check()
