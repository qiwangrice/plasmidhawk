import os 
import argparse
from collections import defaultdict
def prediction_check(prediction_result,lab_of_origin_metadata,output_file):
    print("HELLO")
    f1 = open(lab_of_origin_metadata)
    truth_lab_dict = {}
    for line in f1:
        entry = line.rstrip().split("\t")
        lab = entry[0]
        pl_list = entry[1:]
        for pl in pl_list:
            if pl != " " and pl != "":
                truth_lab_dict[pl] = lab
    f2 = open(prediction_result)
    convert = {"Bickle":"Bickle M, PEPC MPI CBG",\
            "MPI CBG PEPC":"Bickle M, PEPC MPI CBG"}
    prediction_lab_dict = defaultdict(list)
    pred_pvalue = {}
    for line in f2:
        if ">" in line:
            # -1: lab freq, -2: type, -3: plasmid_id
            entity = line.rstrip().split("_")
            pl = "%s_%s"%(entity[-3],entity[-2])
            pred_pvalue[pl] = []
        else:
            lab = line.rstrip().split("\t")[0].replace(':', '')
            if lab in convert.keys():
                lab = convert[lab]
            prediction_lab_dict[pl].append(lab)
            if pred_pvalue[pl] == []:
                pvalue = line.rstrip()
                pred_pvalue[pl] = (lab,pvalue)
    #print(pred_pvalue)
    #print(prediction_lab_dict)
    handle = open(output_file,"w")
    handle.write("Plasmid_ID\tSource Lab\tPrediction Number\t \
            \tPredicted Lab\tp value\tOnePrediction Result\n")
    trc, onerc, tworc,fiverc, tenrc, twrc, fifrc  = 0, 0, 0, 0, 0, 0, 0 
    plid_set = set()
    #total_query = len(list(prediction_lab_dict.keys()))
    for pl, prediction in prediction_lab_dict.items(): 
        plid = pl.split("_")[0]
        if plid not in plid_set:
            plid_set.add(plid)
            real_lab = truth_lab_dict[plid]
            # pred_item : (predicted lab, pvalue)
            pred_item =  pred_pvalue[pl]
            #print(prediction)
            flag = False
            if real_lab in prediction:
                trc += 1
                if real_lab in prediction[:1]:
                    flag = True
                    onerc += 1
                if real_lab in prediction[:2]:
                    tworc += 1
                if real_lab in prediction[:5]:
                    fiverc += 1
                if real_lab in prediction[:10]:
                    tenrc += 1
                if real_lab in prediction[:20]:
                    twrc += 1
                if real_lab in prediction[:50]:
                    fifrc += 1
            # calculate recall/sensitivity/true positive rate
            # TP/(TP+FN)
            # TP = correct lab identified above cutoff, 
            # FN = failure to list correct lab in ALL predictions above cutoff, 
            if flag:
                handle.write("%s\t%s\t%i\t%s\t%s\tTrue\n"\
                        %(pl,real_lab,len(prediction),pred_item[0],pred_item[1]))
            else:
                if pred_item[0] == real_lab:
                    print("plasmid",pl)
                    print("predicted item",pred_item[0])
                    print("all prediction first lab",prediction[:1])
                    print("source lab",real_lab)
                handle.write("%s\t%s\t%i\t%s\t%s\tFalse\n"\
                        %(pl,real_lab,len(prediction),pred_item[0],pred_item[1]))
    total_query = len(list(plid_set))
    print("Total Number of Plasmid (unique id)",total_query)
    handle.write("Summary (%)\n")
    print("Total Recall",str(round(trc/total_query*100,2)))
    handle.write("Total Recall\t%i\n"%round(trc/total_query*100,2))
    print("One Prediction Recall",str(round(onerc/total_query*100,2)))
    handle.write("One Prediction Recall\t%i\n"%round(onerc/total_query*100,2))
    handle.write("Two Prediction Recall\t%i\n"%round(tworc/total_query*100,2))
    handle.write("Five Prediction Recall\t%i\n"%round(fiverc/total_query*100,2))
    handle.write("Ten Prediction Recall\t%i\n"%round(tenrc/total_query*100,2))
    handle.write("Twenty Prediction Recall\t%i\n"%round(twrc/total_query*100,2))
    handle.write("Fifty Prediction Recall\t%i\n"%round(fifrc/total_query*100,2))

########RUN PROGRAM#######
parser = argparse.ArgumentParser()
parser.add_argument("-i", "--input_prediction_file", help="input lab-of-origian prediction results file")
parser.add_argument("-r", "--input_ground_truth", help="input lab-of-origin metadata")
parser.add_argument("-o", "--output_file_name", default = "test_plasmidhawk_check", help="output lab-of-origin predictionrecall rate")
options = parser.parse_args()
prediction_check(prediction_result = options.input_prediction_file, lab_of_origin_metadata = options.input_ground_truth, output_file = options.output_file_name)
