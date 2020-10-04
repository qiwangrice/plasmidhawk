import argparse
def prediction_check(prediction_result, lab_of_origin_metadata, output_file):
    file1 = open(lab_of_origin_metadata)
    truth_lab_dict = {}
    for line in file1:
        entry = line.rstrip().split("\t")
        lab = entry[0]
        pl_list = entry[1:]
        for plasmid in pl_list:
            if plasmid not in (' ', ''):
                if plasmid in truth_lab_dict: 
                    print("ERROR:\t{} present in multiple labs".format(plasmid))
                truth_lab_dict[plasmid] = lab
    file2 = open(prediction_result)
    prediction_lab_dict = {}
    prediction = []
    for line in file2:
        if ">" in line:
            if len(prediction) >= 1:
                prediction_lab_dict[plasmid] = prediction
            # -1: lab freq, -2: type, -3: plasmid_id
            entity = line.rstrip().split("_")
            plasmid = "%s_%s"%(entity[-3],entity[-2])
            prediction = []
        else:
            predicted_labs = line.rstrip().split("\t")[1:]
            #[ [l1_lab1,l1_lab2,..,], [l2_lab1,l2_lab2,...,]
            prediction.append(predicted_labs)
    prediction_lab_dict[plasmid] = prediction
    handle = open(output_file, "w")
    handle.write("Plasmid_ID"+"\t"+"Source Lab"+"\t" \
                 +"Prediction Number"+"\t"+"Prediction Result"+"\n")
    one_pred_recall, two_pred_recall, \
    five_pred_recall, ten_pred_recall, \
    twenty_pred_recall, fifty_pred_recall = 0, 0, 0, 0, 0, 0
    total_query = len(list(prediction_lab_dict.keys()))
    for plasmid, labs_level in prediction_lab_dict.items():
        one_prediction, two_prediction, five_prediction, \
        ten_prediction, twenty_prediction, fifty_prediction \
        = False, False, False, False, False, False
        plid = plasmid.split("_")[0]
        real_lab = truth_lab_dict[plid]
        total_labs = 0
        lab_set = set()
        for labs in labs_level:
            total_labs += len(labs)
            for lab in labs:
                lab_set.add(lab)
            if total_labs == 1 and (real_lab in list(lab_set)):
                one_prediction = True
            if total_labs <= 2 and (real_lab in list(lab_set)):
                two_prediction = True
            if total_labs <= 5 and (real_lab in list(lab_set)):
                five_prediction = True
            if total_labs <= 10 and (real_lab in list(lab_set)):
                ten_prediction = True
            if total_labs <= 20 and (real_lab in list(lab_set)):
                twenty_prediction = True
            if total_labs <= 50 and (real_lab in list(lab_set)):
                fifty_prediction = True
        # calculate recall/sensitivity/true positive rate
        # TP/(TP+FN)
        # TP = correct lab identified above cutoff, 
        # FN = failure to list correct lab in ALL predictions above cutoff,
        if one_prediction:
            handle.write(str(plasmid)+"\t"+str(real_lab)+"\t" \
                         +str(len(list(lab_set)))+"\t"+"True\t" + "; ".join(labs_level[0]) + "\n")
        else:
            handle.write(str(plasmid)+"\t"+str(real_lab)+"\t" \
                         +str(len(list(lab_set)))+"\t"+"False"+'\t' + "; ".join(labs_level[0]) + "\n")
        if one_prediction:
            one_pred_recall += 1
        if two_prediction:
            two_pred_recall += 1
        if five_prediction:
            five_pred_recall += 1
        if ten_prediction:
            ten_pred_recall += 1
        if twenty_prediction:
            twenty_pred_recall += 1
        if fifty_prediction:
            fifty_pred_recall += 1
    handle.write("Summary (%)"+"\n")
    #total recall: only consider the top 50 prediction
    print("Total Recall", str(round(fifty_pred_recall/total_query*100, 2)))
    handle.write("Total Recall"+"\t"+str(round(fifty_pred_recall/total_query*100, 2))+"\n")
    print("One Prediction Recall", str(round(one_pred_recall/total_query*100, 2)))
    handle.write("One Prediction Recall"+"\t"+str(round(one_pred_recall/total_query*100, 2))+"\n")
    handle.write("Two Prediction Recall"+"\t"+str(round(two_pred_recall/total_query*100, 2))+"\n")
    handle.write("Five Prediction Recall"+"\t"+str(round(five_pred_recall/total_query*100, 2))+"\n")
    handle.write("Ten Prediction Recall"+"\t"+str(round(ten_pred_recall/total_query*100, 2))+"\n")
    handle.write("Twenty Prediction Recall"+"\t" \
                 +str(round(twenty_pred_recall/total_query*100, 2))+"\n")
    handle.write("Fifty Prediction Recall"+"\t" \
                 +str(round(fifty_pred_recall/total_query*100, 2))+"\n")
########RUN PROGRAM#######
parser = argparse.ArgumentParser()
parser.add_argument("-i", "--input_prediction_file", \
                    help="input lab-of-origian prediction results file")
parser.add_argument("-r", "--input_ground_truth", \
                    help="input lab-of-origin metadata")
parser.add_argument("-o", "--output_file_name", default="test_plasmidhawk_check", \
                    help="output lab-of-origin predictionrecall rate")
options = parser.parse_args()
prediction_check(prediction_result=options.input_prediction_file, \
                 lab_of_origin_metadata=options.input_ground_truth, \
                 output_file=options.output_file_name)
