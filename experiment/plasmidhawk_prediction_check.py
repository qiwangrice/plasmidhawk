import argparse
def prediction_check(prediction_result, lab_of_origin_metadata, output_file):
    file1 = open(lab_of_origin_metadata)
    truth_lab_dict = {}
    for line in file1:
        entry = line.rstrip().split(":")
        lab = entry[0]
        pl_list = entry[1].split("\t")
        for plasmid in pl_list:
            if plasmid not in (" " and ""):
                truth_lab_dict[plasmid] = lab
    file2 = open(prediction_result)
    prediction_lab_dict = {}
    for line in file2:
        if ">" in line:
            # -1: lab freq, -2: type, -3: plasmid_id
            plasmid = line.rstrip().split("_")[-3]
        else:
            lab = line.rstrip().split(":")[0]
            if plasmid in prediction_lab_dict.keys():
                prediction_lab_dict[plasmid].add(lab)
            else:
                prediction_lab_dict[plasmid] = set()
                prediction_lab_dict[plasmid].add(lab)
    handle = open(output_file, "w")
    handle.write("Plasmid_ID" + "\t" + "Source Lab" + "\t" + \
                 "Prediction Number" + "\t" + "Prediction Result" + "\n")
    total_recall, one_pred_recall, two_pred_recall, five_pred_recall, \
    ten_pred_recall, twenty_pred_recall, fifty_pred_recall, more_pred_recall = \
    0, 0, 0, 0, 0, 0, 0, 0
    total_query = len(list(prediction_lab_dict.keys()))
    for plasmid, prediction in prediction_lab_dict.items():
        flag = False
        one_prediction, two_prediction, five_prediction, ten_prediction, \
        twenty_prediction, fifty_prediction, more_prediction = \
        False, False, False, False, False, False, False
        real_lab = truth_lab_dict[plasmid]
        if real_lab in prediction:
            flag = True
            if len(prediction) == 1:
                one_prediction = True
            if len(prediction) <= 2:
                two_prediction = True
            if len(prediction) <= 5:
                five_prediction = True
            if len(prediction) <= 10:
                ten_prediction = True
            if len(prediction) <= 20:
                twenty_prediction = True
            if len(prediction) <= 50:
                fifty_prediction = True
            if len(prediction) > 50:
                more_prediction = True
        # calculate recall/sensitivity/true positive rate
        # TP/(TP+FN)
        # TP = correct lab identified above cutoff, 
        # FN = failure to list correct lab in ALL predictions above cutoff,
        if flag:
            handle.write(str(plasmid) + "\t" + str(real_lab) + "\t" \
                         + str(len(prediction)) + "\t" + "True" + "\n")
            total_recall += 1
        else:
            handle.write(str(plasmid) + "\t" + str(real_lab) + "\t" \
                         + str(len(prediction)) + "\t" + "False" + "\n")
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
        if more_prediction:
            more_pred_recall += 1
    handle.write("Summary (%)" + "\n")
    print("Total Recall", str(round(total_recall/total_query*100, 2)))
    handle.write("Total Recall" + "\t" + \
                 str(round(total_recall/total_query*100, 2)) + "\n")
    print("One Prediction Recall", str(round(one_pred_recall/total_query*100, 2)))
    handle.write("One Prediction Recall" + "\t" + \
                 str(round(one_pred_recall/total_query*100, 2)) + "\n")
    handle.write("Two Prediction Recall" + "\t" + \
                 str(round(two_pred_recall/total_query*100, 2)) + "\n")
    handle.write("Five Prediction Recall" + "\t" + \
                 str(round(five_pred_recall/total_query*100, 2)) + "\n")
    handle.write("Ten Prediction Recall" + "\t" + \
                 str(round(ten_pred_recall/total_query*100, 2))+"\n")
    handle.write("Twenty Prediction Recall" + "\t" + \
                 str(round(twenty_pred_recall/total_query*100, 2)) + "\n")
    handle.write("Fifty Prediction Recall" + "\t" + \
                 str(round(fifty_pred_recall/total_query*100, 2)) + "\n")
########RUN PROGRAM#######
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input_prediction_file", \
                    help="input lab-of-origin prediction results file")
    parser.add_argument("-r", "--input_ground_truth", \
                    help="input lab-of-origin metadata")
    parser.add_argument("-o", "--output_file_name", default="test_plasmidhawk_check", \
                    help="output lab-of-origin prediction recall rate")
    options = parser.parse_args()
    prediction_check(prediction_result=options.input_prediction_file, \
                     lab_of_origin_metadata=options.input_ground_truth, \
                     output_file=options.output_file_name)

main()

