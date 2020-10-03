from collections import defaultdict
import csv
import statistics
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from sklearn.linear_model import LinearRegression
from sklearn.decomposition import PCA
from scipy import stats


address = "/temp/"
#parse plasmidHawk metrics
def parse_ph_metrics(filename):
    file1 = open(filename)
    for line in file1:
        if "One Prediction Recall" in line:
            onepd = float(line.rstrip().split("\t")[1])
        if "Two Prediction Recall" in line:
            twopd = float(line.rstrip().split("\t")[1])
        if "Five Prediction Recall" in line:
            fivepd = float(line.rstrip().split("\t")[1])
        if "Ten Prediction Recall" in line:
            tenpd = float(line.rstrip().split("\t")[1])
        if "Twenty Prediction Recall" in line:
            twentypd = float(line.rstrip().split("\t")[1])
        if "Fifty Prediction Recall" in line:
            fiftypd = float(line.rstrip().split("\t")[1])
    return onepd, twopd, fivepd, tenpd, twentypd, fiftypd

#parse CNN metrics
def parse_cnn_results(filename):
    file1 = open(filename)
    for line in file1:
        if "Ranking in top 1:" in line:
            onepd = float(line.rstrip().split("(")[1][:-2])
        if "Ranking in top 2:" in line:
            twopd = float(line.rstrip().split("(")[1][:-2])
        if "Ranking in top 5:" in line:
            fivepd = float(line.rstrip().split("(")[1][:-2])
        if "Ranking in top 10:" in line:
            tenpd = float(line.rstrip().split("(")[1][:-2])
        if "Ranking in top 20:" in line:
            twentypd = float(line.rstrip().split("(")[1][:-2])
        if "Ranking in top 50:" in line:
            fiftypd = float(line.rstrip().split("(")[1][:-2])
    return onepd, twopd, fivepd, tenpd, twentypd, fiftypd
# CNN and PlasmidHawk benchmarking
#three bar plots
def plot_bars_adjust(cnn, supermax, correct, std_supermax, std_correct, std_cnn):
    plt.figure(figsize=(10, 5))
    barWidth = 0.25
    pos_label = ["1", "2", "5", "10", "20", "50"]
    r1 = list(range(len(cnn)))
    r2 = [x + barWidth for x in r1]
    r3 = [x - barWidth for x in r1]
    # Make the plot
    plt.bar(r1, supermax, yerr=std_supermax, color='orange', \
    width=barWidth, edgecolor='black', label="MAX")
    plt.bar(r2, correct, yerr=std_correct, color='blue', \
    width=barWidth, edgecolor='black', label="CORRECT")
    plt.bar(r3, cnn, yerr=std_cnn, color='green', \
    width=barWidth, edgecolor='black', label="CNN")
    # Add xticks on the middle of the group bars
    plt.xlabel('Rank', fontsize=18)
    plt.ylabel('Percentage', fontsize=18)
    plt.xticks([r for r in r1], pos_label, fontsize=14)
    plt.yticks(fontsize=14)    
    plt.tight_layout() 
    # Create legend & Show graphic
    plt.legend(loc='lower left', bbox_to_anchor=(0.0, 1.01), ncol=3, \
              borderaxespad=0, frameon=False, fontsize=16)
    plt.savefig('%sfigures/results.png'%address, dpi=300, bbox_inches='tight')
    plt.show()
#generate Fig2a
correct_onepd, correct_twopd, correct_fivepd,\
correct_tenpd, correct_twentypd, correct_fiftypd \
= [], [], [], [], [], []
supermax_onepd, supermax_twopd, supermax_fivepd,\
supermax_tenpd, supermax_twentypd, supermax_fiftypd \
= [], [], [], [], [], []
cnn_onepd, cnn_twopd, cnn_fivepd,\
cnn_tenpd, cnn_twentypd, cnn_fiftypd \
= [], [], [], [], [], []
for index in range(1, 6):
    filename = "%sPlasmidHawk/set%i_correct_pvalue_results_metrics.txt"%(address, index)
    onepred, twopred, fivepred, tenpred, twentypred, fiftypred = parse_ph_metrics(filename)
    correct_onepd.append(onepred)
    correct_twopd.append(twopred)
    correct_fivepd.append(fivepred)
    correct_tenpd.append(tenpred)
    correct_twentypd.append(twentypred)
    correct_fiftypd.append(fiftypred)
    filename = "%sPlasmidHawk/set%i_supermax_results_metrics.txt"%(address, index)
    onepred, twopred, fiveprerd, tenpred, twentypred, fiftypred = parse_ph_metrics(filename)
    supermax_onepd.append(onepred)
    supermax_twopd.append(twopred)
    supermax_fivepd.append(fivepred)
    supermax_tenpd.append(tenpred)
    supermax_twentypd.append(twentypred)
    supermax_fiftypd.append(fiftypred)
    filename = "%sCNN/CNN_prediction_%i.txt"%(address, index)
    onecnn, twocnn, fivecnn, tencnn, twentycnn, fiftycnn = parse_cnn_results(filename)
    cnn_onepd.append(onecnn)
    cnn_twopd.append(twocnn)
    cnn_fivepd.append(fivecnn)
    cnn_tenpd.append(tencnn)
    cnn_twentypd.append(twentycnn)
    cnn_fiftypd.append(fiftycnn)
correct = [sum(correct_onepd)/len(correct_onepd), \
sum(correct_twopd)/len(correct_twopd), sum(correct_fivepd)/len(correct_fivepd), \
sum(correct_tenpd)/len(correct_tenpd), sum(correct_twentypd)/len(correct_twentypd), \
sum(correct_fiftypd)/len(correct_fiftypd)]
std_correct = [statistics.stdev(correct_onepd), \
statistics.stdev(correct_twopd), statistics.stdev(correct_fivepd),\
statistics.stdev(correct_tenpd), statistics.stdev(correct_twentypd), \
statistics.stdev(correct_fiftypd)]
supermax = [sum(supermax_onepd)/len(supermax_onepd), sum(supermax_twopd)/len(supermax_twopd),\
sum(supermax_fivepd)/len(supermax_fivepd), sum(supermax_tenpd)/len(supermax_tenpd), \
sum(supermax_twentypd)/len(supermax_twentypd), sum(supermax_fiftypd)/len(supermax_fiftypd)]
std_supermax = [statistics.stdev(supermax_onepd), statistics.stdev(supermax_twopd), \
statistics.stdev(supermax_fivepd), statistics.stdev(supermax_tenpd), \
statistics.stdev(supermax_twentypd), statistics.stdev(supermax_fiftypd)]
cnn = [sum(cnn_onepd)/len(cnn_onepd), sum(cnn_twopd)/len(cnn_twopd), \
sum(cnn_fivepd)/len(cnn_fivepd), sum(cnn_tenpd)/len(cnn_tenpd), \
sum(cnn_twentypd)/len(cnn_twentypd), sum(cnn_fiftypd)/len(cnn_fiftypd)]
std_cnn = [statistics.stdev(cnn_onepd), statistics.stdev(cnn_twopd), \
statistics.stdev(cnn_fivepd), statistics.stdev(cnn_tenpd), \
statistics.stdev(cnn_twentypd), statistics.stdev(cnn_fiftypd)]
#generate figure 
plot_bars_adjust(cnn, supermax, correct, std_supermax, std_correct, std_cnn)
# write down results
handle = open("%sPlasmidHawk/results"%address, "w")
handle.write("Method\tOne\tTwo\tFive\tTen\tTwenty\tFifty\n")
handle.write("CNN\t")
for mean, std in zip(cnn, std_cnn):
    handle.write("%f;%f\t"%(mean, std))
handle.write("\n")
handle.write("MAX\t")
for mean, std in zip(supermax, std_supermax):
    handle.write("%f;%f\t"%(mean, std))
handle.write("\n")
handle.write("CORRECT\t")
for mean, std in zip(correct, std_correct):
    handle.write("%f;%f\t"%(mean, std))
#
#pCI-YFP section
def lab_frag_check(target):
    frag_dict = {}
    #prediction resutls
    file1 = open("%spCI_YFP/SEP16_PCI-YFP_correct_prediction"%address)
    for line in file1:
        if "Voigt" in line:
            temp = line.rstrip().split("\t")[2:]
            for item in temp:
                entity = item.split(";")
                frag_dict[entity[0]] = int(entity[1])
    #pCI-YFP alignment to pan-genome 
    coords = open("%spCI_YFP/pCI_YFP.query.delta.mcoords"%address)
    coords_reader = csv.DictReader(coords, \
    fieldnames=["S1", "E1", "S2", "E2", "LEN1", "LEN2", \
    "%ID", "1?", "2?", "3?", "4?", "Seq1", "Seq2"], delimiter='\t')
    lab_frag_list = []
    for row in coords_reader:
        frag_name = row["Seq1"]
        #filter out fragments align to Voigt lab
        if frag_name in frag_dict.keys():
            # number of lab annotated with fragment
            number = frag_dict[frag_name]
            # position 
            pos = sorted(((int(row["S2"])-1), int(row["E2"])))
            lab_frag_list.append((pos, number, frag_name))
    sorted_lab_frag_list = sorted(lab_frag_list, key=lambda x: x[0][1], reverse=True)
    return sorted_lab_frag_list
#
target = "Voigt"
sorted_lab_frag_list = lab_frag_check(target)
#
#option: filters used to simplify Figure3b
#filters = [[21, 93],[182, 237],[1158, 1386],[1506, 1560],[3204, 3544],\
#          [2825, 3543],[2831, 3543],[3269, 3542],[2833, 3132]]
fig, ax = plt.subplots()
lab_num, start_pos, widths, colors = [], [], [], []
for item in sorted_lab_frag_list:
    if item[0] not in filters:
        num = item[1]
        start = item[0][0]
        end = item[0][1]
        lab_num.append(num)
        start_pos.append(start) 
        widths.append(end-start)
        if item[1] < 100:
            colors.append("red")
        else:
            colors.append("white")
plt.bar(start_pos, lab_num, width=widths, color=colors, \
        alpha=0.6, align='edge', edgecolor='k', linewidth=1)
plt.xlabel('Positions', fontweight='bold', fontsize=16)
plt.ylabel('Number of Labs', fontweight='bold', fontsize=16)
plt.savefig('%sfigures/pCI_YFP_simple.png'%address, dpi=300, bbox_inches='tight')
plt.show()
#
#parse plasmidHawk results
def parse_ph_results(exp):
    file2 = open("%sPlasmidHawk/set%i_correct_pvalue_results_metrics.txt"%(address, exp))
    result_dict = {}
    next(file2)
    for line in file2:
        temp = line.rstrip().split("\t")
        if len(temp) >= 3:
            plasmid = temp[0]
            source_lab = temp[1]
            pred_num = temp[2]
            lab_pred = temp[3]
            score = float(temp[5].split(";")[0])
            alig = temp[6:-1]
            check = temp[-1]
            result_dict[plasmid] = [source_lab, pred_num, lab_pred, score, alig, check]
    return result_dict
#generate lab scores for lab with averaged lab jaccard distance
thred = 895
file6 = "%sneighbor_jd_%ilab.txt"%(address, thred)
lab_jd = parse_one_to_one(file6, False)
lab_score = defaultdict(list)
for exp in range(1, 6):
    #infor: source_lab,pred_num,lab_pred,score,check
    result_dict = parse_ph_results(exp)
    for plid, infor in result_dict.items():
        if infor[-1] == "True":
            source = infor[0]
            lab_score[source].append(float(infor[3]))
handle = open("%sneighbor_jd_%ilab_score.txt"%(address, thred), "w")
for lab, jd in lab_jd.items():
    if lab in lab_score.keys():
        avg_score = sum(lab_score[lab])/len(lab_score[lab])
        handle.write("%s\t%s\t%f\n"%(lab, jd, avg_score))    
#Figure2b: regression line 
thred = 895
X, Y, lablist = [], [], []
# total 889 labs have score
#7 labs are never correctly predicted
file1 = open("%sneighbor_jd_%ilab_score.txt"%(address, thred))
for line in file1:
    temp = line.rstrip().split("\t")
    lablist.append(temp[0])
    #x: jd
    X.append(float(temp[1]))
    #y: average score
    Y.append(float(temp[2]))
x = np.array(X).reshape((-1, 1))
y = np.array(Y).reshape((-1, 1))
model = LinearRegression().fit(x, y)
y_pred = model.predict(x)
r_sq = model.score(x, y)
print('coefficient of determination:', r_sq)
print('slope:', model.coef_)
slope, intercept, r_value, p_value, std_err = stats.linregress(X, Y)
print("p value", p_value)
plt.figure(figsize=(10, 12))
plt.scatter(X, Y, marker="o", color="white", edgecolors="black")
plt.plot(X, y_pred, color='red')
plt.ylabel("Averaged Lab Score", fontsize=16)
plt.xticks(fontsize=12)
plt.xlabel("Averaged Lab Jaccard Distance", fontsize=16)
plt.yticks(fontsize=12)
plt.savefig('%sfigures/neighboring_jd_%i_regression.png'%(address, thred), \
dpi=300, bbox_inches='tight')
plt.show()
#Figure 2c
def read_lab_host_plot(filename, lablist):
    file1 = open(filename)
    lab_percentage, lab_type = {}, {}
    metadata = {"B":1, "M":2, "Y":3, "N":4}
    host_color = {"B":0, "M":1, "Y":2, "N":3}
    pallete = ["red", "blue", "green", "white"]
    vset = defaultdict(int)
    next(file1)
    for line in file1:
        temp = line.rstrip().split("\t")
        lab = temp[0]
        vector_type = temp[-1]
        vset[vector_type] += 1
        if len(vector_type) > 1:
            vector_type = "N"        
        lab_type[lab] = host_color[vector_type]
        lab_percentage[lab] = 0 
        total = int(temp[1])+int(temp[2])+int(temp[3])+int(temp[4])
        for char in vector_type: 
            lab_percentage[lab] += int(temp[metadata[char]])/total*100
    colors, lab_size = [], []
    for lab in lablist:
        colors.append(lab_type[lab])
        lab_size.append(lab_percentage[lab]*0.5)
    return colors, lab_size
filename = "%slab_host.txt"%address
colors, lab_size = read_lab_host_plot(filename, lablist)
#Fig. SX:regression + host type
plt.figure()  
fig, ax = plt.subplots()
fig.set_size_inches(10, 12)
pallete = ["red", "blue", "green", "white"]
scatter = ax.scatter(X, Y, c=np.array(colors), s=lab_size, \
edgecolors="black", cmap=ListedColormap(pallete))
plt.xlabel("Averaged Lab Jaccard Distance", fontsize=20)
plt.ylabel("Averaged Lab Score", fontsize=20)
handles1, labels1 = scatter.legend_elements(num=len(pallete))
labels1 = ["B", "M", "Y", "N"]
legend1 = ax.legend(handles1, labels1, loc="lower left", \
title="Vector Type", borderpad=0.5, prop={"size":14}, title_fontsize=13)
ax.add_artist(legend1)
handles, labels = scatter.legend_elements(prop="sizes", alpha=0.6)
legend2 = ax.legend(handles, labels, loc="upper right", \
title="Percentage", prop={"size":12}, title_fontsize=13)
plt.tick_params(axis='x', labelsize=14)
plt.tick_params(axis='y', labelsize=14)
plt.savefig('%sfigures/regression_vector_type_njd%i.png'%(address, thred), \
bbox_inches='tight', dpi=300)
plt.show()
#Figure2c: PCA
a = np.loadtxt('%slab_jaccard_distance.txt'%address, \
               skiprows=1, delimiter='\t', usecols=range(1, 897))
file6 = open("%sneighbor_jd_%ilab.txt"%(address, thred))
lablist = [] #896 lab
for line in file6:
    lablist.append(line.rstrip().split("\t")[0])
filename = "%slab_host.txt"%address
colors, lab_size = read_lab_host_plot(filename, lablist)
pca = PCA(2)
pca.fit(a)
X = np.transpose(pca.components_)
print(pca.components_.shape)
print(pca.explained_variance_)
plt.figure()
pallete = ["red", "blue", "green", "white"]
fig, ax = plt.subplots(figsize=(10, 7))
sns.set_style("whitegrid")
scatter = ax.scatter(X[:, 0], X[:, 1], c=np.asarray(colors), \
                     s=lab_size, edgecolors="black", cmap=ListedColormap(pallete)) 
plt.tick_params(labelsize=16)
plt.xlabel('Principal Component 1', fontsize=16)
plt.ylabel('Principal Component 2', fontsize=16)
handles1, labels1 = scatter.legend_elements(num=len(pallete))
labels1 = ["B", "M", "Y", "N"]
legend1 = ax.legend(handles1, labels1, loc="lower left", \
title="Vector Type", borderpad=0.5, prop={"size":12}, title_fontsize=13, \
bbox_to_anchor=(1.01, 0.55), ncol=1, borderaxespad=0, frameon=False)
ax.add_artist(legend1)
handles, labels = scatter.legend_elements(prop="sizes", alpha=0.6)
legend2 = ax.legend(handles, labels, loc="lower left", title="Percentage", \
prop={"size":12}, title_fontsize=13, bbox_to_anchor=(1.01, 0), \
ncol=1, borderaxespad=0, frameon=False)
plt.savefig('%sfigures/pca_vector_type.png'%address, bbox_inches='tight', dpi=300)
plt.show()
#Figure2d: ROC curve
file1 = open("%sPlasmidHawk/results"%address)
next(file1)
for line in file1:
    temp = line.rstrip().split("\t")
    method = temp[0]
    acc, fpr = [0], [0]
    for item, n in zip(temp[1:], [1, 2, 10, 20, 50]):
        entity = float(item.split(";")[0])
        acc.append(entity/100)
        false_pos = (n-entity/100)/895
        fpr.append(false_pos)
    acc.append(1)
    fpr.append(1)
    if method == "CNN":
        cnn_accuracy = acc
        cnn_fpr = fpr
    if method == "MAX":
        max_accuracy = acc
        max_fpr = fpr
    if method == "CORRECT":
        correct_accuracy = acc
        correct_fpr = fpr
title = "ROC_curve"
plt.figure()
fig, ax = plt.subplots()
fig.set_size_inches(10, 12)
ax.scatter(cnn_fpr, cnn_accuracy, marker="o", \
           color="green", edgecolors="black", label='CNN')
plt.plot(cnn_fpr, cnn_accuracy, color="green")
ax.scatter(max_fpr, max_accuracy, marker="o", \
           color="orange", edgecolors="black", label='PH MAX')
plt.plot(max_fpr, max_accuracy, color="orange")
ax.scatter(correct_fpr, correct_accuracy, marker="o", \
           color="blue", edgecolors="black", label='PH CORRECT')
plt.plot(correct_fpr, correct_accuracy, color="blue")
plt.ylabel("True Positive Rate", fontsize=18)
plt.xticks(fontsize=14)
plt.xlabel("False Positive Rate", fontsize=18)
plt.yticks(fontsize=14)
plt.legend(loc="upper left")
plt.grid(False)
plt.savefig('%sfigures/%s.png'%(address, title), dpi=300, bbox_inches='tight')
plt.show()
#
file1 = open("%sPlasmidHawk/results"%address)
next(file1)
for line in file1:
    temp = line.rstrip().split("\t")
    method = temp[0]
    acc, fpr = [], []
    for item, n in zip(temp[1:], [1, 2, 10, 20, 50]):
        entity = float(item.split(";")[0])
        acc.append(entity/100)
        false_pos = (n-entity/100)/895
        fpr.append(false_pos)
    if method == "CNN":
        cnn_accuracy = acc
        cnn_fpr = fpr
    if method == "MAX":
        max_accuracy = acc
        max_fpr = fpr
    if method == "CORRECT":
        correct_accuracy = acc
        correct_fpr = fpr
title = "ROC_curve_zoom_in"
plt.figure()
fig, ax = plt.subplots()
fig.set_size_inches(8, 8)
ax.scatter(cnn_fpr, cnn_accuracy, marker="o", \
           color="green", edgecolors="black", label='CNN')
plt.plot(cnn_fpr, cnn_accuracy, color="green")
ax.scatter(max_fpr, max_accuracy, marker="o", \
           color="orange", edgecolors="black", label='PH MAX')
plt.plot(max_fpr, max_accuracy, color="orange")
ax.scatter(correct_fpr, correct_accuracy, marker="o", \
           color="blue", edgecolors="black", label='PH CORRECT')
plt.plot(correct_fpr, correct_accuracy, color="blue")
plt.ylabel("True Positive Rate", fontsize=18)
plt.xticks(fontsize=14)
plt.xlabel("False Positive Rate", fontsize=18)
plt.yticks(fontsize=14)
plt.grid(False)
#plt.legend(loc="upper left")
plt.savefig('%sfigures/%s.png'%(address, title), dpi=300, bbox_inches='tight')
plt.show()
##confidence level 
range_list = [(1, 2), (2, 3), (3, 4), (4, 5), (5, 10), (10, 20), (20, 30), (30, 40), (40, 900)]
total, true = [0]*len(range_list), [0]*len(range_list)
for exp in range(1, 6):
    result_dict = parse_ph_results(exp)
    for plid, infor in result_dict.items():
        check = infor[-1]
        pred_num = int(infor[1])
        for item in range_list:
            if pred_num in range(item[0], item[1]):
                total[range_list.index(item)] += 1
                if check == "True":
                    true[range_list.index(item)] += 1
yaxis = np.asarray(true)/np.asarray(total)
# MAX mode confidence level 
plt.figure(figsize=(8, 8))
barWidth = 1
pos_label = ["1", "2", "3", "4", "5-10", "10-20", "20-30", "30-40", ">40"]
r1 = list(range(len(pos_label)))
print(len(r1), len(yaxis))
# Make the plot
plt.bar(r1, yaxis, color='white', width=barWidth, edgecolor='black')
# Add xticks on the middle of the group bars
plt.xlabel("Number of Predicted Labs by MAX mode", fontsize=18)
plt.xticks([r for r in r1], pos_label, fontsize=14)
plt.yticks(fontsize=14)
plt.ylabel('Percentage(%) plasmids', fontsize=18)
plt.tight_layout() 
plt.savefig('%sfigures/max_mode_confidence.png'%address, dpi=300, bbox_inches='tight')
plt.show()
# CORRECT mode confidence
def parse_result(exp):
    plid_pred = defaultdict(list)
    file1 = open("%sPlasmidHawk/set%i_correct_pvalue_results.txt"%(address, exp))
    for line in file1:
        if ">" in line:
            plid = line.split("/")[-1].split(".")[0]
        else:
            lab = line.split(":")[0]
            plid_pred[plid].append(lab)
    return plid_pred
#
range_list = [(1, 2), (2, 3), (3, 4), (4, 5), (5, 10), (10, 20), (20, 30), (30, 40), (40, 900)]
total, true = 0, [0]*len(range_list)
for exp in range(1, 6):
    result_dict = parse_ph_results(exp)
    plid_pred = parse_result(exp)
    #infor: source_lab,pred_num,lab_pred,score,check
    for plid, infor in result_dict.items():
        source = infor[0]
        labs = plid_pred[plid]
        if (source in labs) and len(labs) > 1:
            total += 1
            index = labs.index(source)
            for item in range_list:
                if index+1 in range(item[0], item[1]):
                    true[range_list.index(item)] += 1
yaxis = np.asarray(true)/np.asarray([total]*len(range_list))*100
plt.figure(figsize=(8, 8))
barWidth = 1
pos_label = ["1", "2", "3", "4", "5-10", "10-20", "20-30", "30-40", ">40"]
r1 = list(range(len(pos_label)))
# Make the plot
plt.bar(r1, yaxis, color='white', width=barWidth, edgecolor='black')
# Add xticks on the middle of the group bars
plt.xlabel("Ranking of the true source lab", fontsize=18)
plt.xticks([r for r in r1], pos_label, fontsize=14)
plt.yticks(fontsize=14)
plt.ylabel('Percentage(%) plasmids', fontsize=18)
plt.tight_layout() 
plt.savefig('%sfigures/correct_mode_confidence.png'%address, dpi=300, bbox_inches='tight')
plt.show()
#
#Jaccard distance & number of plid
#overlap wrong prediction
def parse_cnn_infor(exp):
    # cnn_lab: {lab: number of correct prediction}
    # cnn_right: [correctly predicted lab]
    cnn_lab, cnn_right = {}, []
    file1 = open("%sCNN/CNN_prediction_%i.txt"%(address, exp))
    for line in file1:
        if "Ranking in top" in line:
            continue
        else:
            temp = line.rstrip().split("\t")
            lab = temp[0].split("(")[0]
            cnn_lab[lab] = int(temp[0].split("(")[1][:-2])
            for item in temp[1:]:
                plasmid = item.split("(")[0]
                rank = int(item.split("(")[1][:-1])
                if rank == 1:
                    cnn_right.append(plasmid)
    return cnn_lab, cnn_right
#parse key: value1  value2  ...
def lab_plid_metadata(file):
    file7 = open("%s"%file)
    lab_plid = {}
    for line in file7:
        temp = line.rstrip().split(":\t")
        lab = temp[0]
        plids = list(filter(None, temp[1].split("\t")))
        lab_plid[lab] = plids
    return lab_plid
cnn_lab_wrong, ph_lab_wrong = defaultdict(int), defaultdict(int)
cnn_all_wrong_lab, ph_all_wrong_lab = [], []
for exp in range(1, 6):
    cnn_lab, cnn_right = parse_cnn_infor(exp)
    # plid : [source_lab,pred_num,lab_pred,score,alig,check]
    result_dict = parse_ph_results(exp)
    # CNN: all plasmids predicted wrong in single experiment
    for lab, num in cnn_lab.items():
        if int(num) == 0:
            cnn_lab_wrong[lab] += 1
    # PlasmidHawk
    lablist = set(cnn_lab.keys())
    for plid, infor in result_dict.items():
        check = infor[-1]
        source = infor[0]
        if (source in lablist) and (check == "True"):
            lablist.remove(source)
    # PlasmidHawk: all plasmids predicted wrong in single experiment
    for lab in lablist:
        ph_lab_wrong[lab] += 1
#check if a lab's plasmids are predicted wrong in five exp. 
for lab, num in cnn_lab_wrong.items():
    if num == 5:
        cnn_all_wrong_lab.append(lab)
for lab, num in ph_lab_wrong.items():
    if num == 5:
        ph_all_wrong_lab.append(lab)
# PH wrong labs: phd_only
ph_only = [x for x in ph_all_wrong_lab if x not in cnn_all_wrong_lab]
# CNN wrongg labs: cnn_only
cnn_only = [x for x in cnn_all_wrong_lab if x not in ph_all_wrong_lab]
# all wrong labs: all_wrong
all_wrong = [x for x in ph_all_wrong_lab if x in cnn_all_wrong_lab]
print("Labs only PlasmidHawk totally predict wrong", ph_only)
print("Labs both PH and CNN totally predict wrong", all_wrong)
#lab_plid: {lab:[plid1,plid2]}
file7 = "%slab_plasmids_geq10.text"%address
lab_plid = lab_plid_metadata(file7)
file6 = "%sneighbor_jd_%ilab.txt"%(address, thred)
lab_jd = parse_one_to_one(file6, False)
# max. number of plid 2,717
thred = 895
data, colors = [], []
for lab, num_plid in lab_plid.items():
    if len(num_plid) <= plid_thred:        
        if lab in ph_only:
            color = "red"    
        elif lab in all_wrong:
            color = "blue"  
        elif lab in cnn_only:
            color = "springgreen"
        else:
            color = "white"
        colors.append(color) 
        data.append((len(num_plid), float(lab_jd[lab]), color)) 
#blue, red, springgreen, white
data.sort(key=lambda x: x[2])
bothw = data[:len(all_wrong)]
phw = data[len(all_wrong):(len(all_wrong)+len(ph_only))]
cnnw = data[(len(all_wrong)+len(ph_only)):(len(all_wrong)+len(ph_only)+len(cnn_only))]
partial = data[(len(all_wrong)+len(ph_only)+len(cnn_only)):]
group_data = [partial, cnnw, phw, bothw]
colors = ["Both Partially Right", "Only CNN Wrong", "Only PH Wrong", "Both Wrong"]
fig, ax = plt.subplots()
for xy, color_label in zip(group_data, colors):
    x, y = [], []
    for item in xy:
        x.append(item[1])
        y.append(item[0])
    color = xy[0][2]
    ax.plot(x, y, 'o', color=color, markeredgecolor="black", label=color_label, picker=True)
plt.legend(loc="upper right")
plt.ylabel("Number of Plasmids", fontsize=16)
plt.xticks(fontsize=12)
plt.xlabel("Averaged Lab Jaccard Distances", fontsize=16)
plt.yticks(fontsize=12)
plt.savefig('%sfigures/neighboring_jd_%i.png'%(address, thred), dpi=300, bbox_inches='tight')
plt.show()
#signal fragments
range_list = [(1, 2), (2, 3), (3, 4), (4, 5), (5, 10), (10, 20), (20, 30), (30, 40), (40, 900)]
sig_frag = [0]*len(range_list)
total = 0 
for exp in range(1, 6):
    #infor [source_lab,pred_num,lab_pred,score,ailgnment, check]   
    result_dict = parse_ph_results(exp)
    for plasmid, infor in result_dict.items():
        plid = plasmid.split("_")[0]
        check = infor[-1]            
        if check == "True":
            total += 1
            alignment = infor[-2]
            # get signal fragment
            min_num = 900
            for alig in alignment:
                if len(alig) >= 1:
                    num = int(alig.split(";")[1])
                    if num < min_num:
                        min_num = num
            for item in range_list:
                if min_num in range(item[0], item[1]):
                    sig_frag[range_list.index(item)] += 1
yaxis = np.asarray(sig_frag)/np.asarray([total/100]*len(sig_frag))
#
plt.figure(figsize=(8, 5))
barWidth = 1
pos_label = ["1", "2", "3", "4", "5-10", "10-20", "20-30", "30-40", " >40"]
r1 = list(range(len(pos_label)))
print(yaxis)
# Make the plot
plt.bar(r1, yaxis, color='white', width=barWidth, edgecolor='black')
# Add xticks on the middle of the group bars
plt.xlabel("Number of Labs Annotated with the Signal Fragment", fontsize=18)
plt.xticks([r for r in r1], pos_label, fontsize=14)
plt.yticks(fontsize=14)
plt.ylabel('Percentage (%)', fontsize=18)
plt.tight_layout() 
plt.savefig('%sfigures/correct_plid_signal_frag_distribution.png'%address, dpi=300, bbox_inches='tight')
plt.show()
# Fig. SX
#jaccard distance & prediction accuracy 
def count_dict_value(dictionary):
    value_count = defaultdict(int)
    for key, values in dictionary.items():
        for val in values:
            value_count[val] += 1
    return value_count
def parse_lab_annotation(filename):
    file9 = open(filename)
    lab_annotation_frags = {}
    next(file9)
    for line in file9:
        temp = line.rstrip().split("\t")
        lab = temp[0]
        frags = temp[1:]
        lab_annotation_frags[lab] = []
        for index in range(len(frags)):
            if frags[index] != "0":
                lab_annotation_frags[lab].append("frag_%i"%index)
    return lab_annotation_frags
def accuracy_signal_fraction():
    total, ph_plid_right, cnn_plid_right, target_lab = [0]*9, [0]*9, [0]*9, [0]*9
    filename = "%sneighbor_jd_895lab.txt"%address
    lab_jd = parse_one_to_one(filename, False)
    for lab, jd in lab_jd.items():
        index = round((float(jd) -0.82)/0.02)
        target_lab[index] += 1
    for exp in range(1, 6):
        if exp == 1:
            filename = "%sPlasmidHawk/train%i_pangenome_unaligned_seeded_lab.tsv"%(address, exp)
        else:
            filename = "%sPlasmidHawk/train%i_pangenome_seeded_lab.tsv"%(address, exp)
        #phd
        #infor [source_lab,pred_num,lab_pred,score,check]   
        result_dict = parse_ph_results(exp)
        plid_set = set()
        check_plid = set()
        for plasmid, infor in result_dict.items():
            plid = plasmid.split("_")[0]
            source = infor[0]
            check = infor[-1]            
            if plid not in plid_set:
                jd = float(lab_jd[source])
                index = round((jd -0.82)/0.02)
                total[index] += 1
                if check == "True":
                    ph_plid_right[index] += 1
                if (index == 8) and (check != "True"):
                    check_plid.add(plid)
                plid_set.add(plid)
        #cnn
        file1 = open("%sCNN/CNN_prediction_%i.txt"%(address, exp))
        for line in file1:
            if "Ranking in top" in line:
                continue
            else:
                temp = line.rstrip().split("\t")
                lab = temp[0].split("(")[0]
                for item in temp[1:]:
                    plasmid = item.split("(")[0]
                    rank = int(item.split("(")[1][:-1])
                    if rank == 1:
                        jd = float(lab_jd[lab])
                        index = round((jd -0.82)/0.02)
                        cnn_plid_right[index] += 1
                        #if plasmid in check_plid:
                        #    print(lab,plasmid,lab_jd[lab])
    phd_acc = np.asarray(ph_plid_right)/np.asarray(total)*100
    cnn_acc = np.asarray(cnn_plid_right)/np.asarray(total)*100
    print(phd_acc, cnn_acc, total, target_lab)
    return phd_acc, cnn_acc, target_lab
phd_acc, cnn_acc, target_lab = accuracy_signal_fraction()
plt.figure(figsize=(12, 5))
barWidth = 0.4
pos_label = ["0.82-0.84", "0.84-0.86", "0.86-0.88",\
             "0.88-0.90", "0.90-0.92", "0.92-0.94",\
             "0.94-0.96", "0.96-0.98", "0.98-1.00"]
r1 = list(range(len(pos_label)))
r2 = [x + barWidth/2 for x in r1]
r3 = [x - barWidth/2 for x in r1]
# Make the plot
plt.bar(r2, cnn_acc, color='green', width=barWidth, edgecolor='black', label="CNN")
plt.bar(r3, phd_acc, color='orange', width=barWidth, edgecolor='black', label="PlasmidHawk")
# Add xticks on the middle of the group bars
plt.xlabel('Averaged Lab Jaccard Distances', fontweight='bold', fontsize=18)
plt.xticks([r for r in r1], pos_label, fontsize=14)
plt.yticks(fontsize=14)
plt.ylabel('Accuracy (%)', fontweight='bold', fontsize=18)
plt.tight_layout() 
# Create legend & Show graphic
plt.legend(loc='lower left', bbox_to_anchor=(0.0, 1.01), ncol=3, \
            borderaxespad=0, frameon=False, fontsize=16)
plt.savefig('%sfigures/avg_jd_accuracy.png'%address, dpi=300, bbox_inches='tight')
plt.show()
# Fig. SX
# jaccard distance & number of fragments
filename = "%sneighbor_jd_895lab.txt"%address
lab_jd = parse_one_to_one(filename, False)
filename1 = "%slab_frag_num.txt"%address
lab_frag = parse_one_to_one(filename1, False)
target_lab = set()
for exp in range(1, 6):
    if exp == 1:
        filename = "%sPlasmidHawk/train%i_pangenome_unaligned_seeded_lab.tsv"%(address, exp)
    else:
        filename = "%sPlasmidHawk/train%i_pangenome_seeded_lab.tsv"%(address, exp)
    result_dict = parse_ph_results(exp)
    plid_set = set()
    check_plid = set()
    for plasmid, infor in result_dict.items():
        plid = plasmid.split("_")[0]
        source = infor[0]
        check = infor[-1]            
        if plid not in plid_set:
            jd = float(lab_jd[source])
            index = round((jd -0.82)/0.02)
            if check != "True":
                check_plid.add(plid)
            plid_set.add(plid)
    #cnn
    file1 = open("%sCNN/CNN_prediction_%i.txt"%(address, exp))
    for line in file1:
        if "Ranking in top" in line:
            continue
        else:
            temp = line.rstrip().split("\t")
            lab = temp[0].split("(")[0]
            for item in temp[1:]:
                plasmid = item.split("(")[0]
                rank = int(item.split("(")[1][:-1])
                if rank == 1:
                    jd = float(lab_jd[lab])
                    index = round((jd -0.82)/0.02)
                    if plasmid in check_plid:
                        target_lab.add(lab)
x, y, colors = [], [], []
for lab, jd in lab_jd.items():
    x.append(float(jd))
    y.append(int(lab_frag[lab]))
    if lab in target_lab:
        colors.append(0)
    else:
        colors.append(1)
plt.figure()  
fig, ax = plt.subplots()
fig.set_size_inches(8, 8)
#plt.grid(color='lightgrey', linestyle='-', linewidth=1)
pallete = ["red", "white"]
scatter = ax.scatter(x, y, c=np.array(colors), edgecolors="black", cmap=ListedColormap(pallete))
plt.xlabel("Averaged Lab Jaccard Distance", fontsize=20)
plt.ylabel("Number of Fragments", fontsize=20)
handles1, labels1 = scatter.legend_elements(num=len(pallete))
labels1 = ["W", "R"]
legend1 = ax.legend(handles1, labels1, loc="upper left", \
                    title="Vector Type", borderpad=0.5, prop={"size":14}, title_fontsize=13)
ax.add_artist(legend1)
plt.tick_params(axis='x', labelsize=14)
plt.tick_params(axis='y', labelsize=14)
#ax.set_facecolor("white")
plt.savefig('%sfigures/JD_frag_num.png'%(address), bbox_inches='tight', dpi=300)
plt.show()