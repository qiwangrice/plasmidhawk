import matplotlib.pyplot as plt
import numpy as np
import seaborn as sns
from sklearn.decomposition import PCA
#STEP1 Load data & data pre-process
#load jaccard distance
jd_matrix = np.loadtxt('nbj_tree_grid_geq10_compared_to_geq10pangenome.text', \
                       skiprows=2, delimiter='\t', usecols=range(2, 895)) # remove Abelson J
#get head line (list of labs)
file0 = open("nbj_tree_grid_geq10_compared_to_geq10pangenome.text")
i = 0
for line in file0:
    if i == 0:
        lab_list = line.rstrip().split("\t")[2:]
        i += 1
    else:
        break
# lab_host metadata
file1 = open("lab_host.txt")
lab_type = {}
lab_percentage = {}
host_color = {"mammalian":0, "yeast":1, "bacteria":2, "NA":3}
next(file1)
for line in file1:
    temp = line.rstrip().split("\t")
    lab = temp[0][:-1]
    vector_type = temp[-2]
    percentage = temp[-1]
    lab_type[lab] = host_color[vector_type]
    lab_percentage[lab] = float(percentage)
#Fig2b : x,y
file2 = open("lab_right_score_not_zero_avgjd_geq10.txt")
jaccard_dist = [] #jd
lab_score = [] #score
next(f2)
for line in file2:
    temp = line.rstrip().split("\t")
    lab = temp[0]
    #print(lab)
    if lab in lab_type.keys():
        lab_score.append(float(temp[1]))
        jaccard_dist.append(float(temp[2]))
#Fig2c : dot color/size
colors = []
lab_size = []
for lab in lab_list:
    if lab in lab_type.keys():
        colors.append(lab_type[lab])
        lab_size.append(lab_percentage[lab])
    else:
        colors.append(3)
        lab_size.append(100)

#STEP2: plot
#Fig 2b regression line
sns.set_style("whitegrid")
fig, ax = plt.subplots()
fig.set_size_inches(10, 12)
sns.set(font_scale=1.5)
plt.xlabel("Averaged Lab Jaccard Distance", fontsize=20)
plt.ylabel("Averaged Lab Score", fontsize=20)
sns.regplot(jaccard_dist, lab_score, color="black")
plt.tick_params(axis='x', labelsize=14)
plt.tick_params(axis='y', labelsize=14)
plt.savefig('jd_score_regression.png', bbox_inches='tight', dpi=300)
plt.show()
#Fig 2c PCA
pca = PCA(2)
pca.fit(jd_matrix)
X = np.transpose(pca.components_)
print(pca.components_.shape)
print(pca.explained_variance_)
plt.figure()
fig, ax = plt.subplots(figsize=(15, 10))
sns.set_style("whitegrid")
scatter = ax.scatter(X[:, 0], X[:, 1],
                     c=np.asarray(colors), s=lab_size, \
                     cmap=mcolors.ListedColormap(["red", "blue", "green", "black"]))
plt.tick_params(labelsize=16)
plt.xlabel('PC1', fontsize=16)
plt.ylabel('PC2', fontsize=16)
legend1 = ax.legend(*scatter.legend_elements(num=4),
                    loc="lower left", title="Vector Type", \
                    borderpad=0.5, prop={"size":12}, title_fontsize=13)
ax.add_artist(legend1)
handles, labels = scatter.legend_elements(prop="sizes", alpha=0.6)
legend2 = ax.legend(handles, labels, loc="upper right", \
                    title="Percentage", prop={"size":12}, title_fontsize=13)
plt.savefig('pca_vector_type_geq10.png', bbox_inches='tight', dpi=300)
plt.show()
#Fig 2d Colored Regression
plt.figure()
fig, ax = plt.subplots()
fig.set_size_inches(10, 12)
plt.grid(color='lightgrey', linestyle='-', linewidth=1)
scatter = ax.scatter(jaccard_dist, lab_score, c=np.array(colors), s=lab_size, \
                     cmap=mcolors.ListedColormap(["red", "blue", "green", "black"]))
plt.xlabel("Averaged Lab Jaccard Distance", fontsize=20)
plt.ylabel("Averaged Lab Score", fontsize=20)
legend1 = ax.legend(*scatter.legend_elements(num=4), \
                    loc="lower left", title="Vector Type", \
                    borderpad=0.5, prop={"size":12}, title_fontsize=13)
ax.add_artist(legend1)
handles, labels = scatter.legend_elements(prop="sizes", alpha=0.6)
legend2 = ax.legend(handles, labels, loc="upper right", \
                    title="Percentage", prop={"size":12}, title_fontsize=13)
plt.tick_params(axis='x', labelsize=14)
plt.tick_params(axis='y', labelsize=14)
plt.savefig('lab_vector_type_geq10.png', bbox_inches='tight', dpi=300)
plt.show()
#Supplementary Figure
#load data
lab_accuracy = {}
#file1 = open("plasmidhawk_prediction_lab_correction_rate.txt")
file1 = open("plasmidhawk_prediction_single_lab_correction_rate.txt")
next(file1)
for line in file1:
    temp = line.rstrip().split("\t")
    lab = temp[0]
    accuracy = float(temp[-1])
    lab_accuracy[lab] = accuracy
file2 = open("lab_right_score_not_zero_avgjd_geq10.txt")
lab_color = []
lab_size = []
lab_marker = []
x = [] #jd
y = [] # sensitivity
next(f2)
for line in file2:
    temp = line.rstrip().split("\t")
    lab = temp[0]
    if lab in lab_accuracy.keys():
        y.append(lab_accuracy[lab])
        x.append(float(temp[2]))
        lab_color.append(lab_type[lab])
        lab_size.append(lab_percentage[lab]*0.8)
#generate figure
plt.figure()
fig, ax = plt.subplots()
fig.set_size_inches(10, 12)
plt.grid(color='lightgrey', linestyle='-', linewidth=1)
scatter = ax.scatter(x, y,
                     c=np.array(lab_color), s=lab_size, \
                     cmap=mcolors.ListedColormap(["red", "blue", "green", "black"]))
plt.xlabel("Averaged Lab Jaccard Distance", fontsize=20)
plt.ylabel("Sensitivity", fontsize=20)
legend1 = ax.legend(*scatter.legend_elements(num=4),
                    loc="lower left", title="Vector Type", borderpad=0.5, \
                    prop={"size":14}, title_fontsize=13,\
                    bbox_to_anchor=(1.01, 0.25), ncol=1, \
                    borderaxespad=0, frameon=False)
ax.add_artist(legend1)
handles, labels = scatter.legend_elements(prop="sizes", alpha=0.6)
legend2 = ax.legend(handles, labels, loc="lower left", title="Percentage", \
                    prop={"size":12}, title_fontsize=13, bbox_to_anchor=(1.01, 0), \
                    ncol=1, borderaxespad=0, frameon=False)
plt.tick_params(axis='x', labelsize=14)
plt.tick_params(axis='y', labelsize=14)
ax.set_facecolor("white")
plt.savefig('lab_sensitivity_jd_max.png', \
            bbox_inches='tight', dpi=300)
plt.show()
