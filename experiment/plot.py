import numpy as np
from sklearn.decomposition import PCA
import matplotlib.pyplot as plt
import scipy.cluster.hierarchy as shc
from scipy.cluster.hierarchy import fcluster

# PLOT1: hierarchical clustering dendrogram
a = np.loadtxt('nbj_tree_grid_geq10_compared_to_geq10pangenome.text',
               skiprows=1,delimiter='\t', usecols=range(1,894))

def fancy_dendrogram(*args, **kwargs):
    max_d = kwargs.pop('max_d', None)
    if max_d and 'color_threshold' not in kwargs:
        kwargs['color_threshold'] = max_d
    annotate_above = kwargs.pop('annotate_above', 0)

ddata = shc.dendrogram(*args, **kwargs)

if not kwargs.get('no_plot', False):
    plt.title('Hierarchical Clustering Dendrogram', fontsize=20)
    plt.xlabel('cluster size', fontsize=18)
    plt.ylabel('distance', fontsize=18)
    plt.tick_params(labelsize=18)
    for i, d, c in zip(ddata['icoord'], ddata['dcoord'], ddata['color_list']):
        x = 0.5 * sum(i[1:3])
        y = d[1]
        if y > annotate_above:
            plt.plot(x, y, 'o', c=c)
            plt.annotate("%.3g" % y, (x, y), xytext=(0, -5),
                         textcoords='offset points',
                         va='top', ha='center')
        if max_d:
            plt.axhline(y=max_d, c='k')
return ddata

plt.figure(figsize=(10, 10))
plt.title("Dendrograms")
#dend = shc.dendrogram(shc.linkage(a, method='ward'))
fancy_dendrogram(
                 shc.linkage(a, method='ward'),
                 truncate_mode='lastp',
                 p=12,
                 leaf_rotation=90.,
                 leaf_font_size=15.,
                 show_contracted=True,
                 annotate_above=10,
                 max_d=20,
                 )

plt.savefig('hierarchical_clustering_truncated_geq10.png', dpi=300)
plt.show()


b =  shc.linkage(a, method='ward')
# based on hierarchical clustering, we divided labs into three groups
max_d =3
clusters = fcluster(b, max_d, criterion='maxclust')

#save lab with their cluster number (3 clusters)
h1 =open('nbj_tree_grid_geq10_compared_to_geq10pangenome.text')
handle =open('lab_3clusters_geq10.txt',"w")
i = 0
for line in h1:
    if i == 0:
        lab = line.split("\t")[1:-1]
        i +=1
    else:
        break
list_clusters = list(clusters)
for c in range(len(list_clusters)):
    handle.write(str(lab[c])+"\t"+str(list_clusters[c])+"\n")



#load clustering
f1 =open('lab_3clusters_geq10.txt')
groups = []
for line in f1:
    label = line.split("\t")[1][:-1]
    groups.append(label)
print(len(groups))

colors = []
for i in groups:
    if i == "1":
        colors.append("green")
    elif i == "2":
        colors.append("red")
    elif i == "3":
        colors.append("lightblue")

#PLOT2: PCA plot
pca = PCA(2)
pca.fit(a)
X = np.transpose(pca.components_)
print(pca.components_.shape)
print(pca.explained_variance_)
fig= plt.figure(figsize=(10,10))
for x,color,group in zip(X,colors,groups):
    #print(x.shape)
    
    plt.scatter(x[0],x[1],label=group,c=color)
plt.tick_params(labelsize=16)
plt.xlabel('PC1', fontsize=16)
plt.ylabel('PC2', fontsize=16)
plt.savefig('pca_3clusters_geq10.png', dpi=300)
plt.show()



#PLOT3: PCA plot2: lab score coloring
h1 =open('nbj_tree_grid_geq10_compared_to_geq10pangenome.text')
i = 0
for line in h1:
    if i == 0:
        lab = line.split("\t")[1:-1]
        i +=1
    else:
        break
print(len(lab))

f2 =open('lab_right_score_avgjd_geq10.txt')
zero_labs = {}
for line in f2:
    l2 = line.split("\t")[0]
    label2 = line.split("\t")[1]
    if label2 == "0.0":
        zero_labs[l2] = float(label2)
print(zero_labs)



f1 =open('lab_right_score_not_zero_avgjd_geq10.txt')
score_labs = {}
next(f1)
for line in f1:
    l = line.split("\t")[0]
    label = float(line.split("\t")[1])
    score_labs[l] = label
#print(score_labs)

groups = []
for i in lab:
    # labs being correctly predicted all the time (lab score =0)
    if i in zero_labs:
        groups.append(zero_labs[i])
    # labs being correctly predicted (but lab score not equal to 0)
    elif i in score_labs:
        groups.append(score_labs[i])

# color the lab based on lab score
colors = []
for i in groups:
    if i == 0.0:
        colors.append("orange")
    else:
        if i <= 75:
            colors.append("lightgrey")
        else:
            colors.append("black")


pca = PCA(2)
pca.fit(a)
X = np.transpose(pca.components_)
print(pca.components_.shape)
print(pca.explained_variance_)
fig= plt.figure(figsize=(10,10))
for x,color,group in zip(X,colors,groups):
    plt.scatter(x[0],x[1],label=group,c=color)
plt.tick_params(labelsize=16)
plt.xlabel('PC1', fontsize=16)
plt.ylabel('PC2', fontsize=16)
plt.savefig('pca_score_geq10.png', dpi=300)
plt.show()
