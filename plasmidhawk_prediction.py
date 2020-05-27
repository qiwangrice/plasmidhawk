import os
import argparse
import math
from collections import defaultdict
# prediction
class prediction_function():
    def __init__(self, query_sequence, ref, annotation, align_identity, thread, output_file):
        self.annotation = annotation
        file1 = open(query_sequence)
        for line in file1:
            query_list = line.split("\t")
        query_list = list(filter(None, query_list))
        self.query = query_list
        self.ref = ref
        self.identity = align_identity
        self.thread = thread
        self.output_name = output_file
    #alignment
    def dnadiff(self):
        for filename in self.query:
            print(filename)
            os.system("./mummer-4.0.0beta2/nucmer -t %i --maxmatch %s %s -p %s.query" \
                      %(self.thread, self.ref, filename, filename))
            deltaname = "%s.query.delta"%filename
            os.system("./mummer-4.0.0beta2/delta-filter -i %i %s > %s.delta-filter" \
                      %(self.identity, deltaname, deltaname))
            deltafilter = "%s.delta-filter"%deltaname
            os.system("./mummer-4.0.0beta2/dnadiff -d %s -p %s" \
                      %(deltafilter, deltaname))
    # ann_dict  {(frag1_start_position,frag1_end_position) : [(lab1,no of pl),(lab2,no of pl) ...]}
    # pan_genome_pos_list [(start1,end1),(start2,end2),..,]
    # lab_frag {lab1: no of fragment in pan-genome }
    def read_annotation(self):
        file2 = open(self.annotation)
        ann_dict = {}
        pan_genome_pos_list = []
        lab_total_frag = {} # only used in score_mode
        for line in file2:
            if line[1] == "(":
                entry = line.split(", ")
                id = (int(entry[0][2:]), int(entry[1][:-2]))
                pan_genome_pos_list.append(id)
                lst = []
            else:
                entry = line.rstrip().split("; ")
                for item in entry:
                    # item (lab, no of pl)
                    if item != "":
                        lst.append(item)
                        lab_name = item.split(",")[0][2:-1]
                        if lab_name in lab_total_frag.keys():
                            lab_total_frag[lab_name] += 1
                        else:
                            lab_total_frag[lab_name] = 1
                ann_dict[id] = lst
        return ann_dict, pan_genome_pos_list, lab_total_frag
    # get query  sequence aligned pan-genome fragments
    # {(query_file_name,query_plasmid):[frag1,frag2]}
    def get_align_frag(self, pan_genome_pos_list):
        name_dict = {"pAAV-minCMV-mCherry":"27970", "pCMV5B-TGFbeta":"11763", "pMJ922":"78312", \
                "pSYC-181":"31566", "pMJ923":"78313", "pRSF-KpDcr1":"32022"}
        align_frag_dict = {}
        for filename in self.query:
            deltaname = "%s.align.delta"%filename
            #3.a get query sequence alignment positions at pan-genome
            align_pos = []
            with open("%s.1coords"%deltaname) as file3:
                for line in file3:
                    entry = line.split()
                    if float(entry[10]) > 0.5:
                        # make sure start position is smaller than end position
                        if int(entry[0]) < int(entry[1]):
                            new_pos = (int(entry[0]), int(entry[1]))
                        else:
                            new_pos = (int(entry[1]), int(entry[0]))
                        align_pos.append(new_pos)
                    idname = entry[-1]
            if idname in name_dict.keys():
                idname = name_dict[idname]
            #3.b get overlapping fragments in the pan-genome, which align to the query sequence
            frag_pos = set()
            for idx1 in align_pos:
                for idx2 in pan_genome_pos_list:
                    # aligned plasmids start pos < pan-genome fragment end position &
                    # aligned plasmids end pos > pan-genome fragment start position
                    if (idx1[1] >= idx2[0]) and (idx1[0] <= idx2[1]):
                        frag_pos.add(idx2)
            # sort the tuples based on the first element
            aligned_frag_pos = list(frag_pos)
            aligned_frag_pos.sort()
            align_frag_dict[(filename, idname)] = aligned_frag_pos
        return align_frag_dict
    # max mode prediction
    def predict_lab_max(self, align_frag_dict, ann_dict):
        prediction_summary = {}
        score_summary = {}
        prediction_analysis = {}
        for query, frag_pos in align_frag_dict.items():
            prediction = []
            prediction_alig_frag = {}
            lab_score = {}
            for frag in frag_pos:
                if frag in ann_dict.keys():
                    labs = ann_dict[frag] # labs: [(lab1, no of pl),(lab2, no of pl),...]
                    for item in labs:
                        lab_id = item.split(",")[0][2:-1]
                        if lab_id in lab_score.keys():
                            lab_score[lab_id].append(frag)
                        else:
                            lab_score[lab_id] = [frag]
            # labs aligned to most no. of the fragments
            max_score = max(len(val) for val in lab_score.values())
            for lab, score in lab_score.items():
                if len(score) == max_score:
                    prediction.append(lab)
                    prediction_alig_frag[lab] = lab_score[lab]
            prediction_summary[query] = prediction # list of predicted labs
            prediction_analysis[query] = prediction_alig_frag # dictionary lab:[frag1,frag2]
            score_summary[query] = max_score # integer, number of fragments
        return prediction_summary, score_summary, prediction_analysis
    
    def predict_lab_supermax(self, align_frag_dict, ann_dict):
        prediction_summary = {}
        score_summary = {}
        prediction_analysis = {}
        for query, frag_pos in align_frag_dict.items():
            prediction = []
            prediction_alig_frag = {}
            lab_score = {}
            for frag in frag_pos:
                if frag in ann_dict.keys():
                    labs = ann_dict[frag] # labs: [(lab1, no of pl),(lab2, no of pl),...]
                    for item in labs:
                        lab_id = item.split(",")[0][2:-1]
                        if lab_id in lab_score.keys():
                            lab_score[lab_id].append(frag)
                        else:
                            lab_score[lab_id] = [frag]
            # lab_score: lab:[alig_frag1,alig_frag2,..,]
            # labs aligned to most no. of the fragments
            #sorted_lab_score_list: [lab1,lab2,..,labn] #based on number of aligned fragments
            sorted_lab_score_list = sorted(lab_score, key=lambda k: len(lab_score[k]), reverse=True)
            lab_level = defaultdict(list)
            max_score = max(len(val) for val in lab_score.values())
            for lab, score in lab_score.items():
                lab_level[len(score)].append(lab)
            
            prediction = {}
            total_lab = 0 
            for alig_frag in sorted(lab_level.keys(),reverse=True):
                total_lab += len(lab_level[alig_frag]) # number of labs in this level
                if total_lab <=50:
                    prediction[alig_frag] = lab_level[alig_frag] # no. of aligned fragment: [lab1,lab2,..,]
            prediction_summary[query] = prediction # list of predicted labs
            score_summary[query] = max_score # integer, number of fragments
        return prediction_summary, score_summary
    
    # lab score mode prediction
    def predict_lab_score(self, align_frag_dict, ann_dict, lab_total_frag):
        prediction_summary = {}
        score_summary = {}
        prediction_analysis = {}
        for query, frag_pos in align_frag_dict.items():
            prediction = []
            lab_score = {} # {lab1: [frag1,frag2...]}
            for frag in frag_pos:
                if frag in ann_dict.keys():
                    #ann_dict  {(frag1_start_position,frag1_end_position) : [(lab1,no of pl),(lab2,no of pl) ...]}
                    labs = ann_dict[frag] # labs: [(lab1, no of pl),(lab2, no of pl),...]
                    for item in labs:
                        lab_id = item.split(",")[0][2:-1]
                        pl_number = item.split(",")[1][:-1]
                        print(lab_id, pl_number)
                        if lab_id in lab_score.keys():
                            lab_score[lab_id].append(frag)
                        else:
                            lab_score[lab_id] = [frag]
            # labs aligned to most no. of the fragments
            max_score = max(len(val) for val in lab_score.values())
            for lab, score in lab_score.items():
                if len(score) == max_score:
                    prediction.append(lab)
            lab_weight = {}
            lab_frag_weight = {}
            for pred in prediction:
                total_lab_score = 0
                frag_weight_dict = {}
                num_frag_lab = lab_total_frag[pred] # total number of fragments lab p has in the pan-genome
                aligned_frag = lab_score[pred] # [frag1,frag2...,] fragments lab p aligned to
                for frag in aligned_frag:
                    num_lab_frag = len(ann_dict[frag]) #number of labs have frag j in the pan-genome
                    frag_weight_dict[frag] = num_lab_frag
                    # weight = freq of lab i in frag j / backgroud_freq
                    # background_freq = num_frag_lab/total_number_frag_pan_genome
                    # total_number_frag_pan_genome is constant
                    weight = - math.log10(1/(num_frag_lab*num_lab_frag))
                    total_lab_score += weight
                lab_weight[pred] = total_lab_score
                sorted_frag_weight_dict = sorted(frag_weight_dict.items(), key=lambda kv: kv[1])
                lab_frag_weight[pred] = sorted_frag_weight_dict[:5] # top 5 fragments which least number of labs have
            sorted_lab_weight = sorted(lab_weight.items(), key=lambda kv: kv[1])
            max_weight = sorted_lab_weight[0][1]    
            prediction_summary[query] = sorted_lab_weight # list of predicted labs
            prediction_analysis[query] = lab_frag_weight # dictionary {lab: {frag1: lab_pl_freq1}}
            score_summary[query] = max_weight # integer, number of fragments
        return prediction_summary, score_summary, prediction_analysis
    # write document (max mode)
    def write_prediction_max(self, prediction_summary, score_summary, prediction_analysis):
        with open(self.output_name, "w") as handle:
            for query in sorted(prediction_summary.keys()):
                labs = sorted(prediction_summary[query])
                lab_analysis = prediction_analysis[query] #dict {frag1: lab_pl_freq1}
                handle.write(">"+str(query[0]) + "_" + str(query[1]) + \
                             "_" + str(score_summary[query])+"\n")
                for lab in labs:
                    handle.write(lab+":"+"\t")
                    frags = lab_analysis[lab] # {frag1: lab_pl_freq1}
                    for fitem in frags:
                        handle.write(str(fitem)+"\t")
                    handle.write("\n")
    # write document (lab score prediction )
    def write_prediction_score(self, prediction_summary, score_summary, prediction_analysis):
        with open(self.output_name, "w") as handle:
            for query in sorted(prediction_summary.keys()):
                labs = prediction_summary[query] # (lab, lab_score)
                lab_analysis = prediction_analysis[query] # {lab: [(frag1, lab_pl_freq1)]}
                handle.write(">"+str(query[0])+"_"+str(query[1]) + \
                             "_"+str(score_summary[query])+"\n")
                for lab in labs:
                    handle.write(str(lab[0])+":"+"\t"+str(lab[1])+"\t")
                    frags = lab_analysis[lab[0]]
                    for info in frags:
                        #infor[0]: fragment, info[1]: lab number
                        handle.write(str(info[0])+";"+str(info[1])+"\t")
                    handle.write("\n")
    # write document (lab score prediction )
    def write_prediction_supermax(self, prediction_summary, score_summary):
        with open(self.output_name, "w") as handle:
            for query in sorted(prediction_summary.keys()):
                lab_level = prediction_summary[query] 
                # lab_level: {number_aligned_frag: [level1_lab1, level1_lab2],number_aligned_frag2:[level2_lab1,level2_lab2]]
                handle.write(">"+str(query[0])+"_"+str(query[1]) + \
                             "_"+str(score_summary[query])+"\n")
                for num_frag in sorted(lab_level.keys(),reverse = True):
                    handle.write(str(num_frag) + ":" + "\t")
                    labs = lab_level[num_frag]
                    for lab in labs:
                        handle.write(str(lab) + "\t")
                    handle.write("\n")

##########RUN PROGRRAM#########
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", nargs="?", choices=['max', 'supermax', 'correct'], default='max', \
                        help="Choose prediction mode (max, supermax, correct), default max. supermax is max mode, but output top 50 labs")
    parser.add_argument("-i", "--input_file_name", \
                        help="list of comma-separated input query sequence fasta file")
    parser.add_argument("-r", "--input_pan_genome", \
                        help="input pan-genome fasta file")
    parser.add_argument("-m", "--input_annotation", \
                        help="input pan-genome lab annotation")
    parser.add_argument("-o", "--output_file_name", \
                        default="test_plasmidhawk_prediction", \
                        help="output lab-of-origin prediction")
    parser.add_argument("-t", "--thread", default=20, \
                        help="Number of threads, default 20")
    parser.add_argument("-d", "--identity", default=0, \
                        help="Minimum alignment identity [0,100], default 0")
    options = parser.parse_args()
    p = prediction_function(query_sequence=options.input_file_name, ref=options.input_pan_genome, \
                       annotation=options.input_annotation, align_identity=options.identity, \
                       thread=options.thread, output_file=options.output_file_name)
    p.dnadiff()
    ann_dict, pan_genome_pos_list, lab_total_frag = p.read_annotation()
    align_frag_dict = p.get_align_frag(pan_genome_pos_list)
    if options.mode == "correct":
        prediction_summary, score_summary, prediction_analysis = \
        p.predict_lab_score(align_frag_dict, ann_dict, lab_total_frag)
        p.write_prediction_score(prediction_summary, score_summary, prediction_analysis)
    if options.mode == "max":
        prediction_summary, score_summary, prediction_analysis = p.predict_lab_max(align_frag_dict, ann_dict)
        p.write_prediction_max(prediction_summary, score_summary, prediction_analysis)
    if options.mode == "supermax":
        prediction_summary, score_summary = p.predict_lab_supermax(align_frag_dict, ann_dict)
        p.write_prediction_supermax(prediction_summary, score_summary)
#
main()
