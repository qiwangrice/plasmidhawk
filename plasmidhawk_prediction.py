import os
import argparse
import math
import csv
from pathlib import Path
from collections import defaultdict
import logging
import subprocess
from tqdm import tqdm

def get_logger(logname, loglevel=logging.INFO):
    VERBOSITY = loglevel
    logger = logging.getLogger(logname)
    logger.setLevel(VERBOSITY)
    ch = logging.StreamHandler()
    ch.setLevel(VERBOSITY)
    formatter = logging.Formatter(
        '%(asctime)s - %(name)s - %(levelname)s - %(message)s',
        "%Y-%m-%d %H:%M:%S")
    ch.setFormatter(formatter)
    logger.addHandler(ch)
    return logger

def run_command(command, logger):
   logger.debug(command)
   p = subprocess.Popen(command, shell=True, stdin=None, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
   fstdout,fstderr = p.communicate()
   rc = p.returncode

   fstdout = fstdout.decode("utf-8")
   fstderr = fstderr.decode("utf-8")
   if rc != 0:
      logger.critical("""The following command failed:
      >>$ {}
      
      STDOUT:
      {}
      
      STDERR:
      {}""".format(command, fstdout, fstderr))
    
   else:
      logger.debug(fstdout)
      logger.debug(fstderr)

# prediction
class prediction_function():
    def __init__(self, query_files, ref, annotation, align_identity, thread, output_file, logger):
        self.annotation = annotation
        self.query = query_files
        self.ref = ref
        self.identity = align_identity
        self.thread = thread
        self.output_name = output_file
        self.logger = logger
        
    #alignment
    def dnadiff(self):
        for filename in tqdm(self.query):
            temp_prefix = os.path.join("debug", Path(filename).stem)
            run_command(
                "nucmer -t %i --maxmatch --mincluster 50 %s %s -p %s.query" %(self.thread, self.ref, filename, temp_prefix),
                self.logger)
            deltaname = "%s.query.delta"%temp_prefix
            run_command("delta-filter -i %i %s > %s.delta-filter" %(self.identity, deltaname, deltaname),
                self.logger)
            deltafilter = "%s.delta-filter"%deltaname
            run_command("dnadiff -d %s -p %s" %(deltafilter, deltaname), self.logger)
    # ann_dict  {(frag1_start_position,frag1_end_position) : [(lab1,no of pl),(lab2,no of pl) ...]}
    # pan_genome_pos_list [(start1,end1),(start2,end2),..,]
    # lab_frag {lab1: no of fragment in pan-genome }
    def read_annotation(self):
        with open(self.annotation) as annotation_handle:
            annotation_reader = csv.DictReader(annotation_handle, delimiter='\t')
            ann_dict = defaultdict(list)
            lab_total_frag = defaultdict(int) # only used in score_mode
            for row in annotation_reader:
                for frag_name in row:
                    if frag_name == "Lab name" or int(row[frag_name]) == 0:
                        continue
                    ann_dict[frag_name].append((row["Lab name"], int(row[frag_name])))
                    lab_total_frag[row["Lab name"]] += int(row[frag_name])
            return ann_dict, lab_total_frag

    # get query  sequence aligned pan-genome fragments
    # {(query_file_name,query_plasmid):[frag1,frag2]}
    def get_align_frag(self):
        align_frag_dict = {}
        for filename in self.query:
            temp_prefix = os.path.join("debug", Path(filename).stem)
            deltaname = "%s.query.delta"%temp_prefix
            aligned_frags = set()
            print("%s.query.delta"%temp_prefix)
            with open("%s.1coords"%deltaname) as coords:
                coords_reader = csv.DictReader(coords, fieldnames=["S1", "E1", "S2", "E2", "LEN1", "LEN2", "%ID", "1?","2?","3?","4?", "Seq1", "Seq2"], delimiter='\t')
                for row in coords_reader:
                    print(row)
                    aligned_frags.add(row["Seq1"])
                query_name = row["Seq2"]
            align_frag_dict[(filename, query_name)] = aligned_frags
        return align_frag_dict

    # max mode prediction
    def predict_lab_max(self, align_frag_dict, ann_dict):
        prediction_summary = {}
        score_summary = {}
        prediction_analysis = {}
        for query, frag_ids in align_frag_dict.items():
            prediction = []
            prediction_alig_frag = {}
            lab_score = defaultdict(list)
            for frag_id in frag_ids:
                if frag_id in ann_dict.keys():
                    labs = [l[0] for l in ann_dict[frag_id] if l[1] > 0] # labs: [(lab1, no of pl),(lab2, no of pl),...]
                    for lab_name in labs:
                        lab_score[lab_name].append(frag_id)

            # labs aligned to most no. of the fragments
            if len(lab_score) == 0:
                max_score = 0
            else:
                max_score = max(len(val) for val in lab_score.values())
            for lab, score in lab_score.items():
                if len(score) >= max_score:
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
        for query, frag_ids in align_frag_dict.items():
            prediction = []
            prediction_alig_frag = {}
            lab_score = defaultdict(list)
            print(frag_ids)
            for frag_id in frag_ids:
                if frag_id in ann_dict.keys():
                    labs = [l[0] for l in ann_dict[frag_id] if l[1] > 0] # labs: [(lab1, no of pl),(lab2, no of pl),...]
                    for lab_name in labs:
                        lab_score[lab_name].append(frag_id)
            # lab_score: lab:[alig_frag1,alig_frag2,..,]
            # labs aligned to most no. of the fragments
            #sorted_lab_score_list: [lab1,lab2,..,labn] #based on number of aligned fragments
            sorted_lab_score_list = sorted(lab_score, key=lambda k: len(lab_score[k]), reverse=True)
            lab_level = defaultdict(list)
            if len(lab_score) == 0:
                max_score = 0
            else:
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
        for query, frag_ids in align_frag_dict.items():
            prediction = []
            lab_score = defaultdict(list)
            for frag_id in frag_ids:
                if frag_id in ann_dict.keys():
                    labs = [l[0] for l in ann_dict[frag_id] if l[1] > 0] # labs: [(lab1, no of pl),(lab2, no of pl),...]
                    for lab_name in labs:
                        lab_score[lab_name].append(frag_id)
            # labs aligned to most no. of the fragments
            if len(lab_score) == 0:
                max_score = 0
            else:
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


def parse_input_files(input_file_txt):
    ret = []
    with open(input_file_txt) as input_file:
        for line in input_file:
            line = line.strip()
            if len(line) > 0:
                ret.append(line)

    return ret

##########RUN PROGRRAM#########
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", nargs="?", choices=['max', 'supermax', 'correct'], default='max', 
                        help="Choose prediction mode (max, supermax, correct), default max. supermax is max mode, but output top 50 labs")
    parser.add_argument("input_pangenome_fasta", metavar="input-pangenome-fasta", 
                        help="input pan-genome fasta file")
    parser.add_argument("input_pangenome_annotated_meta", metavar="input-pangenome-annotated-meta", 
                        help="Lab ownership metadata file")
    parser.add_argument("input_files", metavar='input-files', type=str, nargs='+',
                        help="a list of input fasta file names. If there is one file and it ends with a non-fasta suffix \
                        it is assumed that this file contains a list of input files separated by a newline")
    parser.add_argument("-o", "--output", 
                        default="test_plasmidhawk_prediction.txt", 
                        help="output lab-of-origin prediction")
    parser.add_argument("-t", "--thread", default=20, type=int,
                        help="Number of threads, default 20")
    parser.add_argument("-d", "--identity", default=0, 
                        help="Minimum alignment identity [0,100], default 0")
    parser.add_argument("-v", "--verbose", action="store_true",
                        help="Print verbose output")
    args = parser.parse_args()

    if len(args.input_files) == 1 and not args.input_files[0].endswith(('.fasta', '.fa', '.fna', '.fnn', '.ffn', '.faa')):
        input_files = parse_input_files(args.input_files[0])
    else:
        input_files = args.input_files

    loglevel = logging.DEBUG if args.verbose else logging.INFO
    logger = get_logger("Plasmidhawk", loglevel=loglevel)
    p = prediction_function(
        input_files, 
        ref=args.input_pangenome_fasta, 
        annotation=args.input_pangenome_annotated_meta, 
        align_identity=args.identity, 
        thread=args.thread, 
        output_file=args.output,
        logger=logger)

    p.dnadiff()
    ann_dict, lab_total_frag = p.read_annotation()
    align_frag_dict = p.get_align_frag()
    if args.mode == "correct":
        prediction_summary, score_summary, prediction_analysis = p.predict_lab_score(align_frag_dict, ann_dict, lab_total_frag)
        p.write_prediction_score(prediction_summary, score_summary, prediction_analysis)
    if args.mode == "max":
        prediction_summary, score_summary, prediction_analysis = p.predict_lab_max(align_frag_dict, ann_dict)
        p.write_prediction_max(prediction_summary, score_summary, prediction_analysis)
    if args.mode == "supermax":
        prediction_summary, score_summary = p.predict_lab_supermax(align_frag_dict, ann_dict)
        p.write_prediction_supermax(prediction_summary, score_summary)
#
main()
