import os
import argparse
import csv
from pathlib import Path
from collections import defaultdict, Counter


def annotate(frag_metadata, plasmid_metadata, output_name):
    with open(frag_metadata) as frag_handle, open(plasmid_metadata) as plasmid_handle, open(output_name, 'w') as lab_output_handle:
        frag_reader = csv.DictReader(frag_handle, delimiter='\t')
        plasmid_reader = csv.reader(plasmid_handle, delimiter='\t')
        lab_to_plasmids = defaultdict(set)
        plasmid_to_frags = defaultdict(set)
        frags_seen = set()

        for row in frag_reader:
            plasmid_id = row["Query seq"].split('_')[0]
            plasmid_to_frags[plasmid_id].add(row["Frag seq"])
            frags_seen.add(row["Frag seq"])
        
        for row in plasmid_reader:
            lab_to_plasmids[row[0]].update({pid for pid in row[1:] if pid.strip() != ""})

        lab_output_writer = csv.DictWriter(lab_output_handle, delimiter='\t', fieldnames=["Lab name"] + sorted(frags_seen, key=lambda x: int(x.split("_")[-1])))
        lab_output_writer.writeheader()
        for lab, plasmid_ids in lab_to_plasmids.items():
            row = defaultdict(int)
            row.update({"Lab name": lab})
            row.update({frag_name: 0 for frag_name in frags_seen})
            plasmids = []
            for plasmid_id in plasmid_ids:
                plasmids.extend(plasmid_to_frags[plasmid_id])
            row.update(Counter(plasmids))
            lab_output_writer.writerow(row)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("frag_metadata", metavar='frag-metadata', type=str,
                        help="The TSV metadata generated from plaster")
    parser.add_argument("plasmid_metadata", metavar='plasmid-metadata', type=str,
                        help="File containing information on which labs ordered which plasmids")
    parser.add_argument("-o", "--output", default=None, 
                        help="output file prefix")
    args = parser.parse_args()

    if not args.output:
        args.output = Path(args.frag_metadata).stem
    output_name = args.output + "_lab.tsv"
    annotate(args.frag_metadata, args.plasmid_metadata, output_name)


#run main function
main()


