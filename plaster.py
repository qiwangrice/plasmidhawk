#!/usr/bin/env python3
#
#plaster: build linear-based pan-genome quickly
#command line version
import os
import logging
import subprocess
import csv
import sys
import shutil
from pathlib import Path
import tempfile
import argparse
from tqdm import tqdm
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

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
    fstdout, fstderr = p.communicate()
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

def parse_input_files(input_file_txt):
    ret = []
    with open(input_file_txt) as input_file:
        for line in input_file:
            line = line.strip()
            if len(line) > 0:
                ret.append(line)

    return ret


def plaster(filelist, thread, attach_len, attach_id, output_file_name, work_dir, template, logger):
    #sort files based on seq len from long to short. Use file size as proxy for length
    sorted_train_files = sorted(filelist, key=os.path.getsize, reverse=True)
    if not template:
        init_file = sorted_train_files[0]
        pangenome_seq_records = list(SeqIO.parse(init_file, "fasta"))
        for idx, record in enumerate(pangenome_seq_records):
            record.id = "frag_" + str(idx)
    else:
        init_file = template
        pangenome_seq_records = list(SeqIO.parse(init_file, "fasta"))
    frag_idx = len(pangenome_seq_records)

    for record in pangenome_seq_records:
        record.seq = record.seq.upper()
    #loop through all the input fasta file
    with open("{}.tsv".format(output_file_name), 'w') as metadata_handle, tempfile.TemporaryDirectory() as dirpath:
        if work_dir:
            dirpath = work_dir
            Path(work_dir).mkdir(parents=True, exist_ok=True)
        temp_pangenome_name = os.path.join(dirpath, output_file_name + ".fasta")
        with open(temp_pangenome_name, 'w') as temp_pangenome_handle:
            SeqIO.write(pangenome_seq_records, temp_pangenome_handle, "fasta")

        metadata_tsv = csv.DictWriter(metadata_handle, fieldnames=["Query seq", "Query start", "Query end", "Frag seq", "Frag start", "Frag end"], delimiter='\t')
        metadata_tsv.writeheader()
        for filename in tqdm(sorted_train_files):
            #write pangenome file
            logger.debug("Adding {} to pangenome".format(filename))
            #check if file exist in the folder
            if not os.path.isfile(filename):
                logger.error("{} is not a valid filename!".format(filename))
                continue

            # Read new input genome
            new_seq_record = SeqIO.read(filename, "fasta")
            new_seq_record.seq = new_seq_record.seq.upper()
            new_seq_str = str(new_seq_record.seq)

            # Run mummer utilities on input genome
            temp_prefix = os.path.join(dirpath, Path(filename).stem)
            try:
                run_command("nucmer -t %s --maxmatch --mincluster %s %s %s -p %s.nucmer" %(thread, attach_len, temp_pangenome_name, filename, temp_prefix), logger)
                deltaname = "{}.nucmer.delta".format(temp_prefix)
                if attach_id > 0:
                    run_command("delta-filter -i %i %s > %s.delta-filter" %(attach_id, deltaname, deltaname), logger)
                    deltaname = "%s.delta-filter"%deltaname
                run_command("dnadiff -d %s -p %s" %(deltaname, deltaname), logger)
                run_command("show-coords {} -qT > {}.coords_out".format(deltaname, deltaname), logger)
            except subprocess.CalledProcessError as e:
                logger.error(e)
            if not os.path.isfile("%s.report"%deltaname):
                logger.error("dnadiff did not produce report file!")
                continue

            # Record alignments
            alignments = []
            with open("{}.coords_out".format(deltaname)) as coords:
                for i in range(4):
                    next(coords)
                coords_reader = csv.DictReader(coords, fieldnames=["S1", "E1", "S2", "E2", "LEN1", "LEN2", "%ID", "Seq1", "Seq2"], delimiter='\t')
                aligned_regions = [(len(new_seq_str), len(new_seq_str) + 1)]
                for row in coords_reader:
                    if float(row["%ID"]) >= attach_id:
                        alignments.append({
                            "Query seq": row["Seq2"], "Query start": row["S2"], "Query end": row["E2"],
                            "Frag seq":  row["Seq1"], "Frag start":  row["S1"], "Frag end" : row["E1"]})
                        aligned_regions.append((min(int(row["S2"]), int(row["E2"])), max(int(row["S2"]), int(row["E2"]))))
            ## If a region is a duplicate of another region, make sure it is not added to pangenome
            with open("%s.qdiff"%deltaname) as file4:
                for line in file4:
                    item = line.strip().split('\t')
                    strtype = str(item[1])
                    start = int(item[2])
                    end = int(item[3])
                    if strtype == "DUP":
                        aligned_regions.append((min(start, end), max(start, end)))

            # Write all unaligned regions as new fragments to pangenome
            with open(temp_pangenome_name, 'a') as temp_pangenome_handle:
                prev_end = 1
                for reg_start, reg_end in sorted(aligned_regions):
                    if reg_start <= prev_end + attach_len:
                        prev_end = max(reg_end, prev_end)
                        continue
                    cut_record = SeqRecord(
                        Seq(new_seq_str[prev_end:reg_start]), id="frag_{}".format(frag_idx),
                        description="{}_{}-{}".format(new_seq_record.id, prev_end, reg_start))
                    alignments.append({
                        "Query seq": new_seq_record.id, "Query start": prev_end - 1, "Query end": len(cut_record.seq) - 1,
                        "Frag seq": "frag_{}".format(frag_idx), "Frag start": 1, "Frag end": len(cut_record.seq)})
                    SeqIO.write([cut_record], temp_pangenome_handle, "fasta")
                    prev_end = max(reg_end, prev_end)
                    frag_idx += 1

            # Write alignments to pangenome metadata file
            alignments = sorted(alignments, key=lambda align: min(int(align["Query start"]), int(align["Query end"])))
            metadata_tsv.writerows(alignments)


        shutil.copy(temp_pangenome_name, output_file_name + ".fasta")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("input_files", metavar='input-files', type=str, nargs='+',
                        help="a list of input fasta file names. If there is one file, \
                        it is assumed that this file contains a list of input files separated by a newline")
    parser.add_argument("-t", "--template", default=None,
                        help="seed genome to use")
    parser.add_argument("-o", "--output-file-name", default="output_pan_genome",
                        help="output pan-genome fasta and metadata file stem (does not include file extension)")
    parser.add_argument("-w", "--work-dir", default=None,
                        help="Directory to save nucmer outputs.")
    parser.add_argument("-p", "--threads", default=1,
                        help="Number of threads")
    parser.add_argument("-l", "--length", default=50,
                        help="Minimum length of sequence attached to the pan-genome")
    parser.add_argument("-i", "--id-cutoff", default=0, type=float,
                        help="Minimum identity to record alignment in metadata")
    parser.add_argument("-v", "--verbose", action="store_true",
                        help="Print verbose output")
    args = parser.parse_args()

    if len(args.input_files) == 1 and not args.input_files[0].endswith(('.fasta', '.fa', '.fna', '.fnn', '.ffn', '.faa')):
        input_files = parse_input_files(args.input_files[0])
    else:
        input_files = args.input_files
    loglevel = logging.DEBUG if args.verbose else logging.INFO
    logger = get_logger("Plaster", loglevel=loglevel)
    plaster(
        filelist=input_files, 
        thread=args.threads,
        attach_len=args.length, 
        attach_id=args.id_cutoff,
        output_file_name=args.output_file_name, 
        work_dir=args.work_dir,
        template=args.template, 
        logger=logger)


#run program
main()
