from FCGR_generate import FCGR_generate
from argparse import ArgumentParser
from pathlib import Path
import pandas as pd
import sys


# function to read taxanomic data from csv file
def read_hierachy(hierarchy_csv):

    data_frame = pd.read_csv(str(hierarchy_csv))
    data_frame = data_frame.dropna()
    data_frame = data_frame.astype("int")
    data_frame = data_frame.astype("string")

    return data_frame


# function to take command line arguments
def parse_arguments():

    parser = ArgumentParser(prog="FCGR")

    parser.add_argument("-f", dest="f", type=str, help="path of fasta files")
    parser.add_argument("-l", dest="l", type=int, help="length of samples (use 0 for whole genome)", default=10000)
    parser.add_argument("-m", dest="m", type=int, help="max number of samples", default=500)
    parser.add_argument("--t", dest="hierarchy", help="taxonomic hierarchy in csv format")
    parser.add_argument("-o", dest="o", type=str, help="name of output folder", default="fcgr_out")
    parser.add_argument("-k", dest="k", type=int, help="length of kmer, (keep in range 3 - 10)", default=5)
    parser.add_argument("-p", dest="p", type=int, help="number of processes to spawn", default=1)

    return parser.parse_args()


# main function
def main():

    args = parse_arguments()

    # create list of fasta files present in specified input folder
    fasta_path_list = list(Path(args.f).rglob("*.f*"))

    # read taxanomic data with above function
    if args.hierarchy is not None:
        data_frame = read_hierachy(args.hierarchy)

    # if no taxanomic data provided pass None as value
    else:
        data_frame = None

    # checks for excessive kmer length (generates large images)
    if args.k > 10:
        sys.exit("excessive kmer length")

    # create class based on user specified data (see FCGR_generate)
    fcgr = FCGR_generate(args.k, fasta_path_list, args.l, args.m, args.o, data_frame)
    fcgr.run(args.p)


# execute main function
if __name__ == "__main__":
    main()

