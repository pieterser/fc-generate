from FCGR_coordinates import FCGR_coordinates
import multiprocessing as mp
import collections as cl
from pathlib import Path
import argparse as ap
import pandas as pd
import numpy as np
import cv2
import sys
import os
import re


"""
Class to generate the FCGR images based on fasta file inputs
"""

class FCGR_generate:


    #initialize variables based on user inputs
    def __init__(self, k, fasta_path_list, sample_length, max_samples, output_folder, data_frame):

        self.k = int(k)
        self.dim = int(pow(2, k))
        self.paths = fasta_path_list
        self.length = int(sample_length)
        self.max_samples = int(max_samples)
        self.out = output_folder
        self.data_frame = data_frame
        self.coordinates = FCGR_coordinates(k).create_co_dict()


    #function to count individual kmers in sub-sequnce and place counts in a matri
    def kmer_count_matrix(self, seq):

        # initialize variables
        kmers = []
        counts = cl.Counter()
        matrix = np.zeros((self.dim, self.dim))
        co_dict = cl.defaultdict(list, self.coordinates)

        # sequentially append kmers of length k to list, until end of provided sequence
        for i in range(len(seq)-self.k+1):
            kmers.append(seq[i:i+self.k])

        # count occurances of each individual kmer in list with counter
        counts.update(kmers)

        # places number of occurances of kmer in matrix based on chaos game logic (see FCGR_coordinates)
        for kmer in counts.keys():
            matrix[co_dict[kmer][0]][co_dict[kmer][1]] = counts[kmer]

        # multipy all values in matrix by factor to ensure all values in range (0-255)
        factor = 255 / np.max(matrix)
        fcgr_matrix = np.multiply(matrix,factor).round()

        # return the filled matrix to be saved as greyscale png
        return fcgr_matrix


    # function to read and process provided fasta files
    def read_fasta(self, fasta_file_name):

        sequence = None

        # generate label based on name (ncbi species taxid) of the fasta file
        label = str(fasta_file_name).split(".")[0]
        label = label.split("/")[-1]

        # checks if provided file actually exists and reads text into string
        if os.path.isfile(fasta_file_name):
            fasta = Path(fasta_file_name).read_text()

            # checks if fasta file starts with > character and removes metadata + whitespace + invalid characters
            if fasta[0] == '>':
                sequence = re.sub(r'^>.*\n?', '', fasta, flags=re.MULTILINE)
                sequence = re.sub('\n|\r', '', sequence)
                sequence = re.sub(r'[^ACGT]', '', sequence)

            # if fasta format error, sequence remains none, and no images generated for particular input (error)
            else:
                print(f"{label} fasta formatting error")

        # if fasta file not found, sequence remains none, and no images generated for particular input (error)
        else:
            print(f"{label} fasta file not found")

        # returns genomic sequence from fasta file and label from file name
        return(sequence, label)


    # function to generate save path for fcgr images based on fasta label and taxonomy data input by user
    def make_path(self, label):

        cwd = os.getcwd()
        path = None

        # if no taxanomic data is provided by user, all folders saved in output folder (flat, no hierarchy)
        if self.data_frame is None:
            path = os.path.join(cwd, self.out, label)

        # if taxanomic data is provided by user, save path is generated based on provided data (hierarchical)
        elif label in self.data_frame["Species taxid"].values:

            # finds row that label (species taxid) corresponds to
            row = self.data_frame.loc[self.data_frame["Species taxid"] == label]

            # generate each level of the save path based on taxid of each taxanomic rank
            supking = row["Superkingdom taxid"].iloc[0]
            kingdom = row["Kingdom taxid"].iloc[0]
            phylum = row["Phylum taxid"].iloc[0]
            clas = row["Class taxid"].iloc[0]
            order = row["Order taxid"].iloc[0]
            family = row["Family taxid"].iloc[0]
            genus = row["Genus taxid"].iloc[0]

            # create save path
            path = os.path.join(cwd, self.out, supking, kingdom, phylum, clas, order, family, genus, label)

        # if label of fasta file cannot be found in provided taxanomic data, no output is generated (error)
        else:
            print(f"{label} not in hierarchy")

        # if path does not already exist, generate save path for images
        if path is not None:
            if not os.path.exists(path):
                os.makedirs(path)

        # return the save path for the images
        return path


    # function to save matrix of kmer frequencies as greyscale images
    def save_png(self, matrix, label, start, save_path):

        # generate image name based on fasta label + length of kmer + length of sub-sequence + start position of sub-sequence
        png_save_path = f"{save_path}/{label}_{self.k}_{self.length}_{start}.png"

        # save matrix (unint8) as greyscale png image
        cv2.imwrite(png_save_path, matrix.astype(np.uint8))


    # function to loop over provided fasta files and generate fcgr images
    def make_fcgr(self, path_list: list):

        for path in path_list:

            # obtain genomic sequence string and label from fasta file
            sequence, label = self.read_fasta(path)

            # generate output path using function
            output_path = self.make_path(label)

            # initialize start to 0, which means it will sample from first character in string
            start = 0

            # if either sequence or output path are None (due to input errors) skips generation process for file
            if output_path and sequence is not None:

                # checks that length of sub-sequence does not exceed length of sequence itself
                if not self.length > int(len(sequence)) and self.length > 0:

                    # initialize seek, which determines distance between starting points for sub-sequences
                    seek = int(round(self.length / 2))

                    # if number samples would be greater than specified maximum value, set seek based on max value
                    if int(len(sequence)) / seek > self.max_samples:
                        seek = round(int(len(sequence)) / self.max_samples)

                    # while starting position of sub-sequnce does not exceed sequence space
                    while start < int(len(sequence)) - seek:

                        # get sub-sequence based on start position and user specified length
                        sequence_subsample = sequence[int(start):int(start+self.length)]

                        # generate and save image for sub-sequence
                        fcgr_matrix = self.kmer_count_matrix(sequence_subsample)
                        self.save_png(fcgr_matrix, label, start, output_path)

                        # move start position for next subsequence sample
                        start += seek

                # if length equals 0 use whole sequence for fcgr image
                elif self.length == 0:

                    fcgr_matrix = self.kmer_count_matrix(sequence)
                    self.save_png(fcgr_matrix, label, start, output_path)

                # if user length exceeds sequence length give error
                else:
                    print(f"specified length exceeds total sequence length for {label}")


    # function to execute class in multiprocessing mode
    def run(self, num_process):

        # splits list of fasta files into equal pieces based on specified number of processes
        split_path_list = np.array_split(self.paths, num_process)
        processes = []

        # loop to start each process
        for p in range(num_process):

            # create process and pass each piece of input file list to function
            proc = mp.Process(target=self.make_fcgr, args=(split_path_list[p],))
            processes.append(proc)
            proc.start()
            print(f'starting process {p}')

        # manage processes
        for s in processes:
            s.join()

        return True





