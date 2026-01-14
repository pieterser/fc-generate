import itertools as it
import numpy as np
import re


"""
Class to create dictionary of matrix coordinates for each kmer of length k based on the rules of the chaos game
"""

class FCGR_coordinates:

    def __init__(self, k):

        self.k = k


    #function to generate coordinates for each kmer based on rules of the chaos game.
    def chaos_coordinates(self, kmer):

        # dimensions for the matrix (2^k)
        dim = pow(2, self.k)

        # top left corner
        A = [0,0]
        # top right corner
        C = [0,(dim-1)]
        # bottom right corner
        G = [(dim-1),(dim-1)]
        # bottom left corner
        T = [(dim-1),0]

        # set starting coordinates to centre of matrix
        coord = [((dim-1)/2),((dim-1)/2)]

        for n in kmer:
            if n == 'A':
                coord[0] -= abs((A[0] - coord[0]) / 2)
                coord[1] -= abs((A[1] - coord[1]) / 2)
            elif n == 'C':
                coord[0] -= abs((C[0] - coord[0]) / 2)
                coord[1] += abs((C[1] - coord[1]) / 2)
            elif n == 'G':
                coord[0] += abs((G[0] - coord[0]) / 2)
                coord[1] += abs((G[1] - coord[1]) / 2)
            elif n == 'T':
                coord[0] += abs((T[0] - coord[0]) / 2)
                coord[1] -= abs((T[1] - coord[1]) / 2)

        coord[0] = round(coord[0])
        coord[1] = round(coord[1])

        return(coord)


    #function to create dictionary with coordinates for each unique kmer of specified length k
    def create_co_dict(self):

        # generate all possible unique kmers of length k
        kmer_list = [''.join(kmer) for kmer in it.product('ACGT', repeat=self.k)]

        # assign each kmer a unique coordinate with chaos_coordinates function
        kmer_co_dict = {}
        for kmer in kmer_list:
            kmer_co_dict[kmer] = self.chaos_coordinates(kmer)

        return(kmer_co_dict)

