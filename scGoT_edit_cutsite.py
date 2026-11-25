import sys
import argparse
from Bio import SeqIO

def reverse_complementary(s):
    return s.translate(s.maketrans('ATGCatgc','TACGtacg'))[::-1]

def int_or_str(reference_sequence, cutsite, target):
    if target is not None:
        if reference_sequence.find(reverse_complementary(target)) == -1:
            raise ValueError("Target not found in the reference")
        return reference_sequence.find(reverse_complementary(target)) + len(target) - 2
    
    if cutsite is not None:
        return cutsite
    raise ValueError("Either cutsite or target must be provided")

 # Finding target in reference
def run(args):
    reference_sequence = ""
    for record in SeqIO.parse(args.reference, "fasta"):
        reference_sequence = str(record.seq).upper()
        break

    if not reference_sequence:
        print("Reference is empty")
        sys.exit(1)

    if args.target:
        target = args.target.upper()
        cutsite = None
    else:
        target = None
        cutsite = args.cutsite

    pos = int_or_str(reference_sequence, cutsite, target)
    if target or cutsite is not None: 
        print(f"Cleavage site: {pos}")
    return pos
