import sys
import re
from Bio import SeqIO
from Bio.Seq import Seq

bc1 = 'GCTATTGTCG'
bc2 = 'CTATTGTCG'
bc3 = 'TATTGTCG'
bc4 = 'ATTGTCG'

p1 = re.compile(bc1)
p2 = re.compile(bc2)
p3 = re.compile(bc3)
p4 = re.compile(bc4)

file1 = "/Users/mingmingcao/Desktop/Aidi/20230329_NGS_Aidi/eCROPseq_val7_S1_L001_R1_001.fastq"
file2 = "/Users/mingmingcao/Desktop/Aidi/20230329_NGS_Aidi/Aidi_2_S7_L001_R1_001.fastq"
file3 = "/Users/mingmingcao/Desktop/Aidi/20230329_NGS_Aidi/Aidi_3_S8_L001_R1_001.fastq"
file4 = "/Users/mingmingcao/Desktop/Aidi/20230329_NGS_Aidi/Aidi_4_S9_L001_R1_001.fastq"

files = [file1, file2, file3, file4]
for filename in files:

    subfile1 = []
    subfile2 = []
    subfile3 = []
    subfile4 = []

    for record in SeqIO.parse(filename,'fastq'):

        if re.search(p1, str(record.seq)):
            subfile1.append(record)
        elif re.search(p2, str(record.seq)):
            subfile2.append(record)
        elif re.search(p3, str(record.seq)):
            subfile3.append(record)
        elif re.search(p4, str(record.seq)):
            subfile4.append(record)

    SeqIO.write(subfile1, filename.replace(".fastq","_1.fastq"), "fastq")
    SeqIO.write(subfile2, filename.replace(".fastq","_2.fastq"), "fastq")
    SeqIO.write(subfile3, filename.replace(".fastq","_3.fastq"), "fastq")
    SeqIO.write(subfile4, filename.replace(".fastq","_4.fastq"), "fastq")

