from subprocess import Popen, PIPE
from Bio import SeqIO
import sys

def extract_bc(UMIfile):

    # bc -> fastq

    bcfile = "".join(UMIfile.split('.')[:-1]) + "_bc." + UMIfile.split('.')[-1]

    arguments = """awk '{if (NR%4==1) print; if (NR%4==2) print substr($0,1,16); if (NR%4==3) print; if (NR%4==0) print substr($0,1,16);}' """ + UMIfile + " > " + bcfile

    process = Popen(args = arguments,
                    shell=True,
                    stdout=PIPE, stderr=PIPE)
    stdout, stderr = process.communicate()
    del(stderr)   

    seqs = [str(rec.seq) for rec in SeqIO.parse(bcfile, "fastq")]
    seqs.sort()

    bccsvfile = "".join(UMIfile.split('.')[:-1]) + "_bc.csv"
    with open(bccsvfile, "w") as out:
        out.write("CellBarcode\n")
        for s in seqs:
            out.write(s + "\n")

    return bccsvfile

if __name__ == '__main__':
    outputfile = extract_bc(sys.argv[1])
    print(outputfile)
