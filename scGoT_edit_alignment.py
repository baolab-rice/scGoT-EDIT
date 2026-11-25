## Software requirements:
### - minimap2

from subprocess import Popen, PIPE

def align_reads(readfile, reference):

    samfile = "".join(readfile.split('.')[:-1]) + "_aligned.sam"

    minimap2 = "/Users/mingmingcao/Desktop/Programs/minimap2/minimap2/minimap2"

    arguments = ['{} -ax splice -O6,32 --secondary=no {} {} > {}'  
                .format(minimap2,
                        reference,
                        readfile,
                        samfile)]
    
    process = Popen(args = arguments,
                    shell=True,
                    stdout=PIPE, stderr=PIPE)
    stdout, stderr = process.communicate()
    del(stderr)   

    return samfile
