import sys
from scGoT_edit_sc_mapping import read_read1, read_csv

def main():

    read_dict = read_read1(sys.argv[1])
    barcodes = read_csv(sys.argv[2])

    read_w_bcs = {}
    read_wo_bcs = {}


    for bc in read_dict.keys():
        if bc in barcodes:
            read_w_bcs[bc] = read_dict[bc]
        else:
            read_wo_bcs[bc] = read_dict[bc]
    
    for bc in read_w_bcs.keys():
        print(bc,len(read_w_bcs[bc]))
        for UMI in read_w_bcs[bc]:
            # print(UMI, end=", ")
            print(UMI.split(" ")[1], end=", ")
        print("\n")
    
    print("--------")

    for bc in read_wo_bcs.keys():
        print(bc,len(read_wo_bcs[bc]))
        for UMI in read_wo_bcs[bc]:
            # print(UMI, end=", ")
            print(UMI.split(" ")[1], end=", ")
        print("\n")

if __name__ == '__main__':
    main()
