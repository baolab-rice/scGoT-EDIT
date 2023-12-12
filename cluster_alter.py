import sys

T1 = {}
with open(sys.argv[1],'r') as f:
    next(f)
    for line in f:
        T1[line.split(" ")[0]] = line.split(" ")
f.close()
        
with open(sys.argv[2],'r') as f:
    next(f)
    for line in f:
        newline = line.split(" ")
        if "RNP" in newline[0] and newline[12] == '"1"':
            if T1[newline[0]][12] == '"6"':
                T1[newline[0]][12] = '"12"'
        elif "RD" in newline[0] and newline[12] == '"1"':
            if T1[newline[0]][12] == '"6"':
                T1[newline[0]][12] = '"12"'
f.close()

for bc,line in T1.items():
    print(",".join(line),end='')