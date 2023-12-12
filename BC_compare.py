import sys

def main():
    bc1 = []
    with open(sys.argv[1],'r') as f:
        for line in f:
            bc1.append(line.strip())
    f.close()

    bc1 = set(bc1)

    bc2 = []
    with open(sys.argv[2],'r') as f:
        for line in f:
            bc2.append(line.strip())
    f.close()

    bc2 = set(bc2)

    print(bc1.intersection(bc2))
    print(len(bc1.intersection(bc2)))

if __name__ == "__main__":
    main()