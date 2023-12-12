import sys

# Define a list of genes to search for
genes = {}
flag = False
fp = ["MODULE","BRITE","DATABAME","NETWORK"]
with open(sys.argv[1],'r') as f:
    for line in f:
        if "Gene:" in line:
            gene = line.strip().split(":")[1]
            if gene not in genes:
                genes[gene] = {}
            flag = False
            pflag = False
        if "SYMBOL" in line:
            symbols  = line.strip().split("  ")[-1].split(", ")
            if gene in symbols:
                flag = True
                # print(gene,symbols)
        if "PATHWAY" in line and flag == True:
            pathway = line.strip().split("     ")[1].split("  ")
            genes[gene][pathway[0]] = pathway[1]
            pflag = True
        elif "hsa" in line and pflag == True:
            marker = line.strip().split(" ")[0]
            if marker in fp:
                pflag = False
            else:
                pathway = line.strip().split("     ")[0].split("  ")
                genes[gene][pathway[0]] = pathway[1]

f.close()

"""
hsa04144  	Endocytosis
hsa04913  	Ovarian steroidogenesis
hsa04925  	Aldosterone synthesis and secretion
hsa04927  	Cortisol synthesis and secretion
hsa04934  	Cushing syndrome
hsa04976  	Bile secretion
hsa04979  	Cholesterol metabolism
hsa05145  	Toxoplasmosis
hsa05160  	Hepatitis C
hsa05417  	Lipid and atherosclerosis
"""

Pathways = ['hsa04144','hsa04913','hsa04925','hsa04927','hsa04934','hsa04976','hsa04979','hsa05145','hsa05160','hsa05417']

for gene in genes.keys():
    for pathway in genes[gene]:
        if pathway in Pathways:
            print("{}\t{}\t{}".format(gene,pathway,genes[gene][pathway]))