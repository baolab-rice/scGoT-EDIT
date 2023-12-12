import KEGGutils as kg
import sys

# Define a list of genes to search for
genes = []
with open(sys.argv[1],'r') as f:
    for line in f:
        genes.append(line.strip())
f.close()

# print(genes)

keywords = []
with open(sys.argv[2],'r') as f:
    for line in f:
        keywords.append(line.strip())
f.close()

# print(keywords)

# Loop through each gene and retrieve pathway data
for gene in genes:
    try:
        gene_list, descriptions = kg.keggapi_find(database = "genes",
                                            query = gene,
                                            want_descriptions = True)     
        for i in range(len(gene_list)):
            if 'hsa' in gene_list[i]:
                # print(gene_list[i],descriptions[i])
                for keyword in keywords:
                    # print(keyword)
                    if keyword in descriptions[i]:
                        if gene == descriptions[i].split(";")[0]:
                            print(gene,descriptions[i])
                # if gene == descriptions[i].split(";")[0]:
                #     print(gene,descriptions[i])
        # for gene_ in gene_list:
        #     if 'hsa' in gene_:
        #         print("Gene:{}".format(gene))
        #         print(gene_)
        #         # gene_dict = kg.keggapi_get(dbentry = gene_, return_dict = True)
        #         # for key in gene_dict:
        #         #     if key == 'pathway':
        #         #         print(gene_dict[key])
        #         info = kg.keggapi_get(dbentry = gene_, verbose = True)
    except:pass