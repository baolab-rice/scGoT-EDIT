import requests
import csv
import sys

def get_uniprot_data(gene_symbol):
    url = f"https://rest.uniprot.org/uniprotkb/search?query=({gene_symbol})%20AND%20(organism_id:9606)&fields=accession,id,gene_primary,protein_name,go_id,go,keyword&format=tsv"
    response = requests.get(url)
    if response.status_code == 200:
        return response.text
    else:
        return None

def parse_uniprot_data(data):
    parsed_data = []
    rows = data.strip().split("\n")

    for row in rows[1:]:
        cols = row.split("\t")
        parsed_data.append(cols)

    return parsed_data

def write_to_csv(data, filename="./gene_data.csv"):
    with open(filename, "w", newline="", encoding="utf-8") as csvfile:
        writer = csv.writer(csvfile, delimiter="\t")
        writer.writerow(["Entry", "Entry name", "Gene", "Protein", "GO_ID", "GO_terms", "Keywords"])
        writer.writerows(data)

if __name__ == "__main__":
    gene_symbols = []  
    with open(sys.argv[1],'r') as f:
        for line in f:
            gene_symbols.append(line.strip())
    f.close()

    keywords = []
    with open(sys.argv[2],'r') as f:
        for line in f:
            keywords.append(line.strip())
    f.close() 

    # all_data = []

    # for gene_symbol in gene_symbols:
    #     uniprot_data = get_uniprot_data(gene_symbol)

    #     if uniprot_data:
    #         parsed_data = parse_uniprot_data(uniprot_data)
    #         all_data.extend(parsed_data)

    # if all_data:
    #     write_to_csv(all_data)
    #     print("Data saved to gene_data.csv")
    # else:
    #     print("No data found.")


    hits_dict = {}
    with open("./gene_data.csv",'r') as f:
        next(f)
        for line in f:
            newline = line.strip().split('\t')
            gene = newline[2]
            if gene in gene_symbols:
                for keyword in keywords:
                    if keyword in line:
                        hits_dict[gene] = line
    f.close() 
    
    f = open("./Data_selected.csv",'w')
    for gene in hits_dict:
        f.write(hits_dict[gene])
    f.close()
