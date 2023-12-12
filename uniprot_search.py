import csv
from bioservices import UniProt

def get_uniprot_data(gene_symbol):
    uniprot = UniProt(verbose=False)
    gene_symbol = "zap70"
    column = "id,length,accession" 
    #,gene_names,go-id,go,keywords
    query = gene_symbol + "+AND+organism:9606"
    print(query)
    response = uniprot.search(query, frmt="tsv", limit=3,columns="id")
                        #   columns=column)
    
    print(response)
    if response:
        return response
    else:
        return None

def parse_uniprot_data(data):
    parsed_data = []
    rows = data.strip().split("\n")

    for row in rows[1:]:
        cols = row.split("\t")
        parsed_data.append(cols)

    return parsed_data

def write_to_csv(data, filename="gene_data.csv"):
    with open(filename, "w", newline="", encoding="utf-8") as csvfile:
        writer = csv.writer(csvfile, delimiter="\t")
        writer.writerow(["ID", "Length", "Accession", "Gene", "GO_ID", "GO_terms", "Keywords"])
        writer.writerows(data)

if __name__ == "__main__":
    gene_symbols = ["BRCA1", "TP53", "APOE"]  # Add your gene symbols here

    all_data = []

    for gene_symbol in gene_symbols:
        uniprot_data = get_uniprot_data(gene_symbol)

        if uniprot_data:
            parsed_data = parse_uniprot_data(uniprot_data)
            all_data.extend(parsed_data)

    if all_data:
        write_to_csv(all_data)
        print("Data saved to gene_data.csv")
    else:
        print("No data found.")
