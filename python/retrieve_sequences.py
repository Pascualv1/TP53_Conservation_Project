from Bio import Entrez, SeqIO
import os
import time

# NCBI contact information
Entrez.email = "pascualv1@southernct.edu"

# Confirmed human TP53 reference accession
HUMAN_REFERENCE = "NP_000537.3"

# Vertebrate species for comparison
species = [
    "Pan troglodytes",
    "Mus musculus",
    "Rattus norvegicus",
    "Canis lupus familiaris",
    "Felis catus",
    "Bos taurus",
    "Equus caballus",
    "Sus scrofa",
    "Oryctolagus cuniculus",
    "Gallus gallus",
    "Meleagris gallopavo",
    "Anas platyrhynchos",
    "Xenopus tropicalis",
    "Xenopus laevis",
    "Danio rerio",
    "Oryzias latipes",
    "Takifugu rubripes",
    "Gasterosteus aculeatus",
    "Latimeria chalumnae"
]

# Create the output directory
os.makedirs("data", exist_ok=True)

output_file = "data/TP53_sequences.fasta"


def search_tp53(organism):
    """Search NCBI for RefSeq TP53 protein records."""

    search_term = (
        f'"{organism}"[Organism] AND '
        'TP53[Gene] AND srcdb_refseq[PROP]'
    )

    handle = Entrez.esearch(
        db="protein",
        term=search_term,
        retmax=50
    )

    results = Entrez.read(handle)
    handle.close()

    return results["IdList"]


def retrieve_sequence(protein_id):
    """Download a protein record from NCBI."""

    handle = Entrez.efetch(
        db="protein",
        id=protein_id,
        rettype="fasta",
        retmode="text"
    )

    record = SeqIO.read(handle, "fasta")
    handle.close()

    return record


def main():

    downloaded_records = []

    # Retrieve the confirmed human reference first.
    print("Retrieving human TP53 reference...")

    human_record = retrieve_sequence(HUMAN_REFERENCE)
    human_record.description = "Homo_sapiens TP53 reference"

    downloaded_records.append(human_record)

    print("Human reference retrieved:", len(human_record.seq), "amino acids")

    # Search the remaining vertebrate species.
    for organism in species:

        print("\nSearching for:", organism)

        try:
            protein_ids = search_tp53(organism)

            if not protein_ids:
                print("No RefSeq TP53 records found.")
                continue

            candidates = []

            for protein_id in protein_ids:

                record = retrieve_sequence(protein_id)

                description = record.description.lower()

                # Exclude partial sequences and non-standard isoforms.
                if "partial" in description:
                    continue

                if "isoform" in description:
                    continue

                if not 300 <= len(record.seq) <= 500:
                    continue

                candidates.append(record)

                time.sleep(0.4)

            if not candidates:
                print("No suitable full-length candidate found.")
                continue

            # Keep the longest candidate for review.
            selected = max(candidates, key=lambda record: len(record.seq))

            selected.description = organism + " TP53"

            downloaded_records.append(selected)

            print(
                "Candidate retrieved:",
                selected.id,
                "Length:",
                len(selected.seq)
            )

        except Exception as error:
            print("Error retrieving", organism, ":", error)

        time.sleep(0.4)

    # Save all retrieved records.
    SeqIO.write(downloaded_records, output_file, "fasta")

    print("\nSequence retrieval finished.")
    print("Total sequences:", len(downloaded_records))
    print("Saved to:", output_file)


if __name__ == "__main__":
    main()