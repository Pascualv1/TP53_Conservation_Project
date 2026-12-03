from Bio import SeqIO
import pandas as pd

# Input files
alignment_file = "results/aligned_sequences.fasta"
conservation_file = "results/conservation_scores.csv"

# Read aligned sequences
records = list(SeqIO.parse(alignment_file, "fasta"))

# Find the human TP53 reference sequence
human_record = next(
    record for record in records
    if "NP_000537.3" in record.id
)

human_sequence = str(human_record.seq)

# Read conservation results
conservation_data = pd.read_csv(conservation_file)

# Map alignment positions to human protein positions
human_position = 0
mapped_data = []

for alignment_position, amino_acid in enumerate(human_sequence):

    if amino_acid != "-":
        human_position += 1

        mapped_data.append({
            "Human_Position": human_position,
            "Alignment_Position": alignment_position + 1,
            "Amino_Acid": amino_acid,
            "Conservation_Percentage": conservation_data.loc[
                alignment_position, "Conservation_Percentage"
            ],
            "Coverage_Percentage": conservation_data.loc[
                alignment_position, "Coverage_Percentage"
            ],
            "Sequences_Compared": conservation_data.loc[
                alignment_position, "Sequences_Compared"
            ]
        })

# Save mapped conservation results
mapped_df = pd.DataFrame(mapped_data)

mapped_df.to_csv(
    "results/human_tp53_conservation.csv",
    index=False
)

print("Human TP53 position mapping completed.")
print("Human protein length:", human_position)
print("Mapped positions:", len(mapped_df))
print("\nFirst 10 mapped positions:")
print(mapped_df.head(10).to_string(index=False))

# Define major human TP53 functional regions
regions = {
    "Transactivation Domain": (1, 61),
    "Proline-Rich Region": (64, 92),
    "DNA-Binding Domain": (102, 292),
    "Tetramerization Domain": (325, 356),
    "C-Terminal Regulatory Domain": (363, 393)
}

region_results = []

for region_name, (start, end) in regions.items():

    # Select amino acids within this functional region
    region_data = mapped_df[
        (mapped_df["Human_Position"] >= start) &
        (mapped_df["Human_Position"] <= end)
    ]

    # Use positions represented by at least 10 species
    reliable_positions = region_data[
        region_data["Sequences_Compared"] >= 10
    ]

    region_results.append({
        "Region": region_name,
        "Start": start,
        "End": end,
        "Total_Positions": len(region_data),
        "Positions_Analyzed": len(reliable_positions),
        "Average_Conservation": reliable_positions[
            "Conservation_Percentage"
        ].mean(),
        "Average_Coverage": region_data[
            "Coverage_Percentage"
        ].mean()
    })

# Create and save regional results
region_df = pd.DataFrame(region_results)

region_df.to_csv(
    "results/functional_region_conservation.csv",
    index=False
)

print("\nTP53 Functional Region Conservation")
print("-----------------------------------")
print(region_df.round(2).to_string(index=False))

print("\nResults saved to:")
print("results/functional_region_conservation.csv")