from Bio import SeqIO
from collections import Counter
import pandas as pd
import os

# Input alignment file
input_file = "results/aligned_sequences.fasta"

# Output directory
os.makedirs("results", exist_ok=True)

# Read aligned protein sequences
records = list(SeqIO.parse(input_file, "fasta"))
sequences = [str(record.seq) for record in records]

# Check that all sequences have the same length
alignment_length = len(sequences[0])

if not all(len(sequence) == alignment_length for sequence in sequences):
    raise ValueError("Sequences do not have equal aligned lengths.")

total_sequences = len(sequences)
conservation_data = []

# Calculate conservation and coverage at each position
for position in range(alignment_length):

    amino_acids = [
        sequence[position]
        for sequence in sequences
        if sequence[position] != "-"
    ]

    sequences_compared = len(amino_acids)
    coverage = (sequences_compared / total_sequences) * 100

    if amino_acids:
        most_common, count = Counter(amino_acids).most_common(1)[0]
        conservation = (count / sequences_compared) * 100
    else:
        most_common = "-"
        conservation = 0

    conservation_data.append({
        "Position": position + 1,
        "Most_Common_Amino_Acid": most_common,
        "Conservation_Percentage": conservation,
        "Coverage_Percentage": coverage,
        "Sequences_Compared": sequences_compared
    })

# Convert results into a DataFrame
conservation_df = pd.DataFrame(conservation_data)

# Save conservation results
output_file = "results/conservation_scores.csv"
conservation_df.to_csv(output_file, index=False)

# Calculate average conservation across all positions
average_all = conservation_df[
    "Conservation_Percentage"
].mean()

# Keep positions represented by at least 10 of the 12 species
high_coverage_df = conservation_df[
    conservation_df["Sequences_Compared"] >= 10
]

average_high_coverage = high_coverage_df[
    "Conservation_Percentage"
].mean()

# Display summary
print("TP53 Conservation Analysis")
print("--------------------------")
print("Species compared:", total_sequences)
print("Alignment positions:", alignment_length)
print("Average conservation across all positions:", round(average_all, 2), "%")
print(
    "Average conservation at positions with at least 10 species:",
    round(average_high_coverage, 2), "%"
)
print(
    "Positions meeting the coverage requirement:",
    len(high_coverage_df)
)

# Display the 10 most conserved high-coverage positions
print("\nTop 10 most conserved positions (at least 10 species):")

top_positions = high_coverage_df.sort_values(
    by=["Conservation_Percentage", "Sequences_Compared"],
    ascending=[False, False]
).head(10)

print(top_positions.to_string(index=False))

print("\nResults saved to:", output_file)