from Bio import SeqIO
import pandas as pd
import numpy as np
import os

# Input alignment file
input_file = "results/aligned_sequences.fasta"

# Read aligned protein sequences
records = list(SeqIO.parse(input_file, "fasta"))

# Extract species names and sequences
species = []
sequences = []

for record in records:
    description = record.description.split(" TP53")[0]
    species.append(description.split(" ", 1)[1].replace("_", " "))
    sequences.append(str(record.seq))

# Create an empty identity matrix
num_species = len(sequences)

identity_matrix = np.zeros((num_species, num_species))

# Calculate pairwise sequence identity
for i in range(num_species):

    for j in range(num_species):

        matches = 0
        compared = 0

        for amino_acid_1, amino_acid_2 in zip(
            sequences[i], sequences[j]
        ):

            # Ignore positions containing alignment gaps
            if amino_acid_1 != "-" and amino_acid_2 != "-":
                compared += 1

                if amino_acid_1 == amino_acid_2:
                    matches += 1

        if compared > 0:
            identity = (matches / compared) * 100
        else:
            identity = 0

        identity_matrix[i, j] = identity

# Convert matrix into a DataFrame
identity_df = pd.DataFrame(
    identity_matrix,
    index=species,
    columns=species
)

# Save pairwise identity results
os.makedirs("results", exist_ok=True)

output_file = "results/pairwise_identity.csv"
identity_df.to_csv(output_file)

# Display results
print("TP53 Pairwise Sequence Identity")
print("--------------------------------")
print("Species compared:", num_species)
print("\nPairwise identity matrix (%):")
print(identity_df.round(2).to_string())

print("\nResults saved to:", output_file)