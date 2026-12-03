#!/bin/bash

# Move to the main project folder
cd "$(dirname "$0")/.."

set -e

echo "Starting TP53 Conservation Analysis..."

echo "Step 1: Retrieving TP53 sequences"
python python/retrieve_sequences.py

echo "Step 2: Aligning sequences with Clustal Omega"
python python/align_sequences.py

echo "Step 3: Analyzing sequence conservation"
python python/analyze_sequences.py

echo "Step 4: Analyzing functional regions"
python python/analyze_regions.py

echo "Step 5: Calculating pairwise identity"
python python/pairwise_identity.py

echo "Step 6: Creating graphs in R"
Rscript R/visualize_results.R

echo "TP53 analysis completed successfully!"