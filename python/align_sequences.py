import requests
import time
import os

# EMBL-EBI Clustal Omega service
BASE_URL = "https://www.ebi.ac.uk/Tools/services/rest/clustalo"

# Input and output files
input_file = "data/TP53_sequences.fasta"
output_file = "results/aligned_sequences.fasta"

# Email for the service
email = "pascualv1@southernct.edu"


def submit_alignment():
    """Submit protein sequences to Clustal Omega."""

    with open(input_file, "r") as fasta_file:
        sequences = fasta_file.read()

    response = requests.post(
        BASE_URL + "/run",
        data={
            "email": email,
            "stype": "protein",
            "sequence": sequences,
            "outfmt": "fa"
        },
        timeout=60
    )

    response.raise_for_status()
    job_id = response.text.strip()

    print("Alignment job submitted.")
    print("Job ID:", job_id)

    return job_id


def check_status(job_id):
    """Check whether the alignment job is finished."""

    response = requests.get(
        BASE_URL + "/status/" + job_id,
        timeout=30
    )

    response.raise_for_status()
    return response.text.strip()


def download_alignment(job_id):
    """Download the completed alignment in FASTA format."""

    response = requests.get(
        BASE_URL + "/result/" + job_id + "/aln-fasta",
        timeout=60
    )

    response.raise_for_status()

    os.makedirs("results", exist_ok=True)

    with open(output_file, "w") as output:
        output.write(response.text)

    print("Alignment saved to:", output_file)


def main():

    job_id = submit_alignment()

    print("Waiting for alignment...")

    while True:

        status = check_status(job_id)
        print("Current status:", status)

        if status == "FINISHED":
            download_alignment(job_id)
            break

        elif status in ["ERROR", "FAILURE", "NOT_FOUND"]:
            print("Alignment failed.")
            break

        time.sleep(10)


if __name__ == "__main__":
    main()