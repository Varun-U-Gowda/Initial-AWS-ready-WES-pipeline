#!/usr/bin/env bash
# Run this ONCE, right after SSH-ing into a fresh Ubuntu 24.04 EC2 instance.
# Installs Docker, builds/pulls the three containers, downloads the reference
# bundle + known-sites VCFs, and builds the BWA index. No manual file
# transfer from the Mac/pen drive needed — everything is pulled fresh here.
set -euo pipefail

echo "=== Installing Docker ==="
sudo apt-get update -y
sudo apt-get install -y ca-certificates curl gnupg
sudo install -m 0755 -d /etc/apt/keyrings
curl -fsSL https://download.docker.com/linux/ubuntu/gpg | sudo gpg --dearmor -o /etc/apt/keyrings/docker.gpg
sudo chmod a+r /etc/apt/keyrings/docker.gpg
echo \
  "deb [arch=$(dpkg --print-architecture) signed-by=/etc/apt/keyrings/docker.gpg] https://download.docker.com/linux/ubuntu \
  $(. /etc/os-release && echo "$VERSION_CODENAME") stable" | \
  sudo tee /etc/apt/sources.list.d/docker.list > /dev/null
sudo apt-get update -y
sudo apt-get install -y docker-ce docker-ce-cli containerd.io docker-compose-plugin
sudo usermod -aG docker "$USER"
echo "NOTE: log out and back in (or run 'newgrp docker') for the group change to take effect."

echo "=== Installing Snakemake (via Miniforge/conda) ==="
if ! command -v conda &> /dev/null; then
  curl -L -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
  bash "Miniforge3-$(uname)-$(uname -m).sh" -b -p "$HOME/miniforge3"
  echo 'export PATH="$HOME/miniforge3/bin:$PATH"' >> ~/.bashrc
  export PATH="$HOME/miniforge3/bin:$PATH"
fi
conda install -y -c conda-forge -c bioconda snakemake

echo "=== Building/pulling containers ==="
cd ~/melanoma-wes
docker build -t wes-fastq2bam:1.0 -f docker/Dockerfile.bioinformatics docker/
docker pull broadinstitute/gatk:4.5.0.0
docker pull ensemblorg/ensembl-vep:release_111.0

echo "=== Downloading reference bundle + known-sites VCFs ==="
pip install --user gsutil
mkdir -p resources/reference
cd resources/reference
~/.local/bin/gsutil cp gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta .
~/.local/bin/gsutil cp gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta.fai .
~/.local/bin/gsutil cp gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.dict .
~/.local/bin/gsutil cp gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.dbsnp138.vcf.gz .
~/.local/bin/gsutil cp gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.dbsnp138.vcf.gz.tbi .
~/.local/bin/gsutil cp gs://gcp-public-data--broad-references/hg38/v0/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz .
~/.local/bin/gsutil cp gs://gcp-public-data--broad-references/hg38/v0/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz.tbi .
cd ~/melanoma-wes

echo "=== Building BWA index ==="
docker run --rm -v "$(pwd):/work" -w /work wes-fastq2bam:1.0 \
  bwa index resources/reference/Homo_sapiens_assembly38.fasta

echo "=== Done. Reference, known-sites, and BWA index are ready. ==="
echo "Next: download the VEP cache (see README), then run Snakemake."
