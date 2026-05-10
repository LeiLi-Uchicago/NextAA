#python3 -m pip install -e .



NXF_HOME=/tmp/.nxf-home nextflow run main.nf \
  --virus rsv-b \
  --fasta RSV_data/RSVB.fasta \
  --metadata RSV_data/RSVB.tsv \
  --chunk_size 1000 \
  --group_by clade \
  --insertion_support_cutoff 10 \
  --outdir nf_RSVB


NXF_HOME=/tmp/.nxf-home nextflow run main.nf \
  --virus rsv-a \
  --fasta RSV_data/RSVA.fasta \
  --metadata RSV_data/RSVA.tsv \
  --chunk_size 1000 \
  --group_by clade \
  --insertion_support_cutoff 10 \
  --outdir nf_RSVA


NXF_HOME=.nxf-home nextflow run main.nf \
  --virus chikv \
  --dataset_name community/v-gen-lab/chikV/genotypes \
  --dataset_version 2026-04-14 \
  --fasta Chikv_data/sequences.fasta \
  --metadata Chikv_data/metadata.tsv \
  --group_by clade \
  --outdir nf_chikv

nextclade3 dataset list --only-names
nextclade3 dataset get --name=community/v-gen-lab/chikV/genotypes --output-dir=chikV_ref