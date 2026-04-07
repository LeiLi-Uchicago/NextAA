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