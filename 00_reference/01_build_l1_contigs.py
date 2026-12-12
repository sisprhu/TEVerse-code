# Read the curated insertion table and the original reference sequence.
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

reference = Path("inputs/reference/t2t.fa")
insertions = pd.read_table("inputs/reference/curated_l1_insertions.tsv")
# Required columns: chr, t2t_pos, sequence. The position is the insertion boundary.
output_dir = Path("outputs/00_reference")
output_dir.mkdir(parents=True, exist_ok=True)
flank_bp = 200

# Build one contig per insertion, including reference sequence on both sides.
genome = SeqIO.index(str(reference), "fasta")
contigs, metadata = [], []
try:
    for number, (_, row) in enumerate(insertions.iterrows(), start=1):
        chromosome, position = str(row["chr"]), int(row["t2t_pos"])
        insertion = str(row["sequence"])
        reference_sequence = genome[chromosome].seq
        left = str(reference_sequence[max(0, position - flank_bp):position])
        right = str(reference_sequence[position:position + flank_bp])
        name = f"L1_{number}"
        contigs.append(SeqRecord(Seq(left + insertion + right), id=name, description=""))
        record = row.drop(labels="sequence").to_dict()
        record.update(contig=name, l1_start=len(left) + 1,
                      l1_end=len(left) + len(insertion), l1_length=len(insertion))
        metadata.append(record)
finally:
    genome.close()

# Save contigs and their within-contig insertion coordinates.
SeqIO.write(contigs, output_dir / "nonreference_l1_contigs.fa", "fasta")
pd.DataFrame(metadata).to_csv(output_dir / "nonreference_l1_metadata.tsv", sep="\t", index=False)
