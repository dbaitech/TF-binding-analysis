from Bio import SeqIO
from Bio.Align import PairwiseAligner

human_cmyb_fasta = "data/human_c_myb_protein.fasta"
mouse_cmyb_fasta = "data/mouse_c_myb_protein.fasta"

human_cmyb_seqs = []
for record in SeqIO.parse(human_cmyb_fasta, "fasta"):
    human_cmyb_seqs.append(record.seq[34:193])

mouse_cmyb_seqs = []
for record in SeqIO.parse(mouse_cmyb_fasta, "fasta"):
    mouse_cmyb_seqs.append(record.seq)

aligner = PairwiseAligner()
aligner.mode = "local"
aligner.match_score = 1
aligner.mismatch_score = -1

for human_cmyb_seq in human_cmyb_seqs:
    for mouse_cmyb_seq in mouse_cmyb_seqs:
        alignments = aligner.align(human_cmyb_seq, mouse_cmyb_seq)
        print(f"Score: {alignments[0].score}")
        print(alignments[0])