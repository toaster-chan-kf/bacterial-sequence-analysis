from Bio import SeqIO
import math
import Bio.SeqUtils
from Bio.Seq import Seq
from Bio.Align import PairwiseAligner

records = list(SeqIO.parse("bacterial_isolates.fasta","fasta"))

for record in records:
    print("Sequence ID:", record.id)
    print("Description:", record.description)
    print("Seq:", record.seq)
    print("Total number of sequences",len(records))

def characterize(sequence):
    length = len(sequence)

    adenine = sequence.count("A")
    thymine = sequence.count("T")
    guanine = sequence.count("G")
    cytosine = sequence.count("C")

    GC_Percentage = ((guanine + cytosine)/length) * 100

    return {
        "Length": length,
        "A": adenine,
        "T": thymine,
        "G": guanine,
        "C": cytosine,
        "GC%": round(GC_Percentage, 2)

    }
#results
results = {}

for record in records:
    results[record.id] = characterize(record.seq)


# table

print("\nDNA SEQUENCE CHARACTERIZATION")
print("=" * 75)

print(f"{'Sequence ID':<18} {'Length':<10} {'A':<8} {'T':<8} {'G':<8} {'C':<8} {'GC%':<8}")
print("-" * 75)

for sequence_id, stats in results.items():

    print(f"{sequence_id:<18} "
          f"{stats['Length']:<10} "
          f"{stats['A']:<8} "
          f"{stats['T']:<8} "
          f"{stats['G']:<8} "
          f"{stats['C']:<8} "
          f"{stats['GC%']:<8}")

print("=" * 75)

def process(sequence):
    dna = Seq(str(sequence))
    complementary_dna = dna.complement()
    reverse_complement = dna.reverse_complement()
    rna = dna.transcribe()
    protein = dna.translate()

    return {
        "DNA": dna,
        "Complementary DNA": complementary_dna,
        "Reverse Complement": reverse_complement,
        "RNA": rna,
        "Protein": protein
    }


# Process each bacterial isolate

for record in records:

    if record.id == "Reference_Gene":
        continue

    results = process(record.seq)

    print("\nSEQUENCE PROCESSING REPORT")
    print("=" * 60)

    print("Isolate:", record.id)
    print("Original DNA:       ", results["DNA"])
    print("Complementary DNA:  ", results["Complementary DNA"])
    print("Reverse Complement:", results["Reverse Complement"])
    print("RNA:                ", results["RNA"])
    print("Protein:            ", results["Protein"])

    print("=" * 60)

motif = "GGTGGT"
dna_sequence = str(record.seq)

def find_motif(sequence, motif):
    dna_sequence = str(sequence)

    positions = []

    start = 0

    while True:
        position = dna_sequence.find(motif,start)

        if position == -1:
            break
        positions.append(position)

        start = position + 1 

    count = len(positions)

    if count > 0:
        present = True

    else:
        present = False

    return {
        "Present": present,
        "Count": count,
        "Positions": positions
    }

motif_results = {}

for record in records:
    result = find_motif(record.seq,motif)
    motif_results[record.id] = result 
    print(record.id, result)

#aligner
Aligner = PairwiseAligner()

Aligner.match_score = 2
Aligner.mismatch_score = -1
Aligner.open_gap_score = -2
Aligner.extend_gap_score = -0.5

Aligner.mode = "global"

reference = None
isolates = []

for record in records:
    if record.id == "Reference_gene":
        reference = record
    else:
        isolates.append(record)

reference_sequence = str(reference)

alignment_results = {}

for isolate in isolates:
    isolate_sequence = str(isolate.seq)

    alignments = Aligner.align(reference_sequence, isolate_sequence)

    best_alignment = alignments[0]

    score = best_alignment.score 

    alignment_results[isolate.id] = {
        "Score": score,
        "Alignment": best_alignment,
        "Identical": reference_sequence == isolate_sequence 

    }
    print("\nComparing:", isolate.id, "with Reference_Gene")
    print("Alignment score:", score)
    print(best_alignment)


print("\nPAIRWISE SEQUENCE ALIGNMENT REPORT")
print("=" * 75)

print(f"{'Isolate':<18} {'Score':<12} {'Identical':<15} {'Difference':<15}")
print("-" * 75)

for isolate_id, result in alignment_results.items():

    if result["Identical"]:
        difference = "None"
    else:
        difference = "Detected"

    print(f"{isolate_id:<18} "
          f"{result['Score']:<12} "
          f"{str(result['Identical']):<15} "
          f"{difference:<15}")

print("=" * 75)

# Identify the highest alignment score
highest_score = max(
    result["Score"] for result in alignment_results.values()
)

print("\nMOST SIMILAR ISOLATE(S) TO REFERENCE:")

for isolate_id, result in alignment_results.items():
    if result["Score"] == highest_score:
        print(isolate_id, "Score:", result["Score"])

