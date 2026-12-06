import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
dna=input("Enter a DNA Sequence: ").upper()
if not dna or any( x not in "ATGC" for x in dna):
    print("Invalid DNA Sequence. Use only A,T,G, and C")
    exit()
else:
    print("This is the input DNA Sequence:",dna)
    print("Sequence length", len(dna),"bp")

bases=["A","T","G","C"]
counts=[dna.count(base) for base in bases]
total=len(dna)
gc_content=((dna.count("G")+dna.count("C"))/total)*100
at_content=((dna.count("A")+dna.count("T"))/total)*100

print("GC Content: ", gc_content, "%")
print("AT Content: ", at_content, "%")
start_codon="ATG"
stop_codon=["TAA","TAG","TGA"]
orfs=[]
for m in range(3):
    for i in range(m,len(dna)-2,3):
        codons=dna[i:i+3]
        if codons==start_codon:
            for j in range(i+3,len(dna)-2,3):
                stop=dna[j:j+3]
                if stop in stop_codon:
                    orf=dna[i:j+3]
                    orfs.append(orf)
                    break
print("ORFs detected: ",orfs)


composition=pd.DataFrame({
    "Nucleotide":bases,
    "Count":counts,
    "Percentage":[((y/total)*100)for y in counts]
})
print("\nNucleotide Composition:")
print(composition)

mrna=dna.replace("T","U")
print("Transcribed mRNA: ",mrna)

genetic_code={
    "UUU":"F","UUC":"F","UUA":"L","UUG":"L",
    "CUU":"L","CUC":"L","CUA":"L","CUG":"L",
    "AUU":"I","AUC":"I","AUA":"I","GUU":"V",
    "GUC":"V","GUA":"V","GUG":"V", "UCU":"S",
    "UCC":"S","UCA":"S","UCG":"S","CCU":"P",
    "CCC":"P","CCA":"P","CCG":"P", "ACU":"T",
    "ACC":"T","ACA":"T","ACG":"T", "GCU":"A",
    "GCC":"A","GCA":"A","GCG":"A","UAU":"Y",
    "UAC":"Y","CAU":"H","CAC":"H","CAA":"Q",
    "CAG":"Q","AAU":"N","AAC":"N","AAA":"K",
    "AAG":"K","GAU":"D","GAC":"D","GAA":"E",
    "GAG":"E","UGU":"C","UGC":"C","UGG":"W",
    "CGU":"R","CGC":"R","CGA":"R","CGG":"R",
    "AGU":"S","AGC":"S","AGA":"R","AGG":"R",
    "GGU":"G","GGC":"G","GGA":"G","GGG":"G",
    "AUG":"M","UAA":"*","UAG":"*","UGA":"*"
    }


if not orfs:
    print("No ORFs detected in this DNA sequence.")
    

else:
    for orf in orfs:
        mrna_orf = orf.replace("T", "U")
        print("ORF mRNA:", mrna_orf)

        protein = []

        for i in range(0, len(mrna_orf)-2, 3):
            codon = mrna_orf[i:i+3]
            aa = genetic_code[codon]
            print(codon, aa)

            if aa == "*":
                break
            protein.append(aa)
            print("Current protein:", protein)

    protein_sequence = "".join(protein)

    print("ORF Protein Sequence:", protein_sequence)
    print("ORF Protein Length:", len(protein), "amino acids")

    aacid_count = {}

    for a in protein:
        aacid_count[a] = aacid_count.get(a, 0) + 1

    print("ORF Amino Acid Composition:", aacid_count)

    plt.bar(aacid_count.keys(), aacid_count.values())
    plt.title("ORF Protein Amino Acid Composition")
    plt.xlabel("Amino acid")
    plt.ylabel("Frequency")
    plt.show()
