# -------------------------------
# Abgabegruppe: Gruppe 11
# Personen: Kunpeng Xiao, Arsenii Gulevich
# HU-Accountname: xiaokunp, gulevica
# -------------------------------
import time
from Bio import SeqIO
from tqdm import tqdm
import matplotlib.pyplot as plt
from collections import Counter
from tqdm import tqdm


def find_all(dna_sequence, dna_pattern):
    """
    Finds all occurrences of dna_pattern in dna_sequence using the KMP algorithm.
    """
    def build_lps(pattern):
        lps = [0 for _ in range(len(pattern))]
        j = 0
        i = 1
        while i < len(pattern):
            if pattern[i] == pattern[j]:
                j += 1
                lps[i] = j
                i += 1
            else:
                if j != 0:
                    j = lps[j - 1]
                else:
                    lps[i] = 0
                    i += 1
        return lps

    lps = build_lps(dna_pattern)
    result = []
    i = 0
    j = 0

    print("DNA Pattern:", dna_pattern)

    for index in tqdm(range(len(dna_sequence)), desc="KMP Algo Progress", unit="String"):
        if i >= len(dna_sequence):
            break

        if dna_sequence[i] == dna_pattern[j]:
            i += 1
            j += 1

        if j == len(dna_pattern):

            result.append(i - j)
            j = lps[j - 1]
        elif i < len(dna_sequence) and dna_sequence[i] != dna_pattern[j]:
            if j != 0:
                j = lps[j - 1]
            else:
                i += 1
    return result


def count_restriction_enzyme_sites(dna_sequence):
    """
    Counts recognition sites for specified restriction enzymes within dna_sequence.

    Input:
        dna_sequence = str

    Output:
        enzymes = List[str],
        sites = List[str],
        counts = List[int]
    """
    enzymes = ["EcoRI", "BamHI", "HindIII", "NotI", "I-SceI"]
    sites = ["GAATTC", "GGATCC", "AAGCTT", "GCGGCCGC", "TAGGGATAACAGGGTAAT"]
    counts = []

    # Count occurrences of each recognition site in the DNA sequence
    for site in sites:
        count = dna_sequence.count(site)
        counts.append(count)

    return enzymes, sites, counts


def compute_NotI_site_distribution(dna_sequence):
    """
    Plots the distribution of NotI restriction enzyme recognition sites within dna_sequence.
    """
    enzyme_name = "NotI Restriction Enzyme"
    enzyme_recognition_site = "GCGGCCGC"
    positions_of_sites = []
    dna_len = len(dna_sequence)
    current_search_start_index = 0
    search_done = False

    while not search_done:
        next_site_index = dna_sequence.find(enzyme_recognition_site, current_search_start_index)
        if next_site_index == -1:
            search_done = True
        else:
            positions_of_sites.append(next_site_index)
            current_search_start_index = next_site_index + 1

    figure, axis = plt.subplots()
    bins_count = 100
    axis.hist(
        positions_of_sites,
        bins=bins_count,
        edgecolor='black',
        alpha=0.75
    )

    axis.set_title(f"Distribution of {enzyme_name} Recognition Sites")
    axis.set_xlabel("Position in DNA Sequence")
    axis.set_ylabel("Frequency")
    axis.grid(True, linestyle='--', alpha=0.5)

    return axis


def find_longest_microsatellite_repeat(dna_sequence):

    trinucleotide = "AAT"
    longest_repeat = 0

    current_count = 0

    i = 0
    while i < len(dna_sequence):
        if dna_sequence[i:i+3] == trinucleotide:
            current_count += 1
            i += 3
        else:
            longest_repeat = max(longest_repeat, current_count)
            current_count = 0
            i += 1

    longest_repeat = max(longest_repeat, current_count)
    return trinucleotide, longest_repeat


def count_palindromic_sequences(dna_sequence):
    """
    Finds palindromic sequences of a specified length in dna_sequence and plots their counts.

    Input:
        dna_sequence = str

    Output:
        ax = matplotlib.axes.Axes
    """
    length = 4
    complement = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C', 'N': 'N'}

    def is_palindromic(seq):
        """Checks if a sequence is palindromic."""
        rev_complement = ''.join(complement[base] for base in reversed(seq))
        return seq == rev_complement and seq != 'NNNN'

    palindromes = []

    for i in tqdm(range(len(dna_sequence) - length + 1), desc="Finding Palindromes", unit="String"):
        substring = dna_sequence[i:i + length]
        if is_palindromic(substring):
            palindromes.append(substring)

    counts = Counter(palindromes)

    _, ax = plt.subplots(figsize=(8, 4))
    ax.bar(counts.keys(), counts.values(), color='skyblue', edgecolor='black')
    ax.set_title(f"Counts of Palindromic Sequences of Length {length}")
    ax.set_xlabel("Palindromic Sequences")
    ax.set_ylabel("Counts")
    ax.grid(axis='y', linestyle='--', alpha=0.7)

    return ax


def test_find_all(dna_sequence):
    """
    Tests the find_all function against a reference implementation to ensure correctness.

    Input:
        dna_sequence = str
    """

    # Reference function
    def _builtin_find_all(sequence, pattern):
        offsets = []
        index = sequence.find(pattern)
        while index != -1:
            offsets.append(index)
            index = sequence.find(pattern, index + 1)
        return offsets

    dna_pattern = "AGGACTCAGTCTGTCAGATACTTAGGACTCGACATGCATAAAGGAGAA"
    assert sorted(find_all(dna_sequence, dna_pattern)) == sorted(_builtin_find_all(dna_sequence, dna_pattern))

    dna_pattern = "AGGACTCAGTCTGTCAGATACTTAGGACTCGACATGCATAAAGGAGAAf"
    assert len(find_all(dna_sequence, dna_pattern)) == 0

    dna_pattern = "TCCCAGC"
    assert sorted(find_all(dna_sequence, dna_pattern)) == sorted(_builtin_find_all(dna_sequence, dna_pattern))


if __name__ == "__main__":
    # Log runtimes for competition
    runtimes = []

    # FASTA file
    sequence_file = 'sequence.fasta'

    # Parse FASTA file
    records = list(SeqIO.parse(sequence_file, 'fasta'))
    assert len(records) == 1

    # Store DNA data
    dna_sequence = str(records[0].seq)
    print("--------------Begin Task1--------------")
    # Compute sanity checks
    # test_find_all(dna_sequence)


    # Restriction enzyme sites
    '''
    EcoRI, GAATTC: 52432
    BamHI, GGATCC: 36449
    HindIII, AAGCTT: 54061
    NotI, GCGGCCGC: 209
    I-SceI, TAGGGATAACAGGGTAAT: 0
    '''
    runtimes.append(time.process_time())
    print("--------------Begin Task2--------------")
    enzymes, sites, counts = count_restriction_enzyme_sites(dna_sequence)
    runtimes[-1] = time.process_time() - runtimes[-1]

    print("Restriction enzyme sites")
    for enzyme, site, count in zip(enzymes, sites, counts):
        print(f"{enzyme}, {site}: {count}")

    # NotI distribution
    runtimes.append(time.process_time())
    print("--------------Begin Task3--------------")
    ax = compute_NotI_site_distribution(dna_sequence)
    runtimes[-1] = time.process_time() - runtimes[-1]

    plt.savefig("NotI_distribution.pdf", bbox_inches="tight")
    print("Plot Saved!")

    # Microsatellite Repeats
    runtimes.append(time.process_time())
    print("--------------Begin Task4--------------")
    microsatellite, longest_repeat = find_longest_microsatellite_repeat(dna_sequence)
    runtimes[-1] = time.process_time() - runtimes[-1]

    # Longest AAT repeat: 19
    print(f"Longest {microsatellite} repeat: {longest_repeat}")

    # Palindromic sequences
    runtimes.append(time.process_time())
    print("--------------Begin Task5--------------")
    ax = count_palindromic_sequences(dna_sequence)
    runtimes[-1] = time.process_time() - runtimes[-1]

    plt.savefig("palindromic_sequences_counts.pdf", bbox_inches="tight")
    print("Plot Saved!")

    # Competition: Set flag based on your preference
    participate_in_competition = True

    if participate_in_competition:
        for idx, runtime in enumerate(runtimes):
            print(f"Task {idx + 2}: {round(runtime, 2)} seconds")