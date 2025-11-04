# -------------------------------
# Abgabegruppe: Gruppe 11
# Personen: Kunpeng Xiao, Arsenii Gulevich
# HU-Accountname: xiaokunp, gulevica
# -------------------------------
import time
from Bio import SeqIO
from tqdm import tqdm


def build_suffix_array(dna_sequence):
    """
    Constructs a suffix array for a given DNA sequence using the Manber and Myers algorithm.
    This version provides more explicit steps and intermediate variable usage.

    Input:
        dna_sequence = str, the DNA sequence to build the suffix array for.

    Output:
        result = List[int], the suffix array.
    """
    n = len(dna_sequence)  # Get the length of the DNA sequence
    k = 1  # Initial comparison length
    sa = list(range(n))  # Initialize the suffix array as a list of indices [0, 1, ..., n-1]

    rank = [ord(c) for c in dna_sequence] + [-1]
    temp = [0] * n

    with tqdm(total=n.bit_length(), desc="Building Suffix Array", unit="step") as pbar:
        while k < n:
            sa.sort(key=lambda x: (rank[x], rank[x + k] if x + k < n else -1))
            temp[sa[0]] = 0

            for i in range(1, n):
                prev = sa[i - 1]  #previous suffix index
                curr = sa[i]  #current suffix index

                prev_rank = rank[prev]
                prev_rank_k = rank[prev + k] if prev + k < n else -1

                curr_rank = rank[curr]
                curr_rank_k = rank[curr + k] if curr + k < n else -1

                if prev_rank != curr_rank or prev_rank_k != curr_rank_k:
                    temp[curr] = temp[prev] + 1
                else:
                    temp[curr] = temp[prev]
            rank[:] = temp
            k *= 2
            pbar.update(1)

    return sa


def find_all(dna_sequence, suffix_array, dna_pattern):
    """
    Implements the binary search algorithm to efficiently find all occurrences of dna_pattern within dna_sequence using its suffix array,
    with progress bars for the binary search steps.

    Input:
        dna_sequence = str,
        suffix_array = List[int],
        dna_pattern = str

    Output:
        result = List[int]
    """
    result = []
    n = len(dna_sequence)
    m = len(dna_pattern)
    l, r = 0, n

    total_steps = n.bit_length()

    while l < r:
        mid = (l + r) // 2
        if dna_sequence[suffix_array[mid]:suffix_array[mid] + m] < dna_pattern:
            l = mid + 1
        else:
            r = mid

    start = l
    r = n

    while l < r:
        mid = (l + r) // 2
        if dna_sequence[suffix_array[mid]:suffix_array[mid] + m] <= dna_pattern:
            l = mid + 1
        else:
            r = mid

    for i in range(start, r):
        if dna_sequence[suffix_array[i]:suffix_array[i] + m] == dna_pattern:
            result.append(suffix_array[i])

    return result


def find_protein_coding_genes(dna_sequence, suffix_array):
    """
    Locates the position of protein coding genes within dna_sequence using its suffix array.

    Input:
        dna_sequence = str,
        suffix_array = List[int]

    Output:
        genes = List[str],
        offsets = List[int]
    """
    gene_files = {
        "white (w)": "white (w).fasta",
        "sex-lethal (sxl)": "sex-lethal (sxl).fasta"
    }

    genes = []
    offsets = []

    for gene_name, file_path in gene_files.items():
        records = list(SeqIO.parse(file_path, 'fasta'))
        assert len(records) == 1, f"File {file_path} should contain exactly one sequence"
        gene_sequence = str(records[0].seq)

        matches = find_all(dna_sequence, suffix_array, gene_sequence)
        if matches:
            genes.append(gene_name)
            offsets.extend(matches)

    return genes, offsets


def test_find_all(dna_sequence, suffix_array):
    """
    Tests the find_all function against a reference implementation to ensure correctness.

    Input:
        dna_sequence = str
        suffix_array = List[int]
    """

    # Reference function
    def _builtin_find_all(sequence, pattern):
        offsets = []
        index = sequence.find(pattern)
        while index != -1:
            offsets.append(index)
            index = sequence.find(pattern, index + 1)
        return offsets

    dna_pattern = "CCGCCCATCGCGATTCATCGACACAGAGGGCAAGGTGCGCAAACCGGAGTACTTCATACCC"
    assert sorted(find_all(dna_sequence, suffix_array, dna_pattern)) == sorted(
        _builtin_find_all(dna_sequence, dna_pattern))

    dna_pattern = "ACCGCTGACATAAAGTAGATCGCTGTTGTTATGf"
    assert len(find_all(dna_sequence, suffix_array, dna_pattern)) == 0

    dna_pattern = "GTCTC"
    assert sorted(find_all(dna_sequence, suffix_array, dna_pattern)) == sorted(
        _builtin_find_all(dna_sequence, dna_pattern))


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

    # Build suffix array
    runtimes.append(time.perf_counter())

    print("-----------Building Suffix Array-----------")
    suffix_array = build_suffix_array(dna_sequence)

    runtimes[-1] = time.perf_counter() - runtimes[-1]
    assert len(suffix_array) == len(dna_sequence)

    # Compute sanity checks
    runtimes.append(time.perf_counter())
    test_find_all(dna_sequence, suffix_array)
    runtimes[-1] = time.perf_counter() - runtimes[-1]

    # Find protein coding genes
    runtimes.append(time.perf_counter())
    genes, offsets = find_protein_coding_genes(dna_sequence, suffix_array)
    runtimes[-1] = time.perf_counter() - runtimes[-1]

    for gene, offset in zip(genes, offsets):
        print(f"{gene}: {offset}")

    # Competition: Set flag based on your preference
    participate_in_competition = True

    if participate_in_competition:
        for idx, runtime in enumerate(runtimes):
            print(f"Task {2 * idx + 1}: {round(runtime, 2)} seconds")
