# -------------------------------
# Abgabegruppe: Gruppe 11
# Personen: Kunpeng Xiao, Arsenii Gulevich
# HU-Accountname: xiaokunp, gulevica
# -------------------------------
import time
import numpy as np
from Bio import SeqIO
from pathlib import Path
import itertools

def matrix(a, b):
    H = np.zeros((len(a) + 1, len(b) + 1), int)

    for i, j in itertools.product(range(1, H.shape[0]), range(1, H.shape[1])):
        match_replace, delete, insert = rec_formula(H, a, b, i, j)
        H[i, j] = max(match_replace, delete, insert, 0)
    return H


def s(a, b, i, j, match=1, mismatch=-1, gap=-1):
    if j < 0 or i < 0:
        return gap
    elif a[i] == b[j]:
        return match
    return mismatch


def rec_formula(H, a, b, i, j):
    match_replace = H[i - 1, j - 1] + s(a, b, i - 1, j - 1)
    delete = H[i - 1, j] + s(a, b, i - 1, -1)
    insert = H[i, j - 1] + s(a, b, -1, j - 1)
    return match_replace, delete, insert


def trace_alignment(dotplot, i, j, sub1, sub2, dna1, dna2, alignments):
    if i == 0:
        alignments.append((sub1, sub2))
        return
    if dotplot[i][j]-dotplot[i-1][j] == -1 and i-1 != 0 and j-1 != 0:

        trace_alignment(dotplot, i-1, j, dna1[i-1] + sub1, "-" + sub2, dna1, dna2, alignments)
    if dotplot[i][j]-dotplot[i][j-1] == -1 and i-1 != 0 and j-1 != 0:

        trace_alignment(dotplot, i, j-1, "-" + sub1, dna2[j-1] + sub2, dna1, dna2, alignments)
    if dotplot[i][j]-dotplot[i-1][j-1] == 1 and dna1[i-1] == dna2[j-1]:

        trace_alignment(dotplot, i-1, j-1, dna1[i-1] + sub1, dna2[j-1] + sub2, dna1, dna2, alignments)
    if dotplot[i][j]-dotplot[i-1][j-1] == -1:

        trace_alignment(dotplot, i-1, j-1, dna1[i-1] + sub1, dna2[j-1] + sub2, dna1, dna2, alignments)

def find_local_alignments(dna_sequence1, dna_sequence2, match=1, mismatch=-1, gap=-1, max_alignments=10_000):
    """
    Implements the Smith-Waterman algorithm to find all local alignments between two dna sequences.

    Input:
        dna_sequence1 = str,
        dna_sequence2 = str,
        match = int,
        mismatch = int,
        gap = int,
        max_alignments = int

    Output:
        alignments = List[Tuple[str,str]],
        max_score = int
    """
    alignments = []
    max_score = 0

    # Erstellung des Matrixes
    dotplots = np.zeros((len(dna_sequence1)+1, len(dna_sequence2)+1))
    for i in range(len(dna_sequence1)):
        for j in range(len(dna_sequence2)):
            if dna_sequence1[i] == dna_sequence2[j]:
                dotplots[i+1][j+1] = max(dotplots[i][j + 1] - 1, dotplots[i][j] - 1, dotplots[i + 1][j] - 1, 0, dotplots[i][j]+1)
                if dotplots[i+1][j+1] > max_score:
                    max_score = dotplots[i+1][j+1]
            else:
                dotplots[i+1][j+1] = max(dotplots[i][j + 1] - 1, dotplots[i][j] - 1, dotplots[i + 1][j] - 1, 0)

    print(dotplots)

    # Traceback und die Erstellung des alignments
    for i in range(len(dna_sequence1)):
        for j in range(len(dna_sequence2)):
            if max_score == dotplots[i+1][j+1]:
                trace_alignment(dotplots, i+1, j+1, "", "", dna_sequence1, dna_sequence2, alignments)

    print(alignments)

    return alignments, max_score


def compute_hemoglobin_ranking():
    """
    Computes a ranking (most similar to least similar) of hemoglobin gene conservation between human and animals.

    Output:
        ranking = List[str],
        scores = List[int]
    """

    # FASTA file
    human_file = Path("Hemoglobin") / "human.fasta"
    comparates = ("catfish", "chimpanzee", "cow", "rat")
    human_seq = list(SeqIO.parse(human_file, 'fasta'))
    assert len(human_seq) == 1
    human_seq = str(human_seq[0].seq)

    ranking = []
    scores = []

    for comparate in comparates:
        comparate_file = Path("Hemoglobin") / f"{comparate}.fasta"
        comparate_seq = list(SeqIO.parse(comparate_file, 'fasta'))
        assert len(comparate_seq) == 1
        comparate_seq = str(comparate_seq[0].seq)

        H = matrix(human_seq, comparate_seq)
        score = np.max(H)

        ranking.append(comparate)
        scores.append(int(score))

    # Sort the ranking and scores based on scores in descending order
    ranking = [x for _, x in sorted(zip(scores, ranking), reverse=True)]
    scores.sort(reverse=True)

    return ranking, scores


def compute_most_similar_hemoglobin_alignments():
    """
    Computes local alignments of hemoglobin gene between human and most similiar animal (regarding the ranking).

    Output:
        alignments = List[Tuple[str,str]],
        max_score = int
    """
    human_file = Path("Hemoglobin") / "human.fasta"
    comparate_file = Path("Hemoglobin") / "chimpanzee.fasta"

    human_seq = list(SeqIO.parse(human_file, 'fasta'))
    assert len(human_seq) == 1
    human_seq = str(human_seq[0].seq)

    comparate_seq = list(SeqIO.parse(comparate_file, 'fasta'))
    assert len(comparate_seq) == 1
    comparate_seq = str(comparate_seq[0].seq)

    alignments, max_score = find_local_alignments(human_seq, comparate_seq, max_alignments=3)

    return alignments, max_score

def test_find_local_alignments():
    """
    Tests the test_find_local_alignments function against a reference result to ensure correctness.

    Input:
        dna_sequence = str
    """
    seq1 = "GATTACA"
    seq2 = "AAGATCAA"

    alignments, score = find_local_alignments(seq1, seq2, max_alignments=10)

    assert len(alignments) == 5
    assert score == 3

    assert ('GATTACA', 'GATCA-A') in alignments
    assert ('GATTACA', 'GAT--CA') in alignments
    assert ('GATTACA', 'GA-T-CA') in alignments


if __name__ == "__main__":
    # Log runtimes for competition
    runtimes = []

    # Compute sanity checks
    test_find_local_alignments()

    # Hemoglobin ranking with different animals
    runtimes.append(time.perf_counter())
    ranking, scores = compute_hemoglobin_ranking()
    runtimes[-1] = time.perf_counter() - runtimes[-1]

    print(f"Ranking: {ranking}")
    print(f"Scores: {scores}")
    assert scores == [1542, 650, 519, 166]

    # Hemoglobin alignments with most similar animal
    runtimes.append(time.perf_counter())
    alignments, score = compute_most_similar_hemoglobin_alignments()
    runtimes[-1] = time.perf_counter() - runtimes[-1]

    print(f"Found {len(alignments)} optimal alignments with maximal score: {score}")
    assert score == 1542

    print("Examples:")
    for idx, (align1, align2) in enumerate(alignments[:3]):
        print(f"\nAlignment {idx+1}:")
        print("Sequence 1 Alignment: ", align1)
        print("Sequence 2 Alignment: ", align2)

    # Competition: Set flag based on your preference
    participate_in_competition = True

    if participate_in_competition:
        print(f"\nRuntimes:")

        for idx, runtime in enumerate(runtimes):
            print(f"Task {idx+2}: {round(runtime, 2)} seconds")