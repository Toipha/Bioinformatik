# -------------------------------
# Abgabegruppe: Gruppe 11
# Personen: Kunpeng Xiao, Arsenii Gulevich
# HU-Accountname: xiaokunp, gulevica
# -------------------------------
import time
from Bio import SeqIO
import itertools
import numpy as np
from pathlib import Path

match = 1
mismatch = -1
gap = -1


def matrix(a, b):
    H = np.zeros((len(a) + 1, len(b) + 1), int)

    for i, j in itertools.product(range(1, H.shape[0]), range(1, H.shape[1])):
        match_replace, delete, insert = rec_formula(H, a, b, i, j)
        H[i, j] = max(match_replace, delete, insert, 0)
    return H


def s(a, b, i, j, match=match, mismatch=mismatch, gap=gap):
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

def find_local_alignments(dna_sequence1, dna_sequence2, match=match, mismatch=mismatch, gap=gap, max_alignments=10_000):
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

    def traceback(H, a, b):
        result = []

        max_indices = np.argwhere(H == np.amax(H)).tolist()
        max_score = H[max_indices[0][0], max_indices[0][1]]

        while max_indices:
            alignments = []
            # find the indices of the global optimum
            i_max, j_max = max_indices.pop()

            task = {
                'i': i_max,
                'j': j_max,
                'a_aligned': '',
                'b_aligned': ''
            }

            alignments.append(task)

            while alignments:
                task = alignments.pop()
                i = task['i']
                j = task['j']
                a_aligned = task['a_aligned']
                b_aligned = task['b_aligned']
                if H[i, j] != 0:
                    match_replace, delete, insert = rec_formula(H, a, b, i, j)
                    if max(match_replace, delete, insert) == delete:
                        alignments.append({
                            'i': i - 1,
                            'j': j,
                            'a_aligned': a[i - 1] + a_aligned,
                            'b_aligned': '-' + b_aligned
                        })
                    if max(match_replace, delete, insert) == insert:
                        alignments.append({
                            'i': i,
                            'j': j - 1,
                            'a_aligned': '-' + a_aligned,
                            'b_aligned': b[j - 1] + b_aligned
                        })
                    if max(match_replace, delete, insert) == match_replace:
                        alignments.append({
                            'i': i - 1,
                            'j': j - 1,
                            'a_aligned': a[i - 1] + a_aligned,
                            'b_aligned': b[j - 1] + b_aligned
                        })
                else:
                    result.append((a_aligned, b_aligned, max_score))
                if len(result) >= max_alignments:
                    break

        return result

    def smith_waterman(a, b):
        a, b = a.upper(), b.upper()
        H = matrix(a, b)
        alignments_and_scores = traceback(H, a, b)
        alignments = [(a, b) for a, b, _ in alignments_and_scores]
        max_score = max([score for _, _, score in alignments_and_scores])
        return alignments, max_score

    return smith_waterman(dna_sequence1, dna_sequence2)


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
    print(human_seq)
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

    assert score == 3

    assert ('GATTACA', 'GATCA-A') in alignments
    assert ('GATTACA', 'GAT--CA') in alignments
    assert ('GATTACA', 'GA-T-CA') in alignments

    assert len(alignments) == 5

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
