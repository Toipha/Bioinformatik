# # -------------------------------
# # Abgabegruppe: Gruppe 11
# # Personen: Kunpeng Xiao, Arsenii Gulevich
# # HU-Accountname: xiaokunp, gulevica
# # -------------------------------
# import time
# from Bio import SeqIO
# from itertools import product
#
#
# def word_value(word):
#     value = 0
#     for letter in range(len(word)):
#         index = -1*(letter+1)
#         if word[index] == 'A':
#             value += 0
#         if word[index] == 'G':
#             value += 1 * pow(4, (index+1)*-1)
#         if word[index] == 'C':
#             value += 2 * pow(4, (index+1)*-1)
#         if word[index] == 'T':
#             value += 3 * pow(4, (index+1)*-1)
#     return value
#
#
# def generate_words(sequence, word_length):
#     '''
#     Generates all possible subwords of length word_length from sequence.
#
#     Input:
#         sequence = str,
#         word_length = int
#
#     Output:
#         words = List[str]
#     '''
#     print("Generating words...")
#     words = []
#     for i in range(len(sequence)-word_length+1):
#         words.append((i, sequence[i:i+word_length]))
#
#     words_hash = [-1] * pow(4, word_length)
#     for word in words:
#         word_index = word_value(word[1])
#         if words_hash[word_index] == -1:
#             words_hash[word_index] = ([word[0]], word[1])
#         else:
#             words_hash[word_index][0].append(word[0])
#
#     words = words_hash
#     return words
#
#
# def search_sequence(words, sequence, threshold, scoring_matrix):
#     '''
#     Searches for matches of words in sequence. Returns tuples of matching words
#     with a score above or equal to the threshold and their offsets.
#
#     Input:
#         words = List[str],
#         sequence = str,
#         threshold = int,
#         scoring_matrix = Dict[Tuple[str,str],int]
#
#     Output:
#         hits = List[Tuple[str, int, words[0]]]
#     '''
#     print("Searching Sequence...")
#     hits = []
#     thre = threshold
#     sm = scoring_matrix
#     for i in range(len(sequence)):
#         db_word_value = word_value(sequence[i:i+3])
#         if words[db_word_value] != -1:
#             hits.append((sequence[i:i+3], i, words[db_word_value][0]))
#
#     return hits
#
#
# def extend_hit(query_sequence, db_sequence, hit_position_query, hit_position_db, word_length, scoring_matrix):
#     '''
#     Extends a hit (matching word) to find its maximal segment pair.
#
#     Input:
#         query_sequence = str,
#         db_sequence = str,
#         hit_position_query = int,
#         hit_position_db = int,
#         word_length = int,
#         scoring_matrix = Dict[Tuple[str,str],int]
#
#     Output:
#         alignment = Dict[str, int],
#         max_score = int
#     '''
#     max_score = 0
#     current_score = 0
#
#     left_ext_query = hit_position_query
#     right_ext_query = hit_position_query + word_length - 1
#
#     left_ext_db = hit_position_db
#     right_ext_db = hit_position_db + word_length -1
#
#     while left_ext_query > 0 and left_ext_db > 0:
#         left_ext_query -= 1
#         left_ext_db -= 1
#         current_score += scoring_matrix[(query_sequence[left_ext_query], db_sequence[left_ext_db])]
#         if current_score > max_score:
#             max_score = current_score
#         else:
#             left_ext_query += 1
#             left_ext_db += 1
#             current_score -= scoring_matrix[(query_sequence[left_ext_query], db_sequence[left_ext_db])]
#             break
#
#     while right_ext_query < len(query_sequence)-1 and right_ext_db < len(db_sequence)-1:
#         right_ext_query += 1
#         right_ext_db += 1
#         current_score += scoring_matrix[(query_sequence[right_ext_query], db_sequence[right_ext_db])]
#         if current_score > max_score:
#             max_score = current_score
#         else:
#             right_ext_query -= 1
#             right_ext_db -= 1
#             current_score -= scoring_matrix[(query_sequence[left_ext_query], db_sequence[left_ext_db])]
#             break
#
#     alignment = {
#         'query_start': left_ext_query,
#         'db_start': left_ext_db,
#         'query_end': right_ext_query,
#         'db_end': right_ext_db,
#         'length': right_ext_query - left_ext_query + 1
#     }
#
#     # print(alignment["length"], max_score + word_length)
#     return alignment, max_score + word_length
#
#
# def blast(query_sequence, db_sequences, scoring_matrix, word_length=3, threshold=1, alphabet='ACGT', top_k=10):
#     '''
#     Executes the BLAST algorithm. Returns best top_k maximal segment pairs with descending score.
#
#     Input:
#         query_sequence = str,
#         db_sequences = List[Tuple[str,str]],
#         word_length = int,
#         threshold = int,
#         scoring_matrix = Dict[Tuple[str,str],int]
#         alphabet = str,
#         top_k = int
#
#     Output:
#         msps = List[Tuple[str, Dict[str,int], int]]
#     '''
#     msps = []
#     words = generate_words(query_sequence, word_length)
#     for i in range(len(db_sequences)):
#         db_name = db_sequences[i][0]
#         print("------------------------------------------------")
#         print(db_name)
#         db_sequence = db_sequences[i][1]
#         hits = search_sequence(words, db_sequence, threshold, scoring_matrix)
#         print("Extending hits...")
#         print("------------------------------------------------\n")
#         for hit in hits:
#             for pos in hit[2]:
#                 if len(msps) == 0 or hit[1] + word_length - 1 > msps[-1][1]['db_end']:
#                     alignment, max_score = extend_hit(query_sequence, db_sequence, pos, hit[1], word_length, scoring_matrix)
#                     if max_score >= 3:
#                         msps.append((db_name, alignment, max_score))
#
#     msps.sort(key=lambda x: x[2], reverse=True)
#
#     return msps[:top_k]
#
#
# def find_blaTEM1_msps(scoring_matrix):
#     '''
#     Searches for blaTEM-1 gene in 10 different bacteria sequences using BLAST.
#
#     Output:
#         msps = List[Tuple[str, Dict[str,int], int]]
#     '''
#     blaTEM1_file = 'blaTEM-1.fasta'
#     db_sequence_names = (
#         'escherichia_coli', 'klebsiella_pneumoniae', 'proteus_mirabilis', 'salmonella_enterica', 'enterobacter_cloacae',
#         'haemophilus_influenzae', 'serratia_marcescens', 'pseudomonas_aeruginosa', 'acinetobacter_baumannii',
#         'citrobacter_freundii'
#     )
#
#     # msps = []
#     query_sequence = str(SeqIO.read(blaTEM1_file, "fasta").seq)
#     db_sequences = [(item, str(SeqIO.read(item + ".fasta", "fasta").seq)) for item in db_sequence_names]
#
#     msps = blast(query_sequence, db_sequences, scoring_matrix)
#
#     return msps
#
#
# def test_blast(scoring_matrix):
#     """
#     Tests the BLAST function to ensure correctness.
#
#     Input:
#         scoring_matrix = Dict[Tuple[str,str],int]
#     """
#     query_sequence = "ATGCG"
#     db_sequences = [("test", "ATGACGATGCGT")]
#
#     msps = blast(query_sequence, db_sequences, scoring_matrix)
#     best_msp, second_best_msp = msps[0], msps[1]
#
#     assert best_msp[1] == {'query_start': 0, 'db_start': 6, 'query_end': 4, 'db_end': 10, 'length': 5}
#     assert second_best_msp[1] == {'query_start': 0, 'db_start': 0, 'query_end': 2, 'db_end': 2, 'length': 3}
#
#
# if __name__ == "__main__":
#     # Scoring matrix
#     scoring_matrix = {
#         ('A', 'A'): 1,
#         ('C', 'C'): 1,
#         ('G', 'G'): 1,
#         ('T', 'T'): 1,
#         ('A', 'C'): -1,
#         ('A', 'G'): -1,
#         ('A', 'T'): -1,
#         ('C', 'A'): -1,
#         ('C', 'G'): -1,
#         ('C', 'T'): -1,
#         ('G', 'A'): -1,
#         ('G', 'C'): -1,
#         ('G', 'T'): -1,
#         ('T', 'A'): -1,
#         ('T', 'C'): -1,
#         ('T', 'G'): -1,
#     }
#
#     # Compute sanity checks
#     test_blast(scoring_matrix)
#
#     # Compute MSPs for blaTEM-1
#     runtime = time.perf_counter()
#     msps = find_blaTEM1_msps(scoring_matrix)
#     runtime = time.perf_counter() - runtime
#
#     # Show results
#     for seq_name, alignment, score in msps:
#         print(
#             f"Sequence: {seq_name}: Alignment: Query Start={alignment['query_start']}, Query End={alignment['query_end']}, "
#             f"DB Start={alignment['db_start']}, DB End={alignment['db_end']}, "
#             f"Länge={alignment['length']}, Score={score}")
#
#     # Competition: Set flag based on your preference
#     participate_in_competition = True
#
#     if participate_in_competition:
#         print(f"\nTask 4: {round(runtime, 2)} seconds")

def bad_character_heuristic(pattern, alphabet="AGCT"):
    """ 预处理坏字符规则（BCR），适用于字母表 {A, G, C, T} """
    bad_char = {char: -1 for char in alphabet}  # 只存储 AGCT
    for i in range(len(pattern)):
        bad_char[pattern[i]] = i  # 记录模式串中字符的最右位置
    return bad_char


def good_suffix_heuristic(pattern):
    """ 预处理好后缀规则（GSR），计算 L'(i) 表 """
    m = len(pattern)
    L_prime = [0] * m
    z_suffix = [0] * m  # Z-Box 方法计算模式串的后缀匹配信息

    # 计算 Z-Box
    r, l = 0, 0
    for i in range(m - 1, -1, -1):
        if i > r:
            k = i - l
            if z_suffix[k] < r - i + 1:
                z_suffix[i] = z_suffix[k]
            else:
                l = i
                r = max(r, i)
                while r >= 0 and (m - (r - i) - 1) >= 0 and pattern[r] == pattern[m - (r - i) - 1]:
                    r -= 1
                z_suffix[i] = i - r
        else:
            l = r = i
            while r >= 0 and (m - (r - i) - 1) >= 0 and pattern[r] == pattern[m - (r - i) - 1]:
                r -= 1
            z_suffix[i] = i - r

    # 计算 L'(i)
    for i in range(m - 1):
        j = m - z_suffix[i]
        if 0 <= j < m:  # 确保 j 在合法范围内
            L_prime[j] = i + 1

    return L_prime

def boyer_moore_search(text, pattern):
    """ Boyer-Moore 搜索，适用于 DNA 序列 (AGCT) """
    m, n = len(pattern), len(text)
    if m == 0 or n == 0 or m > n:
        return []  # 无匹配

    bad_char = bad_character_heuristic(pattern)
    good_suffix = good_suffix_heuristic(pattern)
    matches = []  # 记录匹配位置

    s = 0  # 当前模式串在文本中的偏移量
    while s <= n - m:
        j = m - 1  # 从模式串的最后一个字符开始匹配

        # 从右向左匹配
        while j >= 0 and pattern[j] == text[s + j]:
            j -= 1

        if j < 0:  # 匹配成功
            matches.append(s)
            s += (good_suffix[0] if good_suffix[0] > 0 else m)  # 按照 GSR 规则滑动
        else:
            shift_bc = j - bad_char.get(text[s + j], -1)  # 计算坏字符规则的滑动步长
            shift_gs = good_suffix[j] if j < m - 1 else 1  # 计算好后缀规则的滑动步长
            s += max(shift_bc, shift_gs)  # 选择最大的滑动步长

    return matches

# 测试代码
text = "AGCTAGCTAGCTAGCTAGCTAGCT"
pattern = "AGCT"
print(boyer_moore_search(text, pattern))  # 输出: [0, 4, 8, 12, 16, 20]
