"""Rebuild the matrices of orders 45 and 55 from the circulant first rows in the note and compare them with the files.

circ(c) has entry c[(j - i) mod p] in row i, column j. N lists the positions of the entries -1 of each first row.
usage: python construct.py        (run from the folder that contains the matrix files)
"""

N45 = [[{0, 3, 5, 7, 8, 11, 13, 14}, {0, 1, 3, 4, 7, 8, 13, 14}, {2, 3, 5, 7, 8, 9, 10, 11, 12, 13, 14}],
       [{2, 3, 4, 8, 10, 11, 13, 14}, {1, 2, 5, 6, 7, 8, 9, 10, 11, 12, 14}, {3, 4, 7, 9, 10, 11, 12, 14}],
       [{2, 3, 4, 14}, {0, 1, 4, 6, 8, 9, 13}, {0, 1, 5, 6, 7, 9, 12}]]
N55 = [[{0, 1, 2, 3, 5, 6, 7, 9, 12, 14, 17}, {2, 4, 5, 6, 7, 9, 12, 15, 16}, {0, 2, 6, 7, 8, 11, 12, 14, 15, 16, 17}],
       [{1, 6, 7, 8, 9, 10, 11, 15, 16}, {2, 3, 5, 8, 9, 15, 17}, {2, 6, 9, 11, 13, 14, 16}],
       [{1, 4, 7, 10, 11, 15, 17}, {0, 1, 2, 4, 5, 6, 11, 13, 14, 15, 16}, {0, 1, 2, 3, 8, 11, 13, 14, 17}]]


def block_circulant(N, p):
    k = len(N)
    return [[-1 if (J - I) % p in N[a][b] else 1
             for b in range(k) for J in range(p)]
            for a in range(k) for I in range(p)]


def load(path):
    return [[1 if c == "+" else -1 for c in l.strip()] for l in open(path, encoding="utf-8") if l.strip()]


M45 = block_circulant(N45, 15)
M55 = [row + [1] for row in block_circulant(N55, 18)] + [[1] * 36 + [-1] * 18 + [-1]]
for n, M in ((45, M45), (55, M55)):
    same = M == load(f"maxdet_{n}.txt")
    print(f"order {n}: rebuilt matrix equals maxdet_{n}.txt: {same}")
    assert same
