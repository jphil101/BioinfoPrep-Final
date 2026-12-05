# Hybrid Smith-Waterman (local): the matrix is built by hand, then njswalig traces it back.

# ---------------------------------------------------------------- Part 1: the score matrix (plain Python)
seq1 = input("Enter the 1st sequence:\t").strip().upper()
seq2 = input("Enter the 2nd sequence:\t").strip().upper()
match = int(input("Enter the match score:\t"))
mismatch = int(input("Enter the mismatch score:\t"))
gap = int(input("Enter the gap penalty:\t"))

m = len(seq1)+1
n = len(seq2)+1


em = [[0]*n for i in range(m)]		# m rows (one per letter of seq1) x n columns (one per letter of seq2)
									# first row and column stay 0: no gap penalty before an alignment starts

for i in range(1,m):
	for j in range(1,n):
		consider = [0]				# the floor: a score never drops below 0
		if seq1[i-1] == seq2[j-1]:
			consider.append(em[i-1][j-1]+match)
		if seq1[i-1] != seq2[j-1]:
			consider.append(em[i-1][j-1]+mismatch)
		consider.append(em[i-1][j]+gap)
		consider.append(em[i][j-1]+gap)
		em[i][j] = max(consider)


# ---------------------------------------------------------------- Part 2: njswalig takes over
# It checks every cell of em, then prints the score matrix, the traceback matrix and every optimal alignment.
try: import njswalig
except ImportError: import os, sys; os.system(f'"{sys.executable}" -m pip install njswalig')   # install if missing

from njswalig import swalign

result = swalign.traceback(seq1, seq2, em, [match, mismatch, gap])
result.show()
