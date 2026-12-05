import sys

MATCH = 1
MISMATCH = -1
GAP = -2


def needleman_wunsch(s1, s2, match=MATCH, mismatch=MISMATCH, gap=GAP):
    n, m = len(s1), len(s2)

    dp = [[0] * (m + 1) for _ in range(n + 1)]

    for i in range(n + 1):
        dp[i][0] = i * gap
    for j in range(m + 1):
        dp[0][j] = j * gap

    for i in range(1, n + 1):
        for j in range(1, m + 1):
            score = match if s1[i - 1] == s2[j - 1] else mismatch
            dp[i][j] = max(
                dp[i - 1][j - 1] + score,
                dp[i - 1][j] + gap,
                dp[i][j - 1] + gap,
            )

    aligned1, aligned2 = [], []
    i, j = n, m
    while i > 0 or j > 0:
        if i > 0 and j > 0:
            score = match if s1[i - 1] == s2[j - 1] else mismatch
            if dp[i][j] == dp[i - 1][j - 1] + score:
                aligned1.append(s1[i - 1])
                aligned2.append(s2[j - 1])
                i -= 1
                j -= 1
                continue
        if i > 0 and dp[i][j] == dp[i - 1][j] + gap:
            aligned1.append(s1[i - 1])
            aligned2.append("-")
            i -= 1
        else:
            aligned1.append("-")
            aligned2.append(s2[j - 1])
            j -= 1

    return "".join(reversed(aligned1)), "".join(reversed(aligned2)), dp


def print_matrix(dp, s1, s2):
    cols = ["-"] + list(s2)
    print("    " + "".join(f"{c:>5}" for c in cols))
    for i, row in enumerate(dp):
        label = "-" if i == 0 else s1[i - 1]
        print(f"{label:>3} " + "".join(f"{v:>5}" for v in row))


def main():
    s1, s2 = "ATCCGTTAC", "CGAT"
    if len(sys.argv) == 3:
        s1, s2 = sys.argv[1].upper(), sys.argv[2].upper()

    print(f"Sequence 1: {s1}")
    print(f"Sequence 2: {s2}")
    print(f"Scoring : match={MATCH:+d}, mismatch={MISMATCH:+d}, gap={GAP:+d}\n")

    a1, a2, dp = needleman_wunsch(s1, s2)

    print("Scoring Matrix:")
    print_matrix(dp, s1, s2)

    match_line = "".join("|" if a == b else " " for a, b in zip(a1, a2))

    print("\nAlignment:")
    print(f"  {a1}")
    print(f"  {match_line}")
    print(f"  {a2}")
    print(f"\nAlignment score: {dp[len(s1)][len(s2)]}")


if __name__ == "__main__":
    main()