"""Synthetic circular sequences with known properties, and a reference ORF
finder. Used by stress_test.py. Shares no code with circuclust.

All randomness comes from the random.Random passed in, so data are
reproducible from the seed.
"""

NT = "ACGT"
STOPS = ("TAA", "TAG", "TGA")
CODONS = [a + b + c for a in NT for b in NT for c in NT]
SENSE = [c for c in CODONS if c not in STOPS]
_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s):
    return s.translate(_COMP)[::-1]


def rotate(s, n):
    n %= len(s)
    return s[n:] + s[:n]


def is_rotation(a, b):
    """True if a is b rotated, on the same strand."""
    return len(a) == len(b) and a.upper() in (b + b).upper()


def is_rotation_either(a, b):
    return is_rotation(a, b) or is_rotation(a, revcomp(b))


def rand_seq(rng, n):
    return "".join(rng.choice(NT) for _ in range(n))


def substitute(rng, s, positions):
    """Change the letter at each position (always to a different letter)."""
    t = list(s)
    for p in positions:
        t[p] = rng.choice([c for c in NT if c != t[p]])
    return "".join(t)


def mutate_subs(rng, s, count):
    """Exactly count substitutions at distinct random positions."""
    return substitute(rng, s, rng.sample(range(len(s)), count))


def mutate_indels(rng, s, count, maxlen=3):
    """count insertions or deletions. Returns the sequence and the numbers of
    letters inserted and deleted."""
    inserted = deleted = 0
    for _ in range(count):
        n = rng.randint(1, maxlen)
        p = rng.randrange(len(s) - n)
        if rng.random() < 0.5:
            s = s[:p] + s[p + n:]
            deleted += n
        else:
            s = s[:p] + rand_seq(rng, n) + s[p:]
            inserted += n
    return s, inserted, deleted


def shuffle_circle(rng, s):
    """Random rotation and strand. Returns the sequence and the strand."""
    s = rotate(s, rng.randrange(len(s)))
    if rng.random() < 0.5:
        return s, "+"
    return revcomp(s), "-"


# ---------------------------------------------------------------- ORFs
# An ORF runs from an ATG up to the next STOP in the circle, or back to
# itself if its frame has no STOP. Length is in codons, without the STOP.

def orf_length(s, pos):
    """Codons from pos (plus strand, circular) to the first STOP."""
    L = len(s)
    frame_len = L // 3 if L % 3 == 0 else L
    d = s + s[:2]
    for n in range(frame_len):
        q = (pos + 3 * n) % L
        if d[q:q + 3] in STOPS:
            return n
    return frame_len


def longest_orfs(s):
    """Reference answer by brute force: (length, list of (strand, pos)) of all
    ATGs which start an ORF of maximal length. pos is on the given strand."""
    best, where = 0, []
    for strand, t in (("+", s), ("-", revcomp(s))):
        d = t + t[:2]
        p = d.find("ATG")
        while p >= 0:
            n = orf_length(t, p)
            if n > best:
                best, where = n, []
            if n == best:
                where.append((strand, p))
            p = d.find("ATG", p + 1)
    return best, where


def planted_orf(rng, codons, filler, minus, wrap):
    """Circular sequence with one longest ORF at a position known by
    construction. Returns (sequence, the rotation which starts at its ATG)."""
    while True:
        body = [rng.choice(SENSE) for _ in range(codons - 1)]
        # In-frame ATGs, which must not be mistaken for the start.
        for i in rng.sample(range(codons - 1), 4):
            body[i] = "ATG"
        orf = "ATG" + "".join(body)
        rotated = orf + rng.choice(STOPS) + rand_seq(rng, filler) + "TAA"
        if longest_orfs(rotated) == (codons, [("+", 0)]):
            break
    L = len(rotated)
    if wrap:        # sequence starts inside the ORF
        n = rng.randrange(1, 3 * codons)
    else:           # sequence starts outside the ORF
        n = rng.randrange(3 * codons + 3, L)
    s = rotate(rotated, n)
    return (revcomp(s) if minus else s), rotated


def endless_frame(rng, codons, minus):
    """Length divisible by 3, one frame has ATGs and no STOP."""
    c = [rng.choice(SENSE) for _ in range(codons)]
    for i in rng.sample(range(codons), 3):
        c[i] = "ATG"
    s = rotate("".join(c), rng.randrange(3 * codons))
    return revcomp(s) if minus else s


def endless_all(rng, length, minus):
    """Length not divisible by 3 and no STOP at any position, so an ORF goes
    three times around the circle."""
    assert length % 3 != 0
    while True:
        s = "ATG"
        while len(s) < length:
            c = rng.choice(NT)
            if s[-2:] + c not in STOPS:
                s += c
        d = s + s[:2]
        if not any(x in d for x in STOPS):
            break
    s = rotate(s, rng.randrange(length))
    return revcomp(s) if minus else s


def no_orf(rng, length):
    """No ATG on either strand."""
    while True:
        s = ""
        while len(s) < length:
            c = rng.choice(NT)
            if s[-2:] + c not in ("ATG", "CAT"):
                s += c
        d = s + s[:2]
        if "ATG" not in d and "CAT" not in d:
            return s


# ---------------------------------------------------------------- FASTA

def write_fasta(path, records, width=80):
    with open(path, "w") as f:
        for label, seq in records:
            f.write(">%s\n" % label)
            for i in range(0, len(seq), width):
                f.write(seq[i:i + width] + "\n")


def read_fasta(path):
    records = []
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                records.append([line[1:], []])
            elif line:
                records[-1][1].append(line)
    return [(label, "".join(parts)) for label, parts in records]
