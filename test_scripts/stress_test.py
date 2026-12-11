#!/usr/bin/env python3
"""Stress test circuclust on synthetic data where the answer is known.

  ./stress_test.py                     all tests, one seed
  ./stress_test.py --runs 10           ten consecutive seeds
  ./stress_test.py --seed 7 -t cluster tests with "cluster" in the name
  ./stress_test.py --list
  ./stress_test.py --binary PATH       default ../bin/circuclust

Expected results follow from how the data were made (planted hits, clusters
and ORFs) or from independent reference code in synth.py. Files of failed
tests are kept; each failure is printed with the command to reproduce it.
Exit status is 0 if everything passed. Needs Python 3.6+ only.

Bugs which have been found but not fixed are listed in KNOWN. They are counted
and shown as "known", and are errors only with --strict. After fixing one,
delete it from KNOWN, so that it becomes an ordinary check.
"""
import argparse
import os
import random
import re
import shutil
import subprocess
import sys
import tempfile
import time

import synth as sy

# name: description, see check_known
KNOWN = {
}

TESTS = []


def test(fn):
    TESTS.append(fn)
    return fn


class Failed(Exception):
    pass


class Hit:
    """One H record of -search -tsvout."""
    def __init__(self, f):
        self.q, self.t, self.pctid = f[1], f[2], float(f[3])
        self.start, self.strand = int(f[4]), f[5]

    def __repr__(self):
        return "%s>%s %.1f%% start=%d%s" % (
            self.q, self.t, self.pctid, self.start, self.strand)


class Ctx:
    def __init__(self, binary, folder, rng, strict=False):
        self.binary, self.dir, self.rng = binary, folder, rng
        self.errors, self.checks, self.cmds = [], 0, []
        self.strict, self.known = strict, {}

    def path(self, name):
        return os.path.join(self.dir, name)

    def check(self, ok, msg):
        self.checks += 1
        if not ok:
            self.errors.append("%s   [%s]" % (msg, self.cmds[-1] if self.cmds else ""))
        return ok

    def check_known(self, issue, ok, msg):
        """A check which fails because of an issue in KNOWN."""
        if ok or self.strict or issue not in KNOWN:
            return self.check(ok, "%s: %s" % (issue, msg))
        self.checks += 1
        self.known.setdefault(issue, "%s   [%s]" % (msg, self.cmds[-1]))
        return False

    def fasta(self, name, records):
        sy.write_fasta(self.path(name), records)
        return name

    def run(self, args, unused=()):
        """Run circuclust in the test folder. Fails on a crash, or if the
        'Option not used' warnings are not exactly the expected ones."""
        self.cmds.append("circuclust " + args)
        p = subprocess.run([self.binary] + args.split(), cwd=self.dir,
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                           timeout=600)
        out = p.stdout.decode("latin-1").replace("\r", "\n")
        if p.returncode != 0:
            raise Failed("exit status %d   [%s]\n%s" % (
                p.returncode, self.cmds[-1], out.strip()[-600:]))
        got = set(re.findall(r"Option -(\w+) not used", out))
        self.check(got == set(unused), "options reported not used %s, expected %s"
                   % (sorted(got), sorted(unused)))
        return out

    def rows(self, name):
        with open(self.path(name)) as f:
            return [line.rstrip("\n").split("\t") for line in f]

    def text(self, name):
        with open(self.path(name)) as f:
            return f.read()

    def read(self, name):
        return sy.read_fasta(self.path(name))

    # -------------------------------------------------- commands
    def search(self, q, db, opts="", tag="s"):
        """-search, with full validation of all its outputs.
        Returns {query label: [Hit, ...]}."""
        self.run("-search %s.fa -db %s.fa -tsvout %s.tsv -alnout %s.aln "
                 "-rotated %s.rot %s" % (q, db, tag, tag, tag, opts))
        queries, targets = self.read(q + ".fa"), self.read(db + ".fa")
        qseq, tseq = dict(queries), dict(targets)
        result, order, hits = {}, [], []
        for f in self.rows(tag + ".tsv"):
            if not self.check(len(f) == 6 and f[0] in "HN", "bad record %s" % f):
                continue
            if f[1] not in order[-1:]:
                order.append(f[1])
            got = result.setdefault(f[1], [])
            if f[0] == "N":
                self.check(not got and f[2:] == ["."] * 4, "bad N record %s" % f)
            else:
                got.append(Hit(f))
                hits.append(got[-1])
        self.check(order == [l for l, s in queries if s],
                   "not every query reported once, in input order")
        self.check_alns(tag + ".aln", hits, qseq, tseq)
        rot = self.read(tag + ".rot")
        self.check([l for l, _ in rot] == [h.q for h in hits],
                   "-rotated records do not match hits")
        for h, (_, s) in zip(hits, rot):
            q1 = qseq[h.q] if h.strand == "+" else sy.revcomp(qseq[h.q])
            self.check(s.upper() == sy.rotate(q1, h.start).upper(),
                       "-rotated is not the query rotated by start: %s" % h)
        return result

    def check_alns(self, name, hits, qseq, tseq):
        """Every alignment must contain the whole rotated query and the whole
        target, and its identity, start and strand must match -tsvout."""
        blocks = self.text(name).split("\nQ  >")[1:]
        if not self.check(len(blocks) == len(hits), "%d alignments, %d hits"
                          % (len(blocks), len(hits))):
            return
        for h, b in zip(hits, blocks):
            lines = b.split("\n")
            m = re.match(r"(.*) \((\d+) nt\) start (\d+) strand ([+-])$", lines[0])
            qrow = "".join(l[3:] for l in lines[2:] if l.startswith("Q  ")).upper()
            trow = "".join(l[3:] for l in lines[2:] if l.startswith("T  ")).upper()
            q1 = qseq[h.q] if h.strand == "+" else sy.revcomp(qseq[h.q])
            L = len(q1)
            self.check(m.group(1) == h.q and int(m.group(2)) == L and
                       int(m.group(3)) == h.start + 1 and m.group(4) == h.strand,
                       "-alnout header disagrees with -tsvout: %s" % h)
            self.check_known("start_range", 0 <= h.start < L,
                             "start not in 0..%d: %s" % (L - 1, h))
            self.check(qrow.replace("-", "") == sy.rotate(q1, h.start).upper(),
                       "aligned query is not the query rotated by start: %s" % h)
            t, got = tseq[h.t].upper(), trow.replace("-", "")
            if self.check(t.endswith(got), "aligned target is not the target: %s" % h):
                self.check_known("target_head", got == t, "first %d target letters "
                                 "not in alignment: %s" % (len(t) - len(got), h))
            ids = sum(a == c for a, c in zip(qrow, trow))
            self.check(len(qrow) == len(trow) and
                       abs(100.0 * ids / len(qrow) - h.pctid) < 0.051,
                       "identity is not ids/columns: %s" % h)

    def cluster(self, name, opts, tag="c", rotated_longorf=False):
        """-cluster, with full validation of all its outputs.
        Returns (processing order, {label: centroid label}, {label: %id})."""
        self.run("-cluster %s.fa -tsvout %s.tsv -alnout %s.aln -centroids %s.cen "
                 "-rotated %s.rot %s" % (name, tag, tag, tag, tag, opts))
        seqs = self.read(name + ".fa")
        seq = dict(seqs)
        # Longest first, ties in file order; shorter than 32 discarded.
        expect = sorted([l for l, s in seqs if len(s) >= 32],
                        key=lambda l: -len(seq[l]))
        rows = self.rows(tag + ".tsv")
        self.check([f[1] for f in rows] == expect,
                   "not every sequence reported once, longest first")
        cents = [f[1] for f in rows if f[0] == "C"]
        out = self.read(tag + ".cen")
        cseq = dict(out)
        self.check([l for l, _ in out] == cents, "-centroids does not match C records")
        for l, s in out:
            ok = sy.is_rotation_either(s, seq[l]) if rotated_longorf else s == seq[l]
            self.check(ok, "centroid sequence wrong: %s" % l)

        member, pctid, hits, seen = {}, {}, [], set()
        for f in rows:
            if f[0] == "C":
                member[f[1]] = f[1]
                seen.add(f[1])
                continue
            self.check(f[0] == "H" and f[2] in seen,
                       "member assigned to a later or unknown centroid %s" % f)
            h = Hit([f[0], f[1], f[2], f[4], f[5], f[3]])
            member[h.q], pctid[h.q] = h.t, h.pctid
            hits.append(h)
        self.check_alns(tag + ".aln", hits, seq, cseq)

        rot = self.read(tag + ".rot")
        hit = {h.q: h for h in hits}
        if self.check(len(rot) == len(rows), "-rotated record count"):
            for f, (label, s) in zip(rows, rot):
                nr = cents.index(member[f[1]]) + 1
                if f[0] == "C":
                    self.check(label == "%s centroid%d;" % (f[1], nr) and
                               s == cseq[f[1]], "-rotated centroid wrong: %s" % label)
                    continue
                h = hit[f[1]]
                m = re.match(r"(.*) member(\d+);rotated=(\d+);strand=([+-]);"
                             r"pctid=([\d.]+);$", label)
                if not self.check(m is not None, "bad -rotated label " + label):
                    continue
                pos, L = int(m.group(3)), len(seq[h.q])
                # P = position in the input sequence of the first letter
                # written, then read forwards or backwards.
                if h.strand == "+":
                    want = sy.rotate(seq[h.q], pos)
                else:
                    want = sy.rotate(sy.revcomp(seq[h.q]), L - 1 - pos)
                self.check(m.group(1) == h.q and int(m.group(2)) == nr and
                           m.group(4) == h.strand and float(m.group(5)) == h.pctid
                           and 0 <= pos < L and s.upper() == want.upper(),
                           "-rotated member wrong: %s" % label)
        return expect, member, pctid


def near(a, b, L, tol):
    """Circular distance between positions."""
    d = abs(a - b) % L
    return min(d, L - d) <= tol


def partition(member):
    groups = {}
    for l, c in member.items():
        groups.setdefault(c, set()).add(l)
    return sorted(map(sorted, groups.values()))


def family_groups(records):
    groups = {}
    for l, _ in records:
        groups.setdefault(l.split("_")[0], set()).add(l)
    return sorted(map(sorted, groups.values()))


# ================================================================ search

@test
def search_exact_copies(c):
    """Every rotation and strand of every length is found at 100%."""
    rng = c.rng
    db, q, strand = [], [], {}
    for i, L in enumerate([32, 33, 34, 50, 64, 99, 100, 101, 500, 1000, 1001, 3000]):
        s = sy.rand_seq(rng, L)
        db.append(("t%d" % i, s))
        for k, n in enumerate([0, 1, 2, L // 2, L - 1, rng.randrange(L)]):
            q.append(("t%d_p%d" % (i, k), sy.rotate(s, n)))
            strand[q[-1][0]] = "+"
            q.append(("t%d_m%d" % (i, k), sy.revcomp(sy.rotate(s, n))))
            strand[q[-1][0]] = "-"
    c.fasta("q.fa", q)
    c.fasta("db.fa", db)
    tseq = dict(db)
    for opts in ("-id 0.97", "-id 1.0", "-id 0.97 -fulldp", "-maxaccepts 1"):
        res = c.search("q", "db", opts)
        for l, _ in q:
            h = res.get(l, [])
            ok = c.check(len(h) == 1 and h[0].t == l.split("_")[0] and
                         h[0].pctid == 100 and h[0].strand == strand[l],
                         "%s: expected one 100%% hit on %s strand, got %s" % (l, strand[l], h))
            if ok:
                rot = dict(c.read("s.rot"))[l]
                c.check(rot == tseq[h[0].t], "%s: rotated copy != target" % l)


@test
def search_known_identity(c):
    """Planted substitutions and indels give the expected identity, strand
    and start."""
    rng = c.rng
    db, q, want = [], [], {}
    for i in range(40):
        L = rng.randint(400, 2500)
        s = sy.rand_seq(rng, L)
        db.append(("t%d" % i, s))
        subs = rng.randint(0, int(0.06 * L))
        m, ins, dels = sy.mutate_subs(rng, s, subs), 0, 0
        if i % 2:
            m, ins, dels = sy.mutate_indels(rng, m, rng.randint(1, 8))
        n = rng.randrange(len(m))
        r, strand = sy.rotate(m, n), "+"
        # r[start] must be m[0], on the strand that matches
        start = (len(m) - n) % len(m)
        if rng.random() < 0.5:
            r, strand = sy.revcomp(r), "-"
        l = "q%d" % i
        q.append((l, r))
        want[l] = ("t%d" % i, 100.0 * (L - subs - dels) / (L + ins), strand,
                   start, len(m), ins + dels)
    c.fasta("q.fa", q)
    c.fasta("db.fa", db)
    for opts in ("-id 0.8", "-id 0.8 -fulldp", "-id 0.8 -maxaccepts 0 -maxrejects 0"):
        res = c.search("q", "db", opts)
        for l, (t, pct, strand, start, L, gaps) in want.items():
            h = res.get(l, [])
            if not c.check(len(h) == 1 and h[0].t == t, "%s: expected %s, got %s" % (l, t, h)):
                continue
            h = h[0]
            c.check(h.strand == strand, "%s: expected strand %s" % (h, strand))
            # The best-scoring alignment may differ slightly from the planted.
            # Near the cuts, a few mismatches may score better than a gap, and
            # nearby insertions and deletions may partly cancel.
            c.check(abs(h.pctid - pct) <= 100.0 * 12 / L,
                    "%s: expected about %.1f%%" % (h, pct))
            c.check(near(h.start, start, L, 5 + gaps), "%s: expected start %d" % (h, start))


@test
def search_target_cut(c):
    """The target has x letters which the query does not, so identity is
    L/(L+x) wherever the two circles are cut."""
    rng = c.rng
    L = 1000
    s = sy.rand_seq(rng, L)
    db, want = [], {}
    for x in (5, 20, 50, 100):
        t = sy.rand_seq(rng, x) + s
        for name, n in (("first", 0), ("split", x // 2), ("last", x), ("middle", x + 500)):
            l = "x%d_%s" % (x, name)
            db.append((l, sy.rotate(t, n)))
            want[l] = 100.0 * L / (L + x)
    c.fasta("db.fa", db)
    c.fasta("q.fa", [("q0", s), ("q300", sy.rotate(s, 300)), ("qrc", sy.revcomp(s))])
    for opts in ("", "-id 0.8 -maxaccepts 0 -maxrejects 0"):
        for l, hits in c.search("q", "db", opts).items():
            c.check(len(hits) == len(db), "%s: %d of %d targets" % (l, len(hits), len(db)))
            for h in hits:
                c.check(abs(h.pctid - want[h.t]) < 0.4,
                        "%s: expected %.1f%%" % (h, want[h.t]))


@test
def search_cut_invariance(c):
    """Cutting the query and the target at other points, or reversing both,
    does not change identity, also with insertions and deletions of up to 60."""
    rng = c.rng
    for rep in range(12):
        s = sy.rand_seq(rng, rng.randint(600, 1500))
        m = sy.mutate_subs(rng, s, rng.randint(0, len(s) // 12))
        m = sy.mutate_indels(rng, m, rng.randint(0, 4), 60)[0]
        c.fasta("q.fa", [("q%d" % i, sy.shuffle_circle(rng, s)[0]) for i in range(4)] + [("q", s)])
        # Include cuts next to and inside differences: every 1/30 of the length.
        c.fasta("db.fa", [("t%d" % i, sy.rotate(m, i * len(m) // 30)) for i in range(30)]
                + [("r%d" % i, sy.shuffle_circle(rng, m)[0]) for i in range(5)])
        for opts in ("", "-id 0.5 -maxaccepts 0 -maxrejects 0"):
            res = c.search("q", "db", opts)
            pct = [h.pctid for hits in res.values() for h in hits]
            c.check(len(pct) == 5 * 35, "%d hits of %d" % (len(pct), 5 * 35))
            # Alignments with equal scores may differ in identity by a few columns.
            c.check(max(pct) - min(pct) <= 100.0 * 8 / len(s), "identity %.1f to %.1f%% depending "
                    "on the cut" % (min(pct), max(pct)))


@test
def search_threshold(c):
    """Targets clearly above -id are hits, clearly below are not."""
    rng = c.rng
    db, q, hit = [], [], {}
    for i in range(40):
        s = sy.rand_seq(rng, 1000)
        db.append(("t%d" % i, s))
        above = i % 2 == 0
        m = sy.mutate_subs(rng, s, 80 if above else 130)
        q.append(("q%d" % i, sy.shuffle_circle(rng, m)[0]))
        hit["q%d" % i] = above
    c.fasta("q.fa", q)
    c.fasta("db.fa", db)
    for opts in ("", "-fulldp"):
        res = c.search("q", "db", "-id 0.9 " + opts)
        for l, above in hit.items():
            c.check(bool(res.get(l)) == above, "%s: expected %s, got %s"
                    % (l, "hit" if above else "no hit", res.get(l)))


def graded_families(rng, families, divergences, L=1000):
    """Query plus one target per divergence, on random strands and rotations."""
    q, db = [], []
    for i in range(families):
        s = sy.rand_seq(rng, L)
        q.append(("f%d" % i, sy.shuffle_circle(rng, s)[0]))
        for d in divergences:
            m = sy.mutate_subs(rng, s, int(round(d * L)))
            db.append(("f%d_%g" % (i, 100 * d), sy.shuffle_circle(rng, m)[0]))
    rng.shuffle(db)
    return q, db


@test
def search_maxaccepts(c):
    """With graded targets 0..18% diverged and -id 0.85, -maxaccepts N gives
    min(N, 6) hits of the right family, sorted by identity."""
    q, db = graded_families(c.rng, 12, [0, .02, .04, .06, .09, .12, .18])
    c.fasta("q.fa", q)
    c.fasta("db.fa", db)
    for n in (None, 1, 2, 4, 6, 50, 0):
        opts = "-id 0.85 -maxrejects 0" + ("" if n is None else " -maxaccepts %d" % n)
        res = c.search("q", "db", opts)
        want = {None: 1, 0: 6}.get(n, min(n or 0, 6))
        for l, _ in q:
            h = res.get(l, [])
            c.check(len(h) == want, "%s: expected %d hits, got %s" % (l, want, h))
            c.check(all(x.t.startswith(l + "_") and x.pctid >= 85 for x in h),
                    "%s: wrong targets %s" % (l, h))
            c.check(len(set(x.t for x in h)) == len(h), "%s: repeated target" % l)
            c.check(all(a.pctid >= b.pctid for a, b in zip(h, h[1:])),
                    "%s: not by decreasing identity %s" % (l, h))


@test
def search_no_top_word_cutoff(c):
    """A hit sharing far fewer than half the k-mers of the top target is
    still found."""
    rng = c.rng
    q, db = [], []
    for i in range(10):
        s = sy.rand_seq(rng, 1500)
        q.append(("q%d" % i, sy.shuffle_circle(rng, s)[0]))
        db.append(("same%d" % i, s))
        db.append(("weak%d" % i, sy.mutate_subs(rng, s, 225)))    # ~27% of 8-mers
    c.fasta("q.fa", q)
    c.fasta("db.fa", db)
    res = c.search("q", "db", "-id 0.8 -maxaccepts 2")
    for i in range(10):
        got = [h.t for h in res.get("q%d" % i, [])]
        c.check(got == ["same%d" % i, "weak%d" % i], "q%d: got %s" % (i, got))


def decoy_set(rng, decoys, L):
    """Query, target at 93% identity and decoys which share more 8-mers with
    the query (exact over 75% of the length) but have identity < 88%."""
    s = sy.rand_seq(rng, L)
    cut = L * 3 // 4
    far = [s[:cut] + sy.rand_seq(rng, L - cut) for _ in range(decoys)]
    return s, sy.mutate_subs(rng, s, int(0.07 * L)), far


@test
def search_maxrejects(c):
    """A hit ranked behind 12 decoys is found only if more than 12 rejects
    are allowed. The default allows 8, so must miss it."""
    rng = c.rng
    for rep in range(3):
        s, good, far = decoy_set(rng, 12, 1200)
        c.fasta("q.fa", [("q", sy.shuffle_circle(rng, s)[0])])
        db = [("decoy%d" % i, sy.shuffle_circle(rng, x)[0]) for i, x in enumerate(far)]
        db.append(("good", sy.shuffle_circle(rng, good)[0]))
        rng.shuffle(db)
        c.fasta("db.fa", db)
        for opts, found in (("", False), ("-maxrejects 8", False),
                            ("-maxrejects 12", False), ("-maxrejects 13", True),
                            ("-maxrejects 0", True), ("-maxrejects 13 -fulldp", True)):
            h = c.search("q", "db", "-id 0.9 " + opts).get("q", [])
            c.check([x.t for x in h] == (["good"] if found else []),
                    "expected %s, got %s" % ("hit" if found else "no hit", h))
    # With 7 decoys the default of 8 is enough.
    c.fasta("db.fa", [("decoy%d" % i, x) for i, x in enumerate(far[:7])] + [("good", good)])
    h = c.search("q", "db", "-id 0.9").get("q", [])
    c.check([x.t for x in h] == ["good"], "7 decoys, default -maxrejects: got %s" % h)


@test
def search_noself(c):
    """-noself removes exactly the pairs with identical labels, and they use
    up neither accepts nor rejects."""
    q, db = graded_families(c.rng, 8, [.01, .03, .05], 600)
    seqs = [(l, s) for l, s in q + db]
    c.fasta("x.fa", seqs)
    fam = lambda l: l.split("_")[0]
    for opts, want in (("-maxaccepts 0", 3), ("-maxaccepts 1", 1),
                       ("-maxaccepts 2 -maxrejects 1", 2)):
        res = c.search("x", "x", "-id 0.8 -noself " + opts)
        for l, _ in seqs:
            h = res.get(l, [])
            c.check(len(h) == want and all(x.t != l and fam(x.t) == fam(l) for x in h),
                    "%s: expected %d non-self hits, got %s" % (l, want, h))
    c.fasta("one.fa", [seqs[0]])
    c.check(c.search("one", "one", "-noself") == {seqs[0][0]: []},
            "all-pairs -noself on one sequence should give an N record")


@test
def search_plusonly(c):
    rng = c.rng
    db = [("t%d" % i, sy.rand_seq(rng, 800)) for i in range(10)]
    q = []
    for l, s in db:
        r = sy.rotate(sy.mutate_subs(rng, s, 20), rng.randrange(800))
        q += [(l + "_p", r), (l + "_m", sy.revcomp(r))]
    c.fasta("q.fa", q)
    c.fasta("db.fa", db)
    res = c.search("q", "db", "-id 0.9 -plusonly")
    for l, _ in q:
        c.check(len(res.get(l, [])) == (1 if l.endswith("p") else 0),
                "%s: got %s" % (l, res.get(l)))


@test
def search_all_pairs(c):
    """Without -id, -maxaccepts and -maxrejects all pairs are aligned. Pairs
    in the same family agree with the index search."""
    q, db = graded_families(c.rng, 4, [0, .03, .08], 400)
    c.fasta("q.fa", q)
    c.fasta("db.fa", db)
    full = c.search("q", "db", "", "all")
    for l, _ in q:
        c.check([h.t for h in full.get(l, [])] == [t for t, _ in db],
                "%s: not all targets, in db order" % l)
    index = c.search("q", "db", "-id 0.8 -maxaccepts 0 -maxrejects 0 -fulldp", "idx")
    for l, _ in q:
        a = sorted(map(repr, (h for h in full.get(l, []) if h.pctid >= 80)))
        b = sorted(map(repr, index.get(l, [])))
        c.check(a == b and len(a) == 3, "%s: all-pairs %s, index %s" % (l, a, b))
    n = c.search("db", "db", "-noself", "ns")
    c.check(all(len(h) == len(db) - 1 for h in n.values()), "-noself all pairs")


@test
def search_align_alias(c):
    """-align gives the -search hits in its original tsv format."""
    q, db = graded_families(c.rng, 6, [.01, .05, .3], 400)
    q.append(("nohit", sy.rand_seq(c.rng, 400)))
    c.fasta("q.fa", q)
    c.fasta("db.fa", db)
    for opts in ("", "-id 0.9", "-id 0.9 -maxaccepts 4 -maxrejects 32"):
        res = c.search("q", "db", opts)
        out = c.run("-align q.fa -db db.fa -tsvout a.tsv -alnout a.aln -rotated a.rot " + opts)
        c.check("deprecated" in out, "no deprecation warning")
        want = [[h.q, h.t, str(h.start), h.strand, "%.1f" % h.pctid]
                for l, _ in q for h in res.get(l, [])]
        c.check(c.rows("a.tsv") == want, "-align tsv differs from -search")
        for x in ("aln", "rot"):
            c.check(c.text("a." + x) == c.text("s." + x), "-align .%s differs" % x)


@test
def search_threads(c):
    """Output does not depend on -threads."""
    q, db = graded_families(c.rng, 40, [.01, .04, .08, .11, .14], 500)
    c.fasta("q.fa", q)
    c.fasta("db.fa", db)
    for opts in ("-id 0.9", "-id 0.88 -maxaccepts 3", "-id 0.9 -maxaccepts 0 -maxrejects 0"):
        for n in (1, 5, 16):
            c.search("q", "db", "%s -threads %d" % (opts, n), "th%d" % n)
        for n in (5, 16):
            for x in ("tsv", "aln", "rot"):
                c.check(c.text("th1." + x) == c.text("th%d.%s" % (n, x)),
                        ".%s differs between 1 and %d threads" % (x, n))


@test
def search_long(c):
    """Longer than 65535, the former limit of the k-mer index."""
    rng = c.rng
    s = sy.rand_seq(rng, 70001)
    m = sy.revcomp(sy.rotate(sy.mutate_subs(rng, s, 1400), 33333))
    c.fasta("db.fa", [("other", sy.rand_seq(rng, 70000)), ("t", s)])
    c.fasta("q.fa", [("q", m)])
    h = c.search("q", "db", "-id 0.9").get("q", [])
    c.check(len(h) == 1 and h[0].t == "t" and h[0].strand == "-" and
            abs(h[0].pctid - 98) < 0.3, "got %s" % h)
    c.fasta("x.fa", [("t", s), ("m", m)])
    _, member, _ = c.cluster("x", "-id 0.9")
    c.check(member == {"t": "t", "m": "t"}, "long cluster: %s" % member)


# ================================================================ cluster

def families(rng, count, size, div, Lmin=300, Lmax=2000, indels=True):
    """Well separated families; members within div of a common ancestor."""
    recs = []
    for i in range(count):
        L = rng.randint(Lmin, Lmax)
        s = sy.rand_seq(rng, L)
        for k in range(rng.randint(1, size)):
            m = sy.mutate_subs(rng, s, rng.randint(0, int(div * L)))
            if indels and rng.random() < 0.5:
                m = sy.mutate_indels(rng, m, rng.randint(1, 3))[0]
            recs.append(("f%d_%d" % (i, k), sy.shuffle_circle(rng, m)[0]))
    rng.shuffle(recs)
    return recs


@test
def cluster_families(c):
    """Clusters are exactly the planted families."""
    recs = families(c.rng, 30, 12, .02)
    c.fasta("x.fa", recs)
    want = family_groups(recs)
    for opts in ("", "-maxaccepts 4", "-maxaccepts 0 -maxrejects 0", "-fulldp",
                 "-hsp_minscore 0 -hsp_minfrac 0", "-trust_narrow_minl 100"):
        _, member, _ = c.cluster("x", "-id 0.9 " + opts)
        c.check(partition(member) == want, "clusters are not the families")


@test
def cluster_threads(c):
    """Output does not depend on -threads (or the batch size it implies)."""
    rng = c.rng
    recs = []
    for i in range(6):      # wide families, so many centroids are similar
        s = sy.rand_seq(rng, 500)
        for k in range(30):
            m = sy.mutate_subs(rng, s, rng.randint(5, 60))
            recs.append(("f%d_%d" % (i, k), sy.shuffle_circle(rng, m)[0]))
    rng.shuffle(recs)
    c.fasta("x.fa", recs)
    for opts in ("", "-maxaccepts 2 -maxrejects 2", "-maxaccepts 4",
                 "-maxaccepts 0 -maxrejects 0"):
        for n in (1, 3, 16):
            c.cluster("x", "-id 0.9 %s -threads %d" % (opts, n), "th%d" % n)
        for n in (3, 16):
            for x in ("tsv", "aln", "cen", "rot"):
                c.check(c.text("th1." + x) == c.text("th%d.%s" % (n, x)),
                        ".%s differs between 1 and %d threads" % (x, n))


@test
def cluster_defaults(c):
    """Defaults are -maxaccepts 1 -maxrejects 8, for both commands."""
    rng = c.rng
    s = sy.rand_seq(rng, 500)
    recs = [("s%d" % k, sy.mutate_subs(rng, s, rng.randint(5, 60))) for k in range(60)]
    c.fasta("x.fa", recs)
    c.cluster("x", "-id 0.9", "a")
    c.cluster("x", "-id 0.9 -maxaccepts 1 -maxrejects 8", "b")
    c.check(c.text("a.tsv") == c.text("b.tsv"), "cluster defaults are not 1/8")
    c.search("x", "x", "-id 0.9", "a")
    c.search("x", "x", "-id 0.9 -maxaccepts 1 -maxrejects 8", "b")
    c.check(c.text("a.tsv") == c.text("b.tsv"), "search defaults are not 1/8")


@test
def cluster_best_of_accepts(c):
    """Two centroids are within -id of a query. The first in search order
    shares more 8-mers (12 blocks of 6 mismatches, 95.2% identity) than the
    second (36 isolated mismatches, 97.6%). -maxaccepts 1 takes the first, 2 takes
    the better one. The centroids are 92.8% identical to each other."""
    rng = c.rng
    recs, names = [], []
    for i in range(12):
        L = 1500
        s = sy.rand_seq(rng, L)
        first = sy.substitute(rng, s, [p + k for p in range(50, L, 125) for k in range(6)])
        better = sy.substitute(rng, s, [p for p in range(10, L, 25) if p % 125 not in (60, 85)])
        # Centroids are 4 longer, so that they are processed first. They are
        # cut away from mismatches, to avoid the issue target_cut.
        pair = []
        for l, x in (("a%d" % i, first), ("b%d" % i, better)):
            cut = 125 * rng.randrange(12) + 22
            x = sy.rotate(x[:cut] + sy.rand_seq(rng, 4) + x[cut:], cut + 500)
            pair.append((l, x if rng.random() < 0.5 else sy.revcomp(x)))
        rng.shuffle(pair)
        recs += pair
        recs.append(("q%d" % i, sy.shuffle_circle(rng, s)[0]))
        names.append(i)
    c.fasta("x.fa", recs)
    for opts, want in (("-maxaccepts 1", "a"), ("", "a"), ("-maxaccepts 2", "b"),
                       ("-maxaccepts 0", "b")):
        for threads in (1, 16):     # same batch or an earlier one
            _, member, _ = c.cluster("x", "-id 0.94 %s -threads %d" % (opts, threads))
            for i in names:
                c.check(member["a%d" % i] == "a%d" % i and member["b%d" % i] == "b%d" % i,
                        "a%d and b%d should both be centroids" % (i, i))
                c.check(member["q%d" % i] == "%s%d" % (want, i),
                        "q%d assigned to %s, expected %s%d" % (i, member["q%d" % i], want, i))


@test
def cluster_maxrejects(c):
    """As search_maxrejects: the right centroid is behind 12 decoys."""
    rng = c.rng
    for rep in range(3):
        s, good, far = decoy_set(rng, 12, 1200)
        cents = [("decoy%d" % i, x + "ACGT") for i, x in enumerate(far)] + [("good", good + "ACGT")]
        rng.shuffle(cents)
        recs = [(l, sy.shuffle_circle(rng, x)[0]) for l, x in cents + [("q", s)]]
        c.fasta("x.fa", recs)
        for opts, want in (("", "q"), ("-maxrejects 12", "q"), ("-maxrejects 13", "good"),
                           ("-maxrejects 12 -maxaccepts 2", "q"),
                           ("-maxrejects 13 -maxaccepts 2", "good"),
                           ("-maxrejects 0", "good")):
            for threads in (1, 16):
                _, member, _ = c.cluster("x", "-id 0.9 %s -threads %d" % (opts, threads))
                c.check(all(member[l] == l for l, _ in cents), "decoys should be centroids")
                c.check(member["q"] == want, "q assigned to %s, expected %s" % (member["q"], want))


def shared_words(q, t, k=8):
    """Number of positions in t whose k-mer is in q."""
    words = set(q[i:i + k] for i in range(len(q) - k + 1))
    return sum(t[i:i + k] in words for i in range(len(t) - k + 1))


@test
def cluster_tie_order(c):
    """Two centroids share equally many 8-mers with the query: the earlier
    one is tried first, whichever batches the three are in."""
    rng = c.rng
    recs = []
    for i in range(25):
        L = 1000 - 20 * i       # so triples are processed in this order
        while True:
            s = sy.rand_seq(rng, L)
            # 4% isolated mismatches each, at different positions.
            c1 = sy.substitute(rng, s, range(20, L - 20, 25))
            c2 = sy.substitute(rng, s, range(32, L - 8, 25))
            if shared_words(s, c1) == shared_words(s, c2):
                break
        recs += [("x%d" % i, c1), ("y%d" % i, c2), ("q%d" % i, s)]
    c.fasta("x.fa", recs)
    for threads in (1, 2, 3, 16):
        _, member, _ = c.cluster("x", "-id 0.95 -threads %d" % threads)
        for i in range(25):
            got = [member["%s%d" % (p, i)] for p in "xyq"]
            c.check(got == ["x%d" % i, "y%d" % i, "x%d" % i],
                    "x%d y%d q%d assigned to %s" % (i, i, i, got))


@test
def cluster_greedy_oracle(c):
    """With no limits, each sequence goes to the most similar earlier
    centroid, judged by all-pairs full DP, or is a centroid if none is
    within -id."""
    rng = c.rng
    recs = []
    for i in range(3):
        s = sy.rand_seq(rng, rng.randint(350, 450))
        for k in range(14):
            m = sy.mutate_subs(rng, s, rng.randint(8, 50))
            if k % 3 == 0:
                m = sy.mutate_indels(rng, m, 2)[0]
            recs.append(("f%d_%d" % (i, k), sy.shuffle_circle(rng, m)[0]))
    rng.shuffle(recs)
    c.fasta("x.fa", recs)
    pct = {(l, h.t): h.pctid for l, hs in c.search("x", "x", "").items() for h in hs}
    for minid in (82, 88, 92):
        order, member, got = c.cluster(
            "x", "-id %g -maxaccepts 0 -maxrejects 0" % (minid / 100.0))
        cents = []
        for l in order:
            best = max([pct[l, x] for x in cents] or [0])
            if member[l] == l:
                # Margin for rounding and for equally good alignments.
                c.check(best < minid + 0.3, "%s is a centroid, but has an earlier "
                        "centroid at %.1f%%" % (l, best))
                cents.append(l)
            else:
                c.check(got[l] >= minid - 0.05 and got[l] >= best - 0.3,
                        "%s assigned at %.1f%%, best is %.1f%%" % (l, got[l], best))


# ================================================================ ORFs

def orf_cases(rng):
    """[(label, sequence, expected rotation or None)]. None: any ATG starting
    an ORF of maximal length is right (frames without STOP have ties)."""
    cases = []
    for rep in range(6):
        for minus in (False, True):
            for wrap in (False, True):
                s, want = sy.planted_orf(rng, rng.randint(90, 200),
                                         rng.randint(100, 500), minus, wrap)
                cases.append(("planted%d_%s_%s" % (rep, "minus" if minus else "plus",
                                                  "wrap" if wrap else "inside"), s, want))
            cases.append(("endless3_%d%d" % (rep, minus),
                          sy.endless_frame(rng, rng.randint(80, 300), minus), None))
            L = 3 * rng.randint(60, 250) + rng.randint(1, 2)
            cases.append(("endlessL_%d%d" % (rep, minus), sy.endless_all(rng, L, minus), None))
        s = sy.no_orf(rng, rng.randint(200, 800))
        cases.append(("noorf%d" % rep, s, s))
    return cases


def check_orf(c, label, seq, want, got):
    if want is not None:
        return c.check(got == want, "%s: not rotated to the planted ORF" % label)
    best, _ = sy.longest_orfs(seq)
    return c.check(sy.is_rotation_either(got, seq) and (got + got)[:3] == "ATG" and
                   sy.orf_length(got, 0) == best,
                   "%s: does not start at an ORF of maximal length %d" % (label, best))


@test
def orf_cluster(c):
    """-cluster -rotate_longorf: ORF on either strand, crossing the end of the
    sequence, without STOP, or absent."""
    cases = orf_cases(c.rng)
    c.fasta("x.fa", [(l, s) for l, s, _ in cases])
    for threads in (1, 16):
        _, member, _ = c.cluster("x", "-id 0.97 -rotate_longorf -threads %d" % threads,
                                 rotated_longorf=True)
        cen = dict(c.read("c.cen"))
        for l, s, want in cases:
            if c.check(member.get(l) == l, "%s should be a centroid" % l):
                check_orf(c, l, s, want, cen[l])


@test
def orf_random_sequences(c):
    """Nothing planted: compare with brute force."""
    rng = c.rng
    recs = [("r%d" % i, sy.rand_seq(rng, rng.randint(100, 1500))) for i in range(80)]
    c.fasta("x.fa", recs)
    c.cluster("x", "-id 0.97 -rotate_longorf", rotated_longorf=True)
    cen = dict(c.read("c.cen"))
    for l, s in recs:
        best, _ = sy.longest_orfs(s)
        check_orf(c, l, s, s if best < 30 else None, cen.get(l, ""))


@test
def orf_cluster_members(c):
    """Exact copies of a centroid, rotated and on both strands, must all be
    written by -rotated starting at the same ATG."""
    rng = c.rng
    recs, rotated = [], {}
    for i in range(10):
        s, want = sy.planted_orf(rng, 120, 400, i % 2 == 1, i % 4 >= 2)
        rotated["f%d" % i] = want
        for k in range(6):
            recs.append(("f%d_%d" % (i, k), sy.shuffle_circle(rng, s)[0]))
    rng.shuffle(recs)
    c.fasta("x.fa", recs)
    _, member, _ = c.cluster("x", "-id 0.97 -rotate_longorf", rotated_longorf=True)
    c.check(partition(member) == family_groups(recs), "clusters are not the families")
    for label, s in c.read("c.rot"):
        c.check(s == rotated[label.split("_")[0]], "%s: does not start at the ORF" % label)


@test
def orf_mincodons(c):
    """An ORF of 50 codons is used with -mincodons 50, not with 51."""
    rng = c.rng
    recs, want = [], {}
    while len(recs) < 8:
        s, w = sy.planted_orf(rng, 50, 60, len(recs) % 2 == 1, len(recs) % 4 >= 2)
        l = "s%d" % len(recs)
        recs.append((l, s))
        want[l] = w
    c.fasta("x.fa", recs)
    for n, used in ((50, True), (51, False)):
        c.cluster("x", "-id 0.97 -rotate_longorf -mincodons %d" % n, rotated_longorf=True)
        cen = dict(c.read("c.cen"))
        for l, s in recs:
            c.check(cen[l] == (want[l] if used else s), "%s, -mincodons %d" % (l, n))


# ================================================================ rotate

def check_rotate(c, recs, opts=""):
    c.fasta("x.fa", recs)
    c.run("-rotate x.fa -output r.fa " + opts)
    out = c.read("r.fa")
    c.check([l for l, _ in out] == [l for l, _ in recs],
            "%d of %d sequences written, or not in input order" % (len(out), len(recs)))
    src = dict(recs)
    for l, s in out:
        c.check(sy.is_rotation_either(s, src[l]), "%s: not a rotation of the input" % l)
    return out


@test
def rotate_to_first(c):
    """Every sequence is written, matching the first, which is unchanged
    whatever ORFs it has."""
    rng = c.rng
    firsts = [sy.rand_seq(rng, 900), sy.no_orf(rng, 600)]
    for minus in (False, True):
        firsts += [sy.planted_orf(rng, 100, 300, minus, True)[0],
                   sy.endless_frame(rng, 200, minus)]
    for first in firsts:
        recs = [("first", first)]
        recs += [("copy%d" % k, sy.shuffle_circle(rng, first)[0]) for k in range(8)]
        out = check_rotate(c, recs)
        c.check(all(s == first for _, s in out), "exact copies differ from the first")


@test
def rotate_diverged(c):
    """Diverged sequences are rotated to within a few letters of the start."""
    rng = c.rng
    first = sy.rand_seq(rng, 1000)
    recs, unrotated = [("first", first)], {}
    for k in range(20):
        m = sy.mutate_subs(rng, first, rng.randint(0, 100))
        recs.append(("m%d" % k, sy.shuffle_circle(rng, m)[0]))
        unrotated["m%d" % k] = m
    for l, s in check_rotate(c, recs)[1:]:
        c.check(any(s == sy.rotate(unrotated[l], d) for d in range(-5, 6)),
                "%s: wrong rotation or strand" % l)


@test
def rotate_longorf(c):
    """With -rotate_longorf all sequences follow the ORF of the first."""
    rng = c.rng
    for minus in (False, True):
        for wrap in (False, True):
            s, want = sy.planted_orf(rng, 110, 300, minus, wrap)
            recs = [("s%d" % k, sy.shuffle_circle(rng, s)[0]) for k in range(6)]
            out = check_rotate(c, recs, "-rotate_longorf")
            c.check(all(x == want for _, x in out), "does not start at the planted ORF")
    s = sy.no_orf(rng, 500)
    out = check_rotate(c, [("a", s), ("b", sy.rotate(s, 77))], "-rotate_longorf")
    c.check(all(x == s for _, x in out), "no ORF: the first should be unchanged")


# ================================================================ input

@test
def input_options(c):
    """Options with an effect give no 'not used' warning; others do."""
    recs = families(c.rng, 4, 4, .02, 300, 400)
    c.fasta("x.fa", recs)
    common = ("-id 0.9 -maxaccepts 4 -maxrejects 32 -fulldp -plusonly -threads 2 "
              "-trust_narrow_minl 5000 -hsp_minscore 30 -hsp_minfrac 0.04 -log o.log "
              "-log_used_opts -tsvout o.tsv -alnout o.aln -rotated o.rot ")
    c.run("-search x.fa -db x.fa -noself " + common)
    c.check("Option -maxaccepts used" in c.text("o.log"), "-log_used_opts has no effect")
    c.run("-cluster x.fa -centroids o.cen -rotate_longorf " + common)
    c.run("-rotate x.fa -output o.fa -plusonly -fulldp -rotate_longorf")
    c.run("-search x.fa -db x.fa -fulldp -noself -hsp_minscore 30 -tsvout o.tsv",
          unused=["hsp_minscore"])
    c.run("-cluster x.fa -id 0.9 -overhangs o.txt -maxoverhangs 1000 -tsvout o.tsv")
    c.run("-cluster x.fa -id 0.9 -noself -tsvout o.tsv", unused=["noself"])
    c.run("-rotate x.fa -output o.fa -maxaccepts 4 -maxrejects 32",
          unused=["maxaccepts", "maxrejects"])


@test
def input_odd_sequences(c):
    """Short, Ns, low complexity, tandem repeats: no crash, and sequences find
    themselves. Below 30 letters the default HSP filter (score >= 30) rejects
    everything; without it an 8-mer is enough."""
    rng = c.rng
    s = sy.rand_seq(rng, 400)
    unit = sy.rand_seq(rng, 37)
    recs = [("plain", s), ("ns", s[:200] + "N" * 8 + s[208:]), ("poly", "A" * 150),
            ("dinuc", "AC" * 70), ("tandem", unit * 7), ("palindrome", s[:150] + sy.revcomp(s[:150]))]
    recs += [("len%d" % n, sy.rand_seq(rng, n)) for n in (1, 2, 7, 8, 9, 31, 32, 33)]
    c.fasta("x.fa", recs)
    for opts, minlen in (("", 30), ("-fulldp", 8), ("-hsp_minscore 0 -hsp_minfrac 0", 8)):
        res = c.search("x", "x", "-id 0.95 -maxaccepts 0 -maxrejects 0 " + opts)
        for l, x in recs:
            self_hit = [h for h in res.get(l, []) if h.t == l and h.pctid == 100]
            c.check(len(self_hit) == (1 if len(x) >= minlen else 0),
                    "%s: got %s" % (l, res.get(l)))
    c.check(any(h.t == "plain" and abs(h.pctid - 98) < 0.6 for h in res["ns"]), "Ns")
    _, member, _ = c.cluster("x", "-id 0.95")
    c.check(member["plain"] == member["ns"], "Ns")
    c.search("x", "x", "")
    c.run("-rotate x.fa -output r.fa")
    c.check(len(c.read("r.fa")) == len(recs), "-rotate: not all sequences written")


@test
def input_lower_case(c):
    """Lower, upper and mixed case give the same hits and clusters."""
    rng = c.rng
    recs = families(rng, 8, 6, .03, 300, 800)
    case = {
        "upper": lambda s: s,
        "lower": lambda s: s.lower(),
        "mixed": lambda s: s[:len(s) // 3].lower() + s[len(s) // 3:],
    }
    tsv = {}
    for name, fn in case.items():
        c.fasta(name + ".fa", [(l, fn(s)) for l, s in recs])
        for cmd in ("-search %s.fa -db %s.fa -noself" % (name, name), "-cluster %s.fa" % name):
            out = "%s%s.tsv" % (name, cmd.split()[0])
            c.run("%s -id 0.9 -tsvout %s" % (cmd, out))
            tsv[out] = c.rows(out)
            c.check_known("lower_case", tsv[out] == tsv["upper%s.tsv" % cmd.split()[0]],
                          "%s differs from upper case" % out)


# ================================================================ main

def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--binary", default=os.path.join(here, "..", "bin", "circuclust"))
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--runs", type=int, default=1, help="number of consecutive seeds")
    ap.add_argument("-t", "--test", default="", help="only tests whose name contains this")
    ap.add_argument("--keep", action="store_true", help="keep files of passed tests too")
    ap.add_argument("--list", action="store_true", help="list tests and known issues")
    ap.add_argument("--strict", action="store_true", help="known issues are errors")
    ap.add_argument("--maxerrors", type=int, default=3, help="errors printed per test")
    a = ap.parse_args()

    tests = [t for t in TESTS if a.test in t.__name__]
    if a.list:
        for t in tests:
            print("%-26s %s" % (t.__name__, " ".join((t.__doc__ or "").split())))
        for k, v in sorted(KNOWN.items()):
            print("known issue %s: %s" % (k, v))
        return 0
    if not tests:
        ap.error("no test name contains '%s'" % a.test)
    binary = os.path.abspath(a.binary)
    if not os.access(binary, os.X_OK):
        ap.error("cannot execute " + binary)

    root = tempfile.mkdtemp(prefix="circuclust_stress_")
    failed = checks = 0
    known = {}
    for seed in range(a.seed, a.seed + a.runs):
        for t in tests:
            folder = os.path.join(root, "seed%d" % seed, t.__name__)
            os.makedirs(folder)
            # Seeded by name, so a test gives the same data when run alone.
            c = Ctx(binary, folder, random.Random("%d %s" % (seed, t.__name__)),
                    a.strict)
            start = time.time()
            try:
                t(c)
            except Failed as e:
                c.errors.append(str(e))
            except Exception as e:     # output too broken to validate
                c.errors.append("%s: %s   [%s]" % (type(e).__name__, e,
                                                   c.cmds[-1] if c.cmds else ""))
            checks += c.checks
            print("%-5s seed %d  %-26s %6d checks %6.1fs%s" % (
                "FAIL" if c.errors else "ok", seed, t.__name__, c.checks,
                time.time() - start,
                "  known: " + " ".join(sorted(c.known)) if c.known else ""), flush=True)
            for k, msg in c.known.items():
                known.setdefault(k, [msg, 0])[1] += 1
            if c.errors:
                failed += 1
                for e in c.errors[:a.maxerrors]:
                    print("      " + e)
                if len(c.errors) > a.maxerrors:
                    print("      ... %d errors in total" % len(c.errors))
                print("      files: " + folder)
                print("      rerun: stress_test.py --seed %d -t %s" % (seed, t.__name__))
            elif not a.keep:
                shutil.rmtree(folder)
    print("%d tests, %d failed, %d checks" % (len(tests) * a.runs, failed, checks))
    for k, (msg, n) in sorted(known.items()):
        print("known issue %s (%d tests): %s\n      e.g. %s" % (k, n, KNOWN[k], msg))
    if failed == 0 and not a.keep:
        shutil.rmtree(root)
    else:
        print("files in " + root)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
