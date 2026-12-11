#pragma once

class PathInfo;

// Seeded, banded circular alignment, see bandalign.cpp.

/***
Gap costs at the ends of both sequences. If the query is doubled, the ends are
not aligned, so gaps there are cheap. If both circles are cut at a shared
exact match, the ends are like any other position.
***/
struct TermGaps
	{
	float Open;
	float Ext;
	};
static const TermGaps TERM_GAPS_DOUBLED = { -2.0f, -0.5f };
static const TermGaps TERM_GAPS_CUT = { -10.0f, -1.0f };

enum SeedResult
	{
	SEED_OK,		// bands in BandSeed
	SEED_NONE,		// no usable seed, use full DP
	SEED_REJECT		// pair cannot reach MinFractId
	};

// Diagonal extents (i - j in Q2 x T), each Lo in [0, QL), Hi >= Lo.
struct BandSeed
	{
	int Lo;			// run cluster around the strongest diagonal, and strong HSPs
	int Hi;
	int WideLo;		// all run diagonals in the best window
	int WideHi;
	uint MaxHspScore;	// best ungapped HSP from extending runs (+1/-1, X-drop)

// Aligned positions in the middle of the longest exact match in the best
// HSP, where both circles can be cut. UINT_MAX if the HSP is too weak to
// rule out a chance match.
	uint CutQ;
	uint CutT;
	};

// MinFractId 0 gives MaxHspScore, CutQ and CutT only, and returns SEED_NONE.
SeedResult SeedBand(const string &Q, const string &T, double MinFractId,
  BandSeed &S);

// Banded ViterbiFastMem(Q2, T) over diagonals [Lo, Hi] + margin, repeated at
// +/-QL. Returns false if no path in the band. Touched is set if the path
// visits a band edge.
bool ViterbiBandMem(const string &Q2, const string &T, int Lo, int Hi,
  uint QL, PathInfo &PI, bool &Touched);

// The same for sequences cut at a shared match, S.CutQ and S.CutT: QC and TC
// are rotated to start there, and Lo, Hi are diagonals before rotation.
bool ViterbiBandCut(const string &QC, const string &TC, int Lo, int Hi,
  const BandSeed &S, PathInfo &PI, bool &Touched);

// Lower bound on the word count (as computed by ScoreQueryRange) of any
// target whose alignment to the query can reach MinFractId.
uint GetMinSharedWords(uint QL, const byte *T, uint TL, double MinFractId);
