#pragma once

class PathInfo;

// Seeded, banded circular alignment for -cluster, see bandalign.cpp.

enum SeedResult
	{
	SEED_OK,		// bands in BandSeed
	SEED_NONE,		// no usable seed, use full DP
	SEED_REJECT		// pair cannot reach MinFractId
	};

// Diagonal extents (i - j in Q2 x T), each Lo in [0, QL), Hi >= Lo.
struct BandSeed
	{
	int Lo;			// run cluster around the strongest diagonal
	int Hi;
	int WideLo;		// all run diagonals in the best window
	int WideHi;
	uint MaxHspScore;	// best ungapped HSP from extending runs (+1/-1, X-drop)
	};

SeedResult SeedBand(const string &Q, const string &T, double MinFractId,
  BandSeed &S);

// Banded ViterbiFastMem(Q2, T) over diagonals [Lo, Hi] + margin, repeated at
// +/-QL. Returns false if no path in the band. Touched is set if the path
// visits a band edge.
bool ViterbiBandMem(const string &Q2, const string &T, int Lo, int Hi,
  uint QL, PathInfo &PI, bool &Touched);

// Lower bound on the word count (as computed by ScoreQueryRange) of any
// target whose alignment to the query can reach MinFractId.
uint GetMinSharedWords(uint QL, const byte *T, uint TL, double MinFractId);
