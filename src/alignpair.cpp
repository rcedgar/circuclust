#include "myutils.h"
#include "seqdb.h"
#include "xdpmem.h"
#include "objmgr.h"
#include "seq.h"
#include "alndata.h"
#include "pathinfo.h"
#include "bandalign.h"

#define LOG_ALNS	0

void RevCompInPlace(string &Seq);

/***
Similar approach to:
A simple algorithm for detecting circular permutations in proteins
S. Uliel, A. Fliess, A. Amir, R. Unger
Bioinformatics 1999
https://doi.org/10.1093/bioinformatics/15.11.930
***/

float ViterbiFastMem(XDPMem &Mem, const string &A, const string &B,
  const TermGaps &TG, PathInfo &PI);
void AlignPairStrand(const string &LabelQ, const string &SeqQ,
  const string &LabelT, const string &SeqT, bool Plus, AlnData &AD);
void RevCompSeq(const byte *Seq, unsigned L, byte *RCSeq);
void WriteAln(FILE *f, const byte *A, const byte *B,
  const char *Path, unsigned ColCount);

static float FixPath(const string &Q, const string &T,
  const string &DoublePath, uint &StartPosQ, string &QRow, string &TRow)
	{
	const uint QL = SIZE(Q);
	const uint TL = SIZE(T);

	QRow.clear();
	TRow.clear();

	const uint ColCount = SIZE(DoublePath);

// For validation only
	{
	uint NM = 0;
	uint ND = 0;
	uint NI = 0;
	for (uint i = 0; i < ColCount; ++i)
		{
		char c = DoublePath[i];
		if (c == 'M')
			++NM;
		else if (c == 'D')
			++ND;
		else if (c == 'I')
			++NI;
		else
			asserta(false);
		}

	asserta(NM + ND == 2*QL);
	asserta(NM + NI == TL);
	}

	uint StartCol = UINT_MAX;
	for (uint Col = 0; Col < ColCount; ++Col)
		{
		char c = DoublePath[Col];
		if (StartCol == UINT_MAX)
			{
			if (c == 'M')
				{
				StartCol = Col;
				break;
				}
			}
		}
	asserta(StartCol != UINT_MAX);

	uint TPos = 0;
	StartPosQ = 0;
	for (uint Col = 0; Col < StartCol; ++Col)
		{
		char c = DoublePath[Col];
		switch (c)
			{
		case 'M':
			asserta(false);
			break;
		case 'D':
			++StartPosQ;
			break;
		case 'I':
		// Target letters before the first aligned pair are gap columns.
			QRow += '-';
			TRow += T[TPos++];
			break;
		default:
			asserta(false);
			}
		}
// The path may start in the second copy of Q.
	StartPosQ %= QL;

	uint IdCount = 0;
	uint QPos = 0;
	for (uint Col = StartCol; Col < ColCount; ++Col)
		{
		asserta(TPos <= TL && QPos <= QL);
		uint CirclePosQ = (StartPosQ + QPos)%QL;
		char c = DoublePath[Col];
		switch (c)
			{
		case 'M':
			{
			byte q = Q[CirclePosQ];
			byte t = T[TPos++];
			++QPos;
			QRow += q;
			TRow += t;
			if (toupper(q) == toupper(t))
				++IdCount;
			asserta(TPos <= TL && QPos <= QL);
			break;
			}

		case 'D':
			{
			byte q = Q[CirclePosQ];
			++QPos;
			QRow += q;
			TRow += '-';
			asserta(TPos <= TL && QPos <= QL);
			break;
			}

		case 'I':
			{
			byte t = T[TPos++];
			TRow += t;
			QRow += '-';
			asserta(TPos <= TL && QPos <= QL);
			break;
			}

		default:
			asserta(false);
			}

		if (TPos == TL || QPos == QL)
			break;
		}

	while (TPos < TL)
		{
		QRow += '-';
		TRow += T[TPos++];
		}
// Remaining query letters continue the rotation, as in the loop above.
	while (QPos < QL)
		{
		QRow += Q[(StartPosQ + QPos)%QL];
		++QPos;
		TRow += '-';
		}

	uint SingleColCount = SIZE(QRow);
	asserta(SIZE(TRow) == SingleColCount);
	float FractId = float(IdCount)/SingleColCount;
	return FractId;
	}

static bool HasCut(const BandSeed &S)
	{
	return S.CutQ != UINT_MAX;
	}

static string RotateStr(const string &s, uint Pos)
	{
	return s.substr(Pos) + s.substr(0, Pos);
	}

// Convert a path of Q and T rotated to start at CutQ and CutT to the
// equivalent path of Q2 (Q doubled) against T.
static void CutPathToDoublePath(const string &CutPath, uint QL, uint TL,
  uint CutQ, uint CutT, string &DoublePath)
	{
// Find the column with the first letter of T.
	const uint FirstT = (TL - CutT)%TL;
	uint Col = 0;
	uint QPos = 0;
	uint TPos = 0;
	for (;; ++Col)
		{
		asserta(Col < SIZE(CutPath));
		const char c = CutPath[Col];
		if (c != 'D' && TPos == FirstT)
			break;
		if (c != 'I')
			++QPos;
		if (c != 'D')
			++TPos;
		}
	const uint Start = (CutQ + QPos)%QL;
	DoublePath = string(Start, 'D') + RotateStr(CutPath, Col) +
	  string(QL - Start, 'D');
	}

// Fill AD from a Viterbi path, of Q and T rotated to start at S.CutQ and
// S.CutT if there is a cut, otherwise of Q2 (Q doubled) against T.
static void PathToAln(const string &LabelQ, const string &Q,
  const string &LabelT, const string &T, const BandSeed &S,
  const PathInfo &PI, AlnData &AD)
	{
	if (HasCut(S))
		{
		string CutPath;
		PI.GetPathStr(CutPath);
		CutPathToDoublePath(CutPath, SIZE(Q), SIZE(T), S.CutQ, S.CutT,
		  AD.m_DoublePath);
		}
	else
		PI.GetPathStr(AD.m_DoublePath);

	uint StartPosQ = UINT_MAX;
	string QRow;
	string TRow;
	float FractId = FixPath(Q, T, AD.m_DoublePath, StartPosQ, QRow, TRow);

	AD.m_LabelQ = LabelQ;
	AD.m_LabelT = LabelT;
	AD.m_SeqQ = Q;
	AD.m_SeqT = T;
	AD.m_Plus = true;
	AD.m_StartPosQ = StartPosQ;
	AD.m_FractId = FractId;
	AD.m_QRow = QRow;
	AD.m_TRow = TRow;
	}

// A is Q2 or the rotated query, and B the target, rotated if there is a cut.
static void FullDP(const string &A, const string &B, const BandSeed &S,
  PathInfo &PI)
	{
// One buffer per thread, reused. The traceback matrix is (2*QL)*TL bytes for
// Q2, ~45MB for 5kb genomes, and allocating it per alignment was costly.
	static thread_local XDPMem Mem;
	ViterbiFastMem(Mem, A, B, HasCut(S) ? TERM_GAPS_CUT : TERM_GAPS_DOUBLED, PI);

// Release big buffers (long sequences are rare and come first in a
// length-sorted input), so threads do not each keep hundreds of MB.
	if (double(SIZE(A))*double(SIZE(B)) > 32e6)
		Mem.Clear();
	}

// Sequences to align: both rotated to start at the cut, or Q2 and T.
static void GetDPSeqs(const string &Q, const string &T, const BandSeed &S,
  string &A, string &B)
	{
	if (HasCut(S))
		{
		A = RotateStr(Q, S.CutQ);
		B = RotateStr(T, S.CutT);
		}
	else
		{
		A = Q + Q;
		B = T;
		}
	}

void AlignPairPlusOnly(const string &LabelQ, const string &Q,
  const string &LabelT, const string &T, AlnData &AD)
	{
	AD.Clear();

	BandSeed S;
	SeedBand(Q, T, 0, S);
	string A, B;
	GetDPSeqs(Q, T, S, A, B);

	PathInfo *PI = ObjMgr::GetPathInfo();
	FullDP(A, B, S, *PI);
	PathToAln(LabelQ, Q, LabelT, T, S, *PI, AD);
	ObjMgr::Down(PI);
	}

static bool BandDP(const string &A, const string &B, int Lo, int Hi, uint QL,
  const BandSeed &S, PathInfo &PI, bool &Touched)
	{
	if (HasCut(S))
		return ViterbiBandCut(A, B, Lo, Hi, S, PI, Touched);
	return ViterbiBandMem(A, B, Lo, Hi, QL, PI, Touched);
	}

static uint64 g_BandedCount;
static uint64 g_FullCount;
static uint64 g_SeedRejectCount;
static uint64 g_TrustedNarrowCount;
static uint64 g_HspRejectCount;

// HSP filter: reject without DP if the best ungapped HSP scores below
// max(g_MinHsp, g_MinHspFrac*QL), both scaled by HspIdFactor (see below).
static uint g_MinHsp;
static double g_MinHspFrac;

void SetHspFilter(uint MinHsp, double MinHspFrac)
	{
	g_MinHsp = MinHsp;
	g_MinHspFrac = MinHspFrac;
	}

/***
Thresholds were set at -id 0.7, where on uniques.len100to10k.fa samples
max(30, 0.04*QL) skipped 59-94% of reject alignments and lost 1 of ~29k
hits; the weakest hit scored 0.06*QL (2-5kb) and 0.09*QL (>5kb). A hit's
expected HSP score per letter is ~(2*id - 1) with +1/-1 scoring, so below
0.7 the thresholds are scaled down by (2*id - 1)/0.4, reaching 0 (off) at
-id 0.5. Above 0.7 they are left as is (conservative).
***/
static double HspIdFactor(double MinFractId)
	{
	if (MinFractId >= 0.7)
		return 1.0;
	double f = (2*MinFractId - 1)/0.4;
	return f > 0 ? f : 0.0;
	}

// Queries at least this long take an untouched narrow-band reject as final
// (0 = never). Set once by the command; workers must not call opt().
static uint g_TrustNarrowMinL;

void SetTrustNarrowMinL(uint MinL)
	{
	g_TrustNarrowMinL = MinL;
	}

void GetBandStats(uint64 &Banded, uint64 &Full, uint64 &SeedRejected,
  uint64 &TrustedNarrow, uint64 &HspRejected)
	{
	HspRejected = g_HspRejectCount;
	Banded = g_BandedCount;
	Full = g_FullCount;
	SeedRejected = g_SeedRejectCount;
	TrustedNarrow = g_TrustedNarrowCount;
	}

/***
For -cluster and -search with -id: align Q (reverse-complemented if !Plus) to T. Returns
AD.m_FractId >= MinFractId. With -fulldp, always uses full DP.

The k-mer seed (bandalign.cpp) may show the pair cannot reach MinFractId;
then returns false without aligning, and AD is not set.

Otherwise banded DP. A banded path equals the full DP path whenever the
latter lies in the band; a path touching the band edge suggests it may not.
Misses are the costly error (a lost hit), so:
  narrow band, untouched, accepted -> accept;
  else wide band (if different), untouched -> its decision;
  else full DP.
A reject is thus only taken from a band covering every exact-match run
diagonal in the best seed window (or by the HSP filter below, a heuristic)
-- except for queries of length >=
-trust_narrow_minl, where an untouched narrow-band reject is final. Long
pairs dominate alignment time (cost ~ L^2) and at low -id their wide band
is nearly full DP; the risk is a lost hit whose optimal path leaves the
narrow band without touching its edge (e.g. a large indel).
***/
bool AlignPairStrandId(const string &LabelQ, const string &SeqQ,
  const string &LabelT, const string &SeqT, bool Plus, double MinFractId,
  AlnData &AD)
	{
	if (opt_fulldp)
		{
		AlignPairStrand(LabelQ, SeqQ, LabelT, SeqT, Plus, AD);
#pragma omp atomic
		++g_FullCount;
		return AD.m_FractId >= MinFractId;
		}

	AD.Clear();
	string Q = SeqQ;
	if (!Plus)
		RevCompInPlace(Q);
	const uint QL = SIZE(Q);

	BandSeed S;
	SeedResult SR = SeedBand(Q, SeqT, MinFractId, S);
	if (SR == SEED_REJECT)
		{
#pragma omp atomic
		++g_SeedRejectCount;
		AD.m_FractId = 0;
		return false;
		}

	{
	const double f = HspIdFactor(MinFractId);
	double MinScore = g_MinHspFrac*QL;
	if (MinScore < g_MinHsp)
		MinScore = g_MinHsp;
	MinScore *= f;
	if (MinScore > 0 && double(S.MaxHspScore) < MinScore)
		{
#pragma omp atomic
		++g_HspRejectCount;
		AD.m_FractId = 0;
		return false;
		}
	}

	string A, B;
	GetDPSeqs(Q, SeqT, S, A, B);
	PathInfo *PI = ObjMgr::GetPathInfo();
	bool Done = false;
	if (SR == SEED_OK)
		{
		bool Touched = false;
		bool Ok = BandDP(A, B, S.Lo, S.Hi, QL, S, *PI, Touched);
		bool NarrowDecides = false;
		if (Ok && !Touched)
			{
			PathToAln(LabelQ, Q, LabelT, SeqT, S, *PI, AD);
			if (AD.m_FractId >= MinFractId)
				Done = true;
			else
				NarrowDecides = true;
			}

		const bool Wider = (S.WideLo != S.Lo || S.WideHi != S.Hi);
		if (!Done && NarrowDecides && g_TrustNarrowMinL > 0 &&
		  QL >= g_TrustNarrowMinL)
			{
			Done = true;
#pragma omp atomic
			++g_TrustedNarrowCount;
			}
		else if (!Done && Wider)
			{
			Ok = BandDP(A, B, S.WideLo, S.WideHi, QL, S, *PI, Touched);
			if (Ok && !Touched)
				{
				PathToAln(LabelQ, Q, LabelT, SeqT, S, *PI, AD);
				Done = true;
				}
			}
		else if (!Done && NarrowDecides)
			Done = true;	// narrow band is the wide band
		}

	if (Done)
		{
#pragma omp atomic
		++g_BandedCount;
		}
	else
		{
		FullDP(A, B, S, *PI);
		PathToAln(LabelQ, Q, LabelT, SeqT, S, *PI, AD);
#pragma omp atomic
		++g_FullCount;
		}
	ObjMgr::Down(PI);
	AD.m_Plus = Plus;
	return AD.m_FractId >= MinFractId;
	}

void AlignPair(
  const string &LabelQ, const string &SeqQ,
  const string &LabelT, const string &SeqT,
  AlnData &AD)
	{
	string SeqQRC = SeqQ;
	RevCompInPlace(SeqQRC);

	AlnData ADPlus;
	AlnData ADMinus;

	AlignPairPlusOnly(LabelQ, SeqQ, LabelT, SeqT, ADPlus);

// Callers mark -plusonly used; workers must not call opt().
	if (opt_plusonly)
		ADMinus.m_FractId = -1.0;
	else
		AlignPairPlusOnly(LabelQ, SeqQRC, LabelT, SeqT, ADMinus);

	if (ADPlus.m_FractId >= ADMinus.m_FractId)
		{
		AD = ADPlus;
		AD.m_Plus = true;
		}
	else
		{
		AD = ADMinus;
		AD.m_Plus = false;
		}
	}

void AlignPairStrand(
  const string &LabelQ, const string &SeqQ,
  const string &LabelT, const string &SeqT,
  bool Plus, AlnData &AD)
	{
	if (Plus)
		{
		AlignPairPlusOnly(LabelQ, SeqQ, LabelT, SeqT, AD);
		AD.m_Plus = true;
		}
	else
		{
		string SeqQRC = SeqQ;
		RevCompInPlace(SeqQRC);
		AlignPairPlusOnly(LabelQ, SeqQRC, LabelT, SeqT, AD);
		AD.m_Plus = false;
		}
	}
