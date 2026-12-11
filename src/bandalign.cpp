#include "myutils.h"
#include "xdpmem.h"
#include "tracebit.h"
#include "pathinfo.h"
#include "mx.h"
#include "bandalign.h"
#include <math.h>

/***
Seeded, banded version of ViterbiFastMem(Q2, T) for circular alignment, where
Q2 is the query doubled, or of the two circles cut at a shared exact match.

0. Cut. Aligning Q2 to T treats T as linear, so a difference at the point
   where T happens to be cut is not aligned well. If there is an HSP which is
   too strong to be a chance match, both circles are instead cut in the middle
   of its longest exact match, where no alignment would put a gap, and aligned
   globally. The result does not depend on where the input sequences were
   cut, and the matrix is half the size. Q2 is used only if there is no
   such HSP.

1. Word-count bound (GetMinSharedWords). Any target whose alignment can
   reach MinFractId must share at least this many words with the query.

2. Diagonal votes (SeedBand). Each target word votes for diagonal
   (qpos - tpos) mod QL of each occurrence in the circular query. Words on
   one alignment path lie within a diagonal window no wider than the number
   of gap columns, so if no window of that width holds the bound's worth of
   votes, the pair cannot reach MinFractId and is rejected without DP. This
   is lossless, like (1). Otherwise the band is the diagonal extent of
   exact-match runs within the best window, plus a margin.

3. Banded DP (ViterbiBandMem). Same recurrence, scores, float operation
   order and tie-breaking as ViterbiFastMem, restricted to cells whose
   diagonal i-j is in the band, repeated at +/-QL so that all three
   representations of the rotation in Q2 are covered. Cells outside the
   band are MINUS_INFINITY; the terminal-gap edges (column 0, column LB,
   row 0, row LA) are computed in full. If the full DP's optimal path lies
   inside the band, the banded DP returns exactly the same path (banded
   cell values are <= full values, and equal along that path). If the
   banded path touches a band edge, the caller falls back to full DP.
***/

extern float **g_SubstMx;
extern unsigned opt_w;
unsigned GetWord(const byte *Seq);

static const float GAP_OPEN = -10.0;
static const float GAP_EXT = -1.0;

// Margin added to each side of the seeded diagonal extent.
static const int BAND_MARGIN = 32;

// A diagonal counts towards the band extent once it has a run of this many
// consecutive word matches (an exact match of RUN_WORDS + k - 1 letters);
// isolated chance matches rarely form one.
static const unsigned RUN_WORDS = 4;

// Max diagonal gap between run diagonals joined into one band extent.
static const int RUN_GAP = 64;

/***
Lower bound on the number of target words (positions in T whose word occurs
in the query) for any alignment with FractId >= MinFractId, as computed by
FixPath in alignpair.cpp.

The rows hold all QL query letters and all TL target letters. With Ids
identity columns and d other columns, FractId = Ids/(Ids + d) >= id gives
d <= Ids*(1-id)/id, Ids <= min(QL, TL).

The rows are an edit script with d edits between T and a rotation of the
query, and each edit destroys at most k of its words (q-gram lemma), so at
least (TL - k + 1) - k*d target words match the rotated query. Then subtract
k - 1 words spanning the rotation junction (absent from the linear query) and
target words with a non-alphabet letter (never counted, but can align as
identities, e.g. N). One extra difference is allowed for float rounding.
***/
static double GetMinMatchedWords(uint QL, uint TL, double MinFractId)
	{
	const double k = opt_w;
	const double MaxIds = (QL < TL ? QL : TL);
	const double d = MaxIds*(1 - MinFractId)/MinFractId + 1;
	return (TL - k + 1) - k*d - (k - 1);
	}

static uint CountInvalidWords(const byte *T, uint TL)
	{
	const uint k = opt_w;
	uint n = 0;
	for (uint i = 0; i + k <= TL; ++i)
		if (GetWord(T + i) == UINT_MAX)
			++n;
	return n;
	}

uint GetMinSharedWords(uint QL, const byte *T, uint TL, double MinFractId)
	{
	if (MinFractId <= 0 || TL < opt_w)
		return 0;
	double Bound = GetMinMatchedWords(QL, TL, MinFractId) -
	  CountInvalidWords(T, TL);
	return Bound > 0 ? uint(Bound) : 0;
	}

// Max diagonal spread of one alignment path: at most one per gap column.
static uint GetMaxDiagSpread(uint QL, uint TL, double MinFractId)
	{
	const uint MinL = (QL < TL ? QL : TL);
	return uint(floor(MinL*(1 - MinFractId)/MinFractId)) + 2;
	}

struct SeedMem
	{
	vector<int> Head;		// word -> last query pos, -1 if none
	vector<int> Next;		// query pos -> previous pos with same word
	vector<uint> Votes;		// diagonal -> votes
	vector<uint> Runs;		// diagonal -> number of runs >= RUN_WORDS
	vector<int> LastT;		// diagonal -> last target pos voting
	vector<uint> RunLen;	// diagonal -> current run length
	vector<uint> HspScore;	// diagonal -> best HSP score
	vector<int> HspEnd;		// diagonal -> last target pos of an HSP found on it
	vector<uint> TouchedWords;
	};

// Ungapped HSP scoring (+1 / -1) and X-drop for extending runs.
static const int HSP_MATCH = 1;
static const int HSP_MISMATCH = -1;
static const int HSP_XDROP = 16;

// Min HSP score for a cut. The best chance HSP of two unrelated 2kb sequences
// scores about 15, and one in 1e8 such pairs has 30.
static const int MIN_CUT_HSP = 30;

// Min HSP score for a diagonal to be included in the narrow band, however far
// from the strongest. Expect < 0.01 chance HSPs with this score in unrelated
// 8kb sequences.
static const uint MIN_BAND_HSP = 20;

// Extend the exact run T[Lo..Hi] on diagonal d (query pos = (t + d) % QL)
// in both directions; returns the HSP score and sets Start and End to its
// first and last target positions.
static int ExtendHsp(const byte *Q, uint QL, const byte *T, uint TL, uint d,
  int Lo, int Hi, int &Start, int &End)
	{
	int Score = (Hi - Lo + 1)*HSP_MATCH;

	int Best = 0;
	int s = 0;
	End = Hi;
	for (int i = Hi + 1; i < (int) TL; ++i)
		{
		s += (toupper(T[i]) == toupper(Q[(i + d)%QL]) ? HSP_MATCH : HSP_MISMATCH);
		if (s > Best)
			{
			Best = s;
			End = i;
			}
		else if (Best - s > HSP_XDROP)
			break;
		}
	Score += Best;

	Best = 0;
	s = 0;
	Start = Lo;
	for (int i = Lo - 1; i >= 0; --i)
		{
		s += (toupper(T[i]) == toupper(Q[(i + d)%QL]) ? HSP_MATCH : HSP_MISMATCH);
		if (s > Best)
			{
			Best = s;
			Start = i;
			}
		else if (Best - s > HSP_XDROP)
			break;
		}
	Score += Best;
	return Score;
	}

// Target position in the middle of the longest exact match in an HSP.
static uint GetHspCut(const byte *Q, uint QL, const byte *T, uint d,
  int Start, int End)
	{
	int BestLen = 0;
	int Cut = Start;
	int Len = 0;
	for (int i = Start; i <= End; ++i)
		{
		if (toupper(T[i]) == toupper(Q[(i + d)%QL]))
			++Len;
		else
			Len = 0;
		if (Len > BestLen)
			{
			BestLen = Len;
			Cut = i - Len/2;
			}
		}
	return (uint) Cut;
	}

static uint DictSize()
	{
	extern uint g_AlphaSize;
	uint D = 1;
	for (uint i = 0; i < opt_w; ++i)
		D *= g_AlphaSize;
	return D;
	}

/***
Returns SEED_REJECT if no diagonal window can hold MinWords votes (pair
cannot reach MinFractId), SEED_NONE if there is no usable seed, else
SEED_OK with diagonal extents [Lo, Hi] (run cluster around the strongest
run diagonal, and significant HSPs) and [WideLo, WideHi] (all run diagonals in the best window).
Lo is in [0, QL) and Hi >= Lo, Hi may exceed QL - 1 if the extent wraps;
likewise for the wide extent.
***/
SeedResult SeedBand(const string &Q, const string &T, double MinFractId,
  BandSeed &S)
	{
	static thread_local SeedMem M;
	const uint k = opt_w;
	const uint QL = SIZE(Q);
	const uint TL = SIZE(T);
	S.MaxHspScore = 0;
	S.CutQ = UINT_MAX;
	S.CutT = UINT_MAX;
	if (QL < k || TL < k)
		return SEED_NONE;

	const uint D = DictSize();
	if (M.Head.size() != D)
		M.Head.assign(D, -1);
	M.Next.resize(QL);
	M.Votes.assign(QL, 0);
	M.Runs.assign(QL, 0);
	M.LastT.assign(QL, -2);
	M.RunLen.assign(QL, 0);
	M.HspEnd.assign(QL, -1);
	M.HspScore.assign(QL, 0);
	M.TouchedWords.clear();
	int MaxHsp = 0;
	uint MaxHspDiag = 0;
	int MaxHspStart = 0;
	int MaxHspEnd = 0;

// Circular query words: start positions 0..QL-1 in Q2.
	string Q2 = Q + Q.substr(0, k - 1);
	const byte *q2 = (const byte *) Q2.c_str();
	for (uint p = 0; p < QL; ++p)
		{
		uint w = GetWord(q2 + p);
		if (w == UINT_MAX)
			continue;
		if (M.Head[w] == -1)
			M.TouchedWords.push_back(w);
		M.Next[p] = M.Head[w];
		M.Head[w] = (int) p;
		}

	const byte *t = (const byte *) T.c_str();
	for (uint tp = 0; tp + k <= TL; ++tp)
		{
		uint w = GetWord(t + tp);
		if (w == UINT_MAX)
			continue;
		for (int qp = M.Head[w]; qp >= 0; qp = M.Next[qp])
			{
			uint d = (uint) (((int) qp - (int) (tp % QL) + (int) QL) % (int) QL);
			++M.Votes[d];
			if (M.LastT[d] == (int) tp - 1)
				++M.RunLen[d];
			else
				M.RunLen[d] = 1;
			M.LastT[d] = (int) tp;
			if (M.RunLen[d] == RUN_WORDS)
				{
				++M.Runs[d];
			// Run covers T[tp - RUN_WORDS + 1 .. tp + k - 1]; extend it unless
			// it lies in an HSP already found on this diagonal.
				const int Lo = (int) tp - (int) RUN_WORDS + 1;
				if (Lo > M.HspEnd[d])
					{
					int Start = 0;
					int End = 0;
					int Score = ExtendHsp((const byte *) Q.c_str(), QL, t, TL, d,
					  Lo, (int) (tp + k - 1), Start, End);
					M.HspEnd[d] = End;
					if ((uint) Score > M.HspScore[d])
						M.HspScore[d] = (uint) Score;
					if (Score > MaxHsp)
						{
						MaxHsp = Score;
						MaxHspDiag = d;
						MaxHspStart = Start;
						MaxHspEnd = End;
						}
					}
				}
			}
		}
	S.MaxHspScore = (uint) MaxHsp;
	if (MaxHsp >= MIN_CUT_HSP)
		{
		S.CutT = GetHspCut((const byte *) Q.c_str(), QL, t, MaxHspDiag,
		  MaxHspStart, MaxHspEnd);
		S.CutQ = (S.CutT + MaxHspDiag)%QL;
		}

	for (uint i = 0; i < SIZE(M.TouchedWords); ++i)
		M.Head[M.TouchedWords[i]] = -1;

	if (MinFractId <= 0)
		return SEED_NONE;

// Best circular window of width Wd.
	uint Wd = GetMaxDiagSpread(QL, TL, MinFractId);
	if (Wd > QL)
		Wd = QL;
	uint Sum = 0;
	for (uint d = 0; d < Wd; ++d)
		Sum += M.Votes[d];
	uint BestSum = Sum;
	uint BestStart = 0;
	for (uint s = 1; s < QL; ++s)
		{
		Sum += M.Votes[(s + Wd - 1) % QL];
		Sum -= M.Votes[s - 1];
		if (Sum > BestSum)
			{
			BestSum = Sum;
			BestStart = s;
			}
		}

		{
		double MinWords = GetMinMatchedWords(QL, TL, MinFractId) -
		  CountInvalidWords(t, TL);
		if (double(BestSum) < MinWords)
			return SEED_REJECT;
		}

// Extent of diagonals with runs, within the best window: start at the run
// diagonal with most votes and extend across run diagonals no more than
// RUN_GAP apart, so isolated chance runs do not widen the band.
	int Best = -1;
	for (uint x = 0; x < Wd; ++x)
		{
		uint d = (BestStart + x) % QL;
		if (M.Runs[d] > 0 && (Best < 0 || M.Votes[d] > M.Votes[(BestStart + Best) % QL]))
			Best = (int) x;
		}
	if (Best < 0)
		return SEED_NONE;

	int First = Best;
	int Last = Best;
	for (int x = Best - 1; x >= 0 && First - x <= RUN_GAP; --x)
		if (M.Runs[(BestStart + x) % QL] > 0)
			First = x;
	for (int x = Best + 1; x < (int) Wd && x - Last <= RUN_GAP; ++x)
		if (M.Runs[(BestStart + x) % QL] > 0)
			Last = x;

	int WideFirst = First;
	int WideLast = Last;
	for (int x = 0; x < (int) Wd; ++x)
		if (M.Runs[(BestStart + x) % QL] > 0)
			{
			if (x < WideFirst)
				WideFirst = x;
			if (x > WideLast)
				WideLast = x;
			}

// The narrow band also covers significant HSPs on other diagonals, which are
// segments of the alignment displaced by long or many gaps. Without them its
// path could be accepted though a better one exists. Offsets from the
// strongest diagonal are taken the shorter way round the circle.
	int FirstOffset = First - Best;
	int LastOffset = Last - Best;
	for (int x = 0; x < (int) Wd; ++x)
		if (M.HspScore[(BestStart + x) % QL] >= MIN_BAND_HSP)
			{
			int Offset = x - Best;
			if (Offset > (int) QL/2)
				Offset -= QL;
			else if (Offset < -(int) QL/2)
				Offset += QL;
			FirstOffset = min(FirstOffset, Offset);
			LastOffset = max(LastOffset, Offset);
			}
	const int BestDiag = (int) ((BestStart + Best) % QL);
	S.Lo = BestDiag + FirstOffset;
	S.Hi = BestDiag + LastOffset;
	if (S.Lo < 0)
		{
		S.Lo += QL;
		S.Hi += QL;
		}
	S.WideLo = (int) BestStart + WideFirst;
	S.WideHi = (int) BestStart + WideLast;
	if (S.WideLo >= (int) QL)
		{
		S.WideLo -= QL;
		S.WideHi -= QL;
		}
	return SEED_OK;
	}

/***
Banded DP. Diagonal intervals are [Lo + m*QL - MARGIN, Hi + m*QL + MARGIN]
for m = -1, 0, 1, clipped to the matrix, sorted and merged.
Cell (i, j) means prefixes A[0..i), B[0..j), as DPM/DPD/DPI in
ViterbiFastMem. Interior cells: i in 1..LA, j in 1..LB for M; j in
1..LB-1 for D; i in 1..LA-1 for I. Edge chains: D column 0 (D0), D column
LB (DL), I row 0 (I0), I row LA (IL).
***/

struct BandIv
	{
	int Lo;		// min diagonal i - j
	int Hi;		// max diagonal
	int Base;	// offset of this interval in a row buffer
	};

// TB bits per band cell.
static const byte BT_M_FROM_D = 0x01;
static const byte BT_M_FROM_I = 0x02;
static const byte BT_D_FROM_M = 0x04;
static const byte BT_I_FROM_M = 0x08;

struct BandMem
	{
	vector<BandIv> Ivs;
	vector<float> PrevM, PrevD, PrevI, CurM, CurD, CurI;
	vector<byte> TB;		// (LA+1) * Width
	vector<float> D0, DL, I0, IL;
	vector<byte> D0Bit, DLBit, I0Bit, ILBit;
	vector<float> LastRowM;	// M[LA][j], j = 0..LB
	};

static int FindIv(const vector<BandIv> &Ivs, int d)
	{
	for (int n = 0; n < (int) Ivs.size(); ++n)
		if (d >= Ivs[n].Lo && d <= Ivs[n].Hi)
			return n;
	return -1;
	}

// Band is diagonals SeedLo to SeedHi, plus a margin, repeated at +/-QL.
static bool ViterbiBand(const string &A, const string &B, int SeedLo, int SeedHi,
  uint QL, const TermGaps &TG, PathInfo &PI, bool &Touched)
	{
	static thread_local BandMem Mem;
	const int LA = (int) SIZE(A);
	const int LB = (int) SIZE(B);
	Touched = false;

	vector<BandIv> &Ivs = Mem.Ivs;
	Ivs.clear();
	for (int m = -1; m <= 1; ++m)
		{
		BandIv Iv;
		Iv.Lo = SeedLo + m*(int) QL - BAND_MARGIN;
		Iv.Hi = SeedHi + m*(int) QL + BAND_MARGIN;
	// Interior cells have i - j in [1 - LB, LA - 1].
		if (Iv.Lo < 1 - LB)
			Iv.Lo = 1 - LB;
		if (Iv.Hi > LA - 1)
			Iv.Hi = LA - 1;
		if (Iv.Lo > Iv.Hi)
			continue;
		if (!Ivs.empty() && Iv.Lo <= Ivs.back().Hi + 1)
			{
			if (Iv.Hi > Ivs.back().Hi)
				Ivs.back().Hi = Iv.Hi;
			continue;
			}
		Ivs.push_back(Iv);
		}
	int Width = 0;
	for (int n = 0; n < (int) Ivs.size(); ++n)
		{
		Ivs[n].Base = Width;
		Width += Ivs[n].Hi - Ivs[n].Lo + 1;
		}
	const int NIv = (int) Ivs.size();

	Mem.PrevM.assign(Width, MINUS_INFINITY);
	Mem.PrevD.assign(Width, MINUS_INFINITY);
	Mem.PrevI.assign(Width, MINUS_INFINITY);
	Mem.CurM.assign(Width, MINUS_INFINITY);
	Mem.CurD.assign(Width, MINUS_INFINITY);
	Mem.CurI.assign(Width, MINUS_INFINITY);
	const size_t TBBytes = size_t(LA + 1)*size_t(Width);
// Release a big traceback buffer once alignments are small again.
	if (Mem.TB.capacity() > 64*1024*1024 && TBBytes < Mem.TB.capacity()/4)
		vector<byte>().swap(Mem.TB);
	Mem.TB.resize(TBBytes);
	Mem.D0.assign(LA + 1, MINUS_INFINITY);
	Mem.DL.assign(LA + 1, MINUS_INFINITY);
	Mem.D0Bit.assign(LA + 1, 0);
	Mem.DLBit.assign(LA + 1, 0);
	Mem.I0.assign(LB + 1, MINUS_INFINITY);
	Mem.IL.assign(LB + 1, MINUS_INFINITY);
	Mem.I0Bit.assign(LB + 1, 0);
	Mem.ILBit.assign(LB + 1, 0);
	Mem.LastRowM.assign(LB + 1, MINUS_INFINITY);

	float *PrevM = Mem.PrevM.data();
	float *PrevD = Mem.PrevD.data();
	float *PrevI = Mem.PrevI.data();
	float *CurM = Mem.CurM.data();
	float *CurD = Mem.CurD.data();
	float *CurI = Mem.CurI.data();

// Row 0: I chain. I[0][j] from M[0][j-1] (0 at j=1, else -inf), ties to M.
	for (int j = 1; j <= LB; ++j)
		{
		float MPrev = (j == 1 ? 0.0f : MINUS_INFINITY);
		float Ext = Mem.I0[j-1] + TG.Ext;
		float Open = MPrev + TG.Open;
		if (Open >= Ext)
			{
			Mem.I0[j] = Open;
			Mem.I0Bit[j] = 1;
			}
		else
			Mem.I0[j] = Ext;
		}

// PrevM etc. hold row i-1; row 0 has no interior cells.
	for (int i = 1; i <= LA; ++i)
		{
	// D column 0: from M[i-1][0] (0 at i=1, else -inf), ties to M.
		{
		float MPrev = (i == 1 ? 0.0f : MINUS_INFINITY);
		float Ext = Mem.D0[i-1] + TG.Ext;
		float Open = MPrev + TG.Open;
		if (Open >= Ext)
			{
			Mem.D0[i] = Open;
			Mem.D0Bit[i] = 1;
			}
		else
			Mem.D0[i] = Ext;
		}

	// D column LB: from M[i-1][LB], ties to M.
		{
		float MPrev = MINUS_INFINITY;
		if (i - 1 >= 1)
			{
			int n = FindIv(Ivs, i - 1 - LB);
			if (n >= 0)
				MPrev = PrevM[Ivs[n].Base + (i - 1 - LB) - Ivs[n].Lo];
			}
		float Ext = Mem.DL[i-1] + TG.Ext;
		float Open = MPrev + TG.Open;
		if (Open >= Ext)
			{
			Mem.DL[i] = Open;
			Mem.DLBit[i] = 1;
			}
		else
			Mem.DL[i] = Ext;
		}

		const byte a = A[i-1];
		const float *MxRow = g_SubstMx[a];
		byte *TBRow = Mem.TB.data() + size_t(i)*size_t(Width);

	// Intervals in descending diagonal = ascending j, so I[i][j-1] is
	// computed before I[i][j].
		for (int n = NIv - 1; n >= 0; --n)
			{
			const BandIv &Iv = Ivs[n];
			int jlo = i - Iv.Hi;
			int jhi = i - Iv.Lo;
			if (jlo < 1)
				jlo = 1;
			if (jhi > LB)
				jhi = LB;
			for (int j = jlo; j <= jhi; ++j)
				{
				const int x = Iv.Base + (i - j) - Iv.Lo;
				byte Bits = 0;

			// M[i][j] from (i-1, j-1), same diagonal.
				float Mp, Dp, Ip;
				if (i == 1 && j == 1)
					{
					Mp = 0;
					Dp = MINUS_INFINITY;
					Ip = MINUS_INFINITY;
					}
				else if (i == 1)
					{
					Mp = MINUS_INFINITY;
					Dp = MINUS_INFINITY;
					Ip = Mem.I0[j-1];
					}
				else if (j == 1)
					{
					Mp = MINUS_INFINITY;
					Dp = Mem.D0[i-1];
					Ip = MINUS_INFINITY;
					}
				else
					{
					Mp = PrevM[x];
					Dp = (j - 1 <= LB - 1 ? PrevD[x] : MINUS_INFINITY);
					Ip = PrevI[x];
					}
				float xM = Mp;
				if (Dp > xM)
					{
					xM = Dp;
					Bits = BT_M_FROM_D;
					}
				if (Ip > xM)
					{
					xM = Ip;
					Bits = BT_M_FROM_I;
					}
				CurM[x] = xM + MxRow[(byte) B[j-1]];

			// D[i][j] from (i-1, j), diagonal - 1.
				if (j <= LB - 1)
					{
					float Mu = MINUS_INFINITY;
					float Du = MINUS_INFINITY;
					if (i >= 2 && (i - j - 1) >= Iv.Lo)
						{
						Mu = PrevM[x - 1];
						Du = PrevD[x - 1];
						}
					float Ext = Du + GAP_EXT;
					float Open = Mu + GAP_OPEN;
					if (Open >= Ext)
						{
						CurD[x] = Open;
						Bits |= BT_D_FROM_M;
						}
					else
						CurD[x] = Ext;
					}
				else
					CurD[x] = MINUS_INFINITY;

			// I[i][j] from (i, j-1), diagonal + 1.
				if (i <= LA - 1)
					{
					float Ml = MINUS_INFINITY;
					float Il = MINUS_INFINITY;
					if (j >= 2 && (i - j + 1) <= Iv.Hi)
						{
						Ml = CurM[x + 1];
						Il = CurI[x + 1];
						}
					float Ext = Il + GAP_EXT;
					float Open = Ml + GAP_OPEN;
					if (Open >= Ext)
						{
						CurI[x] = Open;
						Bits |= BT_I_FROM_M;
						}
					else
						CurI[x] = Ext;
					}
				else
					CurI[x] = MINUS_INFINITY;

				TBRow[x] = Bits;
				}
			}

		if (i == LA)
			{
			for (int n = 0; n < NIv; ++n)
				{
				const BandIv &Iv = Ivs[n];
				int jlo = i - Iv.Hi;
				int jhi = i - Iv.Lo;
				if (jlo < 1)
					jlo = 1;
				if (jhi > LB)
					jhi = LB;
				for (int j = jlo; j <= jhi; ++j)
					Mem.LastRowM[j] = CurM[Iv.Base + (i - j) - Iv.Lo];
				}
			}

	// Cur becomes Prev. Row i+1 reads Prev only at cells (i, j') with
	// j' in 1..LB on a band diagonal, all of which were written above;
	// stale values elsewhere in the buffers are never read.
		swap(PrevM, CurM);
		swap(PrevD, CurD);
		swap(PrevI, CurI);
		}

// Row LA: I chain from M[LA][j-1], strict > as ViterbiFastMem.
	for (int j = 1; j <= LB; ++j)
		{
		float Ext = Mem.IL[j-1] + TG.Ext;
		float Open = Mem.LastRowM[j-1] + TG.Open;
		if (j == 1)
			{
		// ViterbiFastMem leaves DPI[LA][1] at -inf.
			Mem.IL[j] = MINUS_INFINITY;
			continue;
			}
		if (Open > Ext)
			{
			Mem.IL[j] = Open;
			Mem.ILBit[j] = 1;
			}
		else
			Mem.IL[j] = Ext;
		}

	float FinalM = Mem.LastRowM[LB];
	float FinalD = Mem.DL[LA];
	float FinalI = Mem.IL[LB];
	float Score = FinalM;
	char State = 'M';
	if (FinalD > Score)
		{
		Score = FinalD;
		State = 'D';
		}
	if (FinalI > Score)
		{
		Score = FinalI;
		State = 'I';
		}
	if (Score < MINUS_INFINITY/2)
		return false;

// Traceback.
	PI.Alloc2(LA, LB);
	PI.SetEmpty();
	int i = LA;
	int j = LB;
	for (;;)
		{
		if (i == 0 && j == 0)
			break;
		PI.AppendChar(State);
		switch (State)
			{
		case 'M':
			{
			asserta(i > 0 && j > 0);
			int d = i - j;
			int n = FindIv(Ivs, d);
			if (n < 0)
				return false;
			if (d == Ivs[n].Lo || d == Ivs[n].Hi)
				Touched = true;
			byte Bits = Mem.TB[size_t(i)*size_t(Width) + Ivs[n].Base + d - Ivs[n].Lo];
			if (Bits & BT_M_FROM_D)
				State = 'D';
			else if (Bits & BT_M_FROM_I)
				State = 'I';
			else
				State = 'M';
			--i;
			--j;
			break;
			}
		case 'D':
			{
			asserta(i > 0);
			bool FromM;
			if (j == 0)
				FromM = (Mem.D0Bit[i] != 0);
			else if (j == LB)
				FromM = (Mem.DLBit[i] != 0);
			else
				{
				int d = i - j;
				int n = FindIv(Ivs, d);
				if (n < 0)
					return false;
				if (d == Ivs[n].Lo || d == Ivs[n].Hi)
					Touched = true;
				FromM = (Mem.TB[size_t(i)*size_t(Width) + Ivs[n].Base + d - Ivs[n].Lo] & BT_D_FROM_M) != 0;
				}
			State = (FromM ? 'M' : 'D');
			--i;
			break;
			}
		case 'I':
			{
			asserta(j > 0);
			bool FromM;
			if (i == 0)
				FromM = (Mem.I0Bit[j] != 0);
			else if (i == LA)
				FromM = (Mem.ILBit[j] != 0);
			else
				{
				int d = i - j;
				int n = FindIv(Ivs, d);
				if (n < 0)
					return false;
				if (d == Ivs[n].Lo || d == Ivs[n].Hi)
					Touched = true;
				FromM = (Mem.TB[size_t(i)*size_t(Width) + Ivs[n].Base + d - Ivs[n].Lo] & BT_I_FROM_M) != 0;
				}
			State = (FromM ? 'M' : 'I');
			--j;
			break;
			}
		default:
			asserta(false);
			}
		}
	PI.Reverse();
	return true;
	}

bool ViterbiBandMem(const string &Q2, const string &T, int Lo, int Hi,
  uint QL, PathInfo &PI, bool &Touched)
	{
	return ViterbiBand(Q2, T, Lo, Hi, QL, TERM_GAPS_DOUBLED, PI, Touched);
	}

/***
Diagonals are relative to the cut, which is on diagonal 0. Target letters from
CutT to the end of T keep their diagonals. Those before CutT come after a
whole turn of both circles, which adds QL - TL. The path starts on diagonal 0
and ends on QL - TL.

Seed diagonals are modulo QL, so a small negative diagonal may be at the far
end of a wide range. The repeats at +/-QL cover it; otherwise they are only
corners of the matrix.
***/
bool ViterbiBandCut(const string &QC, const string &TC, int Lo, int Hi,
  const BandSeed &S, PathInfo &PI, bool &Touched)
	{
	const int QL = (int) SIZE(QC);
	const int TL = (int) SIZE(TC);

// Diagonals are modulo QL, choose the turn that is closest to the band.
	int CutDiag = ((int) S.CutQ - (int) (S.CutT%QL) + QL)%QL;
	if (CutDiag < Lo && Lo - CutDiag > CutDiag + QL - Hi)
		CutDiag += QL;
	else if (CutDiag > Hi && CutDiag - Hi > Lo - (CutDiag - QL))
		CutDiag -= QL;

	const int Turn = QL - TL;
	const int CutLo = min(Lo - CutDiag, 0) + min(Turn, 0);
	const int CutHi = max(Hi - CutDiag, 0) + max(Turn, 0);
	return ViterbiBand(QC, TC, CutLo, CutHi, QL, TERM_GAPS_CUT, PI, Touched);
	}
