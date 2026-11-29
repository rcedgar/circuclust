#include "myutils.h"
#include "seqdb.h"
#include "alndata.h"
#include "objmgr.h"
#include "seq.h"

void SetSubstMx(const SeqDB &DB);
void PrepareUSort(unsigned ThreadCount);
void ScoreQueryRange(const string &Query, uint MinTargetLength, uint MaxTargetLength,
  const SeqDB &DB, unsigned Begin, unsigned End,
  unsigned *WordCounts, char *PlusStrand);
void USortS(const string &Query, uint MinTargetLength, uint MaxTargetLength,
  const SeqDB &DB, vector<unsigned> &WordCounts, vector<unsigned> &Order,
  vector<char> &PlusStrand);
void AlignPairStrand(const string &LabelQ, const string &SeqQ,
  const string &LabelT, const string &SeqT, bool Plus, AlnData &AD);
void SeqToFasta(FILE *f, const char *Label, const byte *Seq, unsigned L);
void SeqToFasta(FILE *f, const string &Label, const string &Seq);
bool ReportOverhangs(FILE *f, const AlnData &AD);
void RotateLongorf(string &QuerySeq);
unsigned GetWord(const byte *Seq);

extern unsigned opt_w;

SeqDB *g_RefDB;

static SeqDB g_DB;
static FILE *g_fTsv;
static FILE *g_fFa;
static FILE *g_fAln;
static FILE *g_fOv;
static bool g_Explode;
static string g_ExplodeDir;

static const uint MINL = 32;

// Max failed alignments per query in each search phase, 0 = no limit.
// Read once in cmd_cluster; workers must not call opt().
static uint g_MaxRejects;

// Candidate from the snapshot (centroids from earlier batches), in search order.
enum CandOutcome
	{
	CAND_SKIP,		// below GetMinWordCount, not aligned
	CAND_REJECT,
	CAND_HIT
	};

struct SnapCand
	{
	uint WordCount;
	uint TargetIndex;
	CandOutcome Outcome;
	};

// Snapshot search result for one query. Cands stops at the first hit, or once
// it holds g_MaxRejects rejects, which is all RepairQuery can need.
struct SnapHit
	{
	bool Short;
	uint TopWordCount;
	vector<SnapCand> Cands;
	AlnData HitAD;
	};

static void LengthBand(uint QL, double MinFractId, uint &MinTL, uint &MaxTL)
	{
	uint MaxDeltaL = uint(QL*(1 - MinFractId));
	if (MaxDeltaL < 8)
		MaxDeltaL = 8;
	MinTL = QL - MaxDeltaL;
	MaxTL = QL + MaxDeltaL;
	}

/***
Lower bound on the word count (as computed by ScoreQueryRange) of any target
whose alignment to the query can reach MinFractId. Candidates below it are
rejected without alignment; no hits are lost.

FractId = Ids/Cols, and the differences d = Cols - Ids satisfy Cols <= MinL + d,
so d <= MinL*(1 - MinFractId)/MinFractId. The alignment is an edit script
between T and a rotation of Q with at most d edits, and each edit destroys at
most k of T's k-mers (q-gram lemma). So at least (TL - k + 1) - k*d target
k-mers occur in the rotated query. Up to k - 1 of those span the rotation
junction and are missing from the linear query, and target k-mers with a
non-alphabet letter (e.g. N) are never counted but can still align as
identities. The word count is a superset of what remains.

One difference is added to d as slack for float rounding of m_FractId.
***/
static uint GetMinWordCount(uint QL, const byte *T, uint TL, double MinFractId)
	{
	const uint k = opt_w;
	if (MinFractId <= 0 || TL < k)
		return 0;

	uint InvalidWords = 0;
	for (uint i = 0; i + k <= TL; ++i)
		if (GetWord(T + i) == UINT_MAX)
			++InvalidWords;

	const uint MinL = (QL < TL ? QL : TL);
	const double MaxDiffs = floor(MinL*(1 - MinFractId)/MinFractId) + 1;
	const double Bound = double(TL - k + 1) - k*MaxDiffs - (k - 1) - InvalidWords;
	return Bound > 0 ? uint(Bound) : 0;
	}

static void SearchSnapshot(const SeqDB &DB, const string &QueryLabel,
  const string &QuerySeq, double MinFractId, SnapHit &R)
	{
	R.Short = false;
	R.TopWordCount = 0;
	R.Cands.clear();

	const uint QL = SIZE(QuerySeq);
	if (QL < MINL)
		{
		R.Short = true;
		return;
		}

	uint MinTL = 0;
	uint MaxTL = 0;
	LengthBand(QL, MinFractId, MinTL, MaxTL);

	vector<uint> WordCounts;
	vector<uint> Order;
	vector<char> PlusStrand;
	USortS(QuerySeq, MinTL, MaxTL, DB, WordCounts, Order, PlusStrand);

	const uint N = SIZE(Order);
	if (N == 0)
		return;

	R.TopWordCount = WordCounts[Order[0]];
	if (R.TopWordCount == 0)
		return;

// RepairQuery's floor is at least this high, so this covers every snapshot
// candidate it can reach.
	const uint Floor = R.TopWordCount/2;
	for (uint i = 0; i < N; ++i)
		{
		const uint TargetSeqIndex = Order[i];
		const uint WordCount = WordCounts[TargetSeqIndex];
		if (WordCount < Floor)
			break;

	// Every earlier candidate was a reject, since a hit returns.
		if (g_MaxRejects > 0 && i >= g_MaxRejects)
			break;

		SnapCand C;
		C.WordCount = WordCount;
		C.TargetIndex = TargetSeqIndex;
		C.Outcome = CAND_REJECT;

		if (WordCount < GetMinWordCount(QL, DB.GetSeq(TargetSeqIndex),
		  DB.GetSeqLength(TargetSeqIndex), MinFractId))
			{
			C.Outcome = CAND_SKIP;
			R.Cands.push_back(C);
			continue;
			}

		string TargetLabel;
		string TargetSeq;
		DB.GetStrs(TargetSeqIndex, TargetLabel, TargetSeq);

		AlnData AD;
		AlignPairStrand(QueryLabel, QuerySeq, TargetLabel, TargetSeq,
		  PlusStrand[TargetSeqIndex] != 0, AD);
		if (AD.m_FractId >= MinFractId)
			{
			C.Outcome = CAND_HIT;
			R.Cands.push_back(C);
			R.HitAD = AD;
			return;
			}
		R.Cands.push_back(C);
		}
	}

enum RepairDecision
	{
	DEC_SNAP,
	DEC_NEW,
	DEC_MISS
	};

// Descending word count, ties by ascending index, so the order is fully
// determined. NewDB indexes follow global centroid order.
struct CmpWordDesc
	{
	const vector<uint> *Counts;

	bool operator()(uint a, uint b) const
		{
		const uint ca = (*Counts)[a];
		const uint cb = (*Counts)[b];
		if (ca != cb)
			return ca > cb;
		return a < b;
		}
	};

static bool AlignNewTarget(const string &QueryLabel, const string &QuerySeq,
  const SeqDB &NewDB, uint Target, bool Plus, double MinFractId, AlnData &AD)
	{
	string TargetLabel;
	string TargetSeq;
	NewDB.GetStrs(Target, TargetLabel, TargetSeq);
	AlignPairStrand(QueryLabel, QuerySeq, TargetLabel, TargetSeq, Plus, AD);
	return AD.m_FractId >= MinFractId;
	}

/***
Decide the query against all centroids, as if searched serially: snapshot and
batch-new candidates are merged by descending word count (ties by global
index, and every snapshot centroid precedes every new one), with one floor
(top/2 over both) and one g_MaxRejects budget. The result therefore does not
depend on batch boundaries, so batch size and thread count only affect speed.

The new candidates that may need aligning are found first, assuming each is
a reject, and aligned in parallel. The merged walk is then replayed with the
real outcomes; up to the first hit it is the same walk.
***/
static RepairDecision RepairQuery(const string &QueryLabel, const string &QuerySeq,
  const SeqDB &NewDB, const vector<uint> &NewToGlobal, double MinFractId,
  const SnapHit &Snap, uint &HitGlobal, AlnData &NewAD)
	{
	const uint QL = SIZE(QuerySeq);
	uint MinTL = 0;
	uint MaxTL = 0;
	LengthBand(QL, MinFractId, MinTL, MaxTL);

	const unsigned N = NewDB.GetSeqCount();
	vector<uint> WordCounts(N, 0);
	vector<char> PlusStrand(N, 1);
	vector<uint> Order(N);

	if (N >= 32)
		{
#pragma omp parallel
		{
		const unsigned T = (unsigned) omp_get_num_threads();
		const unsigned tid = (unsigned) omp_get_thread_num();
		const unsigned Begin = (unsigned) ((uint64) N * tid / T);
		const unsigned End = (unsigned) ((uint64) N * (tid + 1) / T);
		if (Begin < End)
			ScoreQueryRange(QuerySeq, MinTL, MaxTL, NewDB, Begin, End,
			  &WordCounts[0], &PlusStrand[0]);
		}
		for (unsigned i = 0; i < N; ++i)
			Order[i] = i;
		CmpWordDesc Cmp;
		Cmp.Counts = &WordCounts;
		sort(Order.begin(), Order.end(), Cmp);
		}
	else
		USortS(QuerySeq, MinTL, MaxTL, NewDB, WordCounts, Order, PlusStrand);

	uint NewTop = 0;
	if (N > 0)
		NewTop = WordCounts[Order[0]];

	uint CombinedTop = Snap.TopWordCount;
	if (NewTop > CombinedTop)
		CombinedTop = NewTop;
	if (CombinedTop == 0)
		return DEC_MISS;
	const uint Floor = CombinedTop/2;

// Merged walk. Each step is a snapshot candidate (Step >= 0 indexes
// Snap.Cands) or a new candidate to align (Step < 0, -1 - index into
// CandTarget). Skipped new candidates only consume budget.
	const vector<SnapCand> &SC = Snap.Cands;
	const uint NSC = SIZE(SC);
	vector<int> Steps;
	vector<uint> CandTarget;
	vector<char> CandPlus;
	uint io = 0;
	uint in = 0;
	uint Rejects = 0;
	for (;;)
		{
		const bool HaveOld = (io < NSC);
		const bool HaveNew = (in < N);
		if (!HaveOld && !HaveNew)
			break;
		const bool TakeOld = HaveOld &&
		  (!HaveNew || SC[io].WordCount >= WordCounts[Order[in]]);
		const uint WordCount = (TakeOld ? SC[io].WordCount : WordCounts[Order[in]]);
		if (WordCount < Floor)
			break;
		if (g_MaxRejects > 0 && Rejects >= g_MaxRejects)
			break;

		if (TakeOld)
			{
			Steps.push_back((int) io);
			if (SC[io].Outcome == CAND_HIT)
				break;
			++io;
			++Rejects;
			continue;
			}

		const uint TargetSeqIndex = Order[in++];
		++Rejects;
		if (WordCount < GetMinWordCount(QL, NewDB.GetSeq(TargetSeqIndex),
		  NewDB.GetSeqLength(TargetSeqIndex), MinFractId))
			continue;
		Steps.push_back(-1 - (int) SIZE(CandTarget));
		CandTarget.push_back(TargetSeqIndex);
		CandPlus.push_back(PlusStrand[TargetSeqIndex]);
		}

	const unsigned NC = SIZE(CandTarget);
	vector<char> CandPass(NC, 0);
	vector<AlnData> CandAD(NC);
#pragma omp parallel for schedule(dynamic) if (NC >= 2)
	for (int i = 0; i < (int) NC; ++i)
		{
		if (AlignNewTarget(QueryLabel, QuerySeq, NewDB, CandTarget[i],
		  CandPlus[i] != 0, MinFractId, CandAD[i]))
			CandPass[i] = 1;
		}

	const uint NS = SIZE(Steps);
	for (uint s = 0; s < NS; ++s)
		{
		const int Step = Steps[s];
		if (Step >= 0)
			{
			if (SC[Step].Outcome == CAND_HIT)
				{
				HitGlobal = SC[Step].TargetIndex;
				return DEC_SNAP;
				}
			continue;
			}
		const uint c = (uint) (-1 - Step);
		if (CandPass[c])
			{
			HitGlobal = NewToGlobal[CandTarget[c]];
			NewAD = CandAD[c];
			return DEC_NEW;
			}
		}
	return DEC_MISS;
	}

static void OnHit(const AlnData &AD, uint TargetSeqIndex)
	{
	if (g_fTsv != 0)
		{
		fprintf(g_fTsv, "H");
		fprintf(g_fTsv, "\t%s", AD.m_LabelQ.c_str());
		fprintf(g_fTsv, "\t%s", AD.m_LabelT.c_str());
		fprintf(g_fTsv, "\t%c", pom(AD.m_Plus));
		fprintf(g_fTsv, "\t%.1f", 100.0*AD.m_FractId);
		fprintf(g_fTsv, "\t%u", AD.m_StartPosQ);
		fprintf(g_fTsv, "\n");
		}

	if (g_fAln != 0)
		AD.WriteAln(g_fAln);

	if (g_Explode)
		{
		string FileName = g_ExplodeDir;
		Psa(FileName, "/cluster%u", TargetSeqIndex);
		FILE *f = fopen(FileName.c_str(), "a");
		asserta(f != 0);
		AD.WriteFasta(f);
		CloseStdioFile(f);
		}
	}

static void OnNewCluster(const string &QueryLabel, 
  const string &QuerySeq, uint TargetSeqIndex)
	{
	if (g_fTsv != 0)
		{
		fprintf(g_fTsv, "C");
		fprintf(g_fTsv, "\t%s", QueryLabel.c_str());
		fprintf(g_fTsv, "\t.");
		fprintf(g_fTsv, "\t.");
		fprintf(g_fTsv, "\n");
		}

	if (g_Explode)
		{
		string FileName = g_ExplodeDir;
		Psa(FileName, "/cluster%u", TargetSeqIndex);
		FILE *f = CreateStdioFile(FileName);
		SeqToFasta(f, QueryLabel, QuerySeq);
		CloseStdioFile(f);
		}
	}

void cmd_cluster()
	{
	SeqDB Input;
	Input.FromFasta(opt(cluster));

	if (!optset_id)
		Die("-id required");
	if (optset_fastaout)
		{
		Warning("-fastaout is deprecated, use -centroids in future");
		optset_centroids = true;
		opt_centroids = opt(fastaout).c_str();
		optset_fastaout = false;
		}

	asserta(!optset_output);
	double MinFractId = opt(id);
	if (MinFractId < 0 || MinFractId > 1)
		Die("-id must be in range 0.0 to 1.0");

	g_Explode = optset_explode;
	if (g_Explode)
		g_ExplodeDir = string(opt(explode));

	g_fTsv = CreateStdioFile(opt(tsvout));
	g_fFa = CreateStdioFile(opt(centroids));
	g_fAln = CreateStdioFile(opt(alnout));

	if (optset_overhangs)
		{
		g_fOv = CreateStdioFile(opt(overhangs));
		setbuf(g_fOv, 0);
		}
	const uint MaxOv = (optset_maxoverhangs ? opt(maxoverhangs) : 50);

	g_RefDB = &g_DB;

// Same default as usearch -cluster_fast. Without a cap, a query that starts
// a new cluster is aligned to nearly every centroid, because chance 8-mer
// matches put most centroids within the TopWordCount/2 floor.
	default_opt(maxrejects, 8);
	g_MaxRejects = opt(maxrejects);

	SetSubstMx(Input);
	const unsigned ThreadCount = GetRequestedThreadCount();
	omp_set_num_threads((int) ThreadCount);
	PrepareUSort(ThreadCount);

	const unsigned QuerySeqCount = Input.GetSeqCount();
// Output does not depend on batch size (see RepairQuery). Small batches keep
// most work in the parallel snapshot search; the serial repair step only
// covers centroids created within the batch. 2x threads was fastest on
// ambivirus (476 seqs, 32 threads): 27s vs 55s for 32x.
	const unsigned BatchSize = 2*ThreadCount;

	uint ShortCount = 0;
	uint ClusterCount = 0;
	uint HitCount = 0;
	uint OverhangCount = 0;

	for (unsigned BatchStart = 0; BatchStart < QuerySeqCount; )
		{
		unsigned BatchEnd = BatchStart + BatchSize;
		if (BatchEnd > QuerySeqCount)
			BatchEnd = QuerySeqCount;
		const int BatchN = (int) (BatchEnd - BatchStart);

		vector<SnapHit> Results(BatchN);
#pragma omp parallel for schedule(dynamic)
		for (int k = 0; k < BatchN; ++k)
			{
			const unsigned QuerySeqIndex = BatchStart + (unsigned) k;
			string QueryLabel;
			string QuerySeq;
			Input.GetStrs(QuerySeqIndex, QueryLabel, QuerySeq);
			SearchSnapshot(g_DB, QueryLabel, QuerySeq, MinFractId, Results[k]);
			}

// New centroids accepted earlier in this batch. Appended to g_DB only on this
// thread, after the snapshot search above has joined.
		SeqDB NewDB;
		vector<uint> NewToGlobal;
		for (int k = 0; k < BatchN; ++k)
			{
			const unsigned QuerySeqIndex = BatchStart + (unsigned) k;
			if (optset_overhangs)
				ProgressStep(QuerySeqIndex, QuerySeqCount+1, "Clustering, %u overhangs", OverhangCount);
			else
				ProgressStep(QuerySeqIndex, QuerySeqCount+1, "Clustering %u clusters %u hits",
				  ClusterCount, HitCount);

			const SnapHit &Snap = Results[k];
			if (Snap.Short)
				{
				++ShortCount;
				continue;
				}

			string QueryLabel;
			string QuerySeq;
			Input.GetStrs(QuerySeqIndex, QueryLabel, QuerySeq);

			uint HitGlobal = UINT_MAX;
			AlnData NewAD;
			const RepairDecision Decision = RepairQuery(QueryLabel, QuerySeq,
			  NewDB, NewToGlobal, MinFractId, Snap, HitGlobal, NewAD);

			if (Decision == DEC_SNAP || Decision == DEC_NEW)
				{
				const AlnData &AD = (Decision == DEC_SNAP ? Snap.HitAD : NewAD);
				const uint TargetSeqIndex = HitGlobal;
				++HitCount;
				OnHit(AD, TargetSeqIndex);
				if (optset_overhangs)
					{
					bool Ov = ReportOverhangs(g_fOv, AD);
					if (Ov)
						{
						++OverhangCount;
						if (OverhangCount > MaxOv)
							{
							ProgressLog("\n\n>%u overhangs\n", MaxOv);
							exit(0);
							}
						}
					}
				}
			else
				{
				if (opt(rotate_longorf))
					RotateLongorf(QuerySeq);
				OnNewCluster(QueryLabel, QuerySeq, ClusterCount);
				const uint GIndex = g_DB.AddSeq(QueryLabel.c_str(),
				  (const byte *) QuerySeq.c_str(), SIZE(QuerySeq));
				NewDB.AddSeq(QueryLabel.c_str(),
				  (const byte *) QuerySeq.c_str(), SIZE(QuerySeq));
				NewToGlobal.push_back(GIndex);
				SeqToFasta(g_fFa, QueryLabel, QuerySeq.c_str());
				++ClusterCount;
				}
			}
		BatchStart = BatchEnd;
		}

	if (optset_overhangs)
		ProgressStep(QuerySeqCount, QuerySeqCount+1, "Clustering, %u overhangs", OverhangCount);
	else
		ProgressStep(QuerySeqCount, QuerySeqCount+1, "Clustering %u clusters %u hits",
		  ClusterCount, HitCount);

	if (ShortCount > 0)
		Warning("%u short sequences < %unt discarded", ShortCount, MINL);

	CloseStdioFile(g_fTsv);
	CloseStdioFile(g_fFa);
	CloseStdioFile(g_fAln);
	}
