#include "myutils.h"
#include "seqdb.h"
#include "alndata.h"
#include "objmgr.h"
#include "seq.h"
#include "bandalign.h"
#include "kmerindex.h"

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
bool AlignPairStrandId(const string &LabelQ, const string &SeqQ,
  const string &LabelT, const string &SeqT, bool Plus, double MinFractId,
  AlnData &AD);
void GetBandStats(uint64 &Banded, uint64 &Full, uint64 &SeedRejected,
  uint64 &TrustedNarrow, uint64 &HspRejected);
void SetHspFilter(uint MinHsp, double MinHspFrac);
void SetTrustNarrowMinL(uint MinL);

SeqDB *g_RefDB;

void RevCompInPlace(string &Seq);
extern unsigned opt_w;
extern uint g_AlphaSize;

// Index over g_DB (centroids from earlier batches).
static KmerIndex g_Index;

static SeqDB g_DB;
static FILE *g_fTsv;
static FILE *g_fFa;
static FILE *g_fAln;
static FILE *g_fRot;
static FILE *g_fOv;
static bool g_Explode;
static string g_ExplodeDir;

static const uint MINL = 32;

// A query's search stops after this many accepts or rejects, UINT_MAX = no
// limit. Read once in cmd_cluster; workers must not call opt().
static uint g_MaxAccepts;
static uint g_MaxRejects;

// Candidate from the snapshot (centroids from earlier batches), in search order.
struct SnapCand
	{
	uint WordCount;
	uint TargetIndex;
	uint HitIndex;		// in SnapHit::HitADs, UINT_MAX if rejected
	};

// Snapshot search result for one query. Cands stops once it holds
// g_MaxAccepts accepts or g_MaxRejects rejects, which is all RepairQuery can
// need.
struct SnapHit
	{
	bool Short;
	vector<SnapCand> Cands;
	vector<AlnData> HitADs;
	};

static void LengthBand(uint QL, double MinFractId, uint &MinTL, uint &MaxTL)
	{
	uint MaxDeltaL = uint(QL*(1 - MinFractId));
	if (MaxDeltaL < 8)
		MaxDeltaL = 8;
	MinTL = QL - MaxDeltaL;
	MaxTL = QL + MaxDeltaL;
	}

static void SearchSnapshot(const SeqDB &DB, const string &QueryLabel,
  const string &QuerySeq, double MinFractId, SnapHit &R)
	{
	R.Short = false;
	R.Cands.clear();
	R.HitADs.clear();

	const uint QL = SIZE(QuerySeq);
	if (QL < MINL)
		{
		R.Short = true;
		return;
		}

	uint MinTL = 0;
	uint MaxTL = 0;
	LengthBand(QL, MinFractId, MinTL, MaxTL);

// Word counts from the index; same values as ScoreQueryRange over DB.
	static thread_local vector<uint32> Targets;
	static thread_local vector<uint32> PlusCounts;
	static thread_local vector<uint32> MinusCounts;
	vector<unsigned> PlusWords;
	vector<unsigned> MinusWords;
	GetUniqueWords(QuerySeq, PlusWords);
	if (!opt_plusonly)
		{
		string QueryRC = QuerySeq;
		RevCompInPlace(QueryRC);
		GetUniqueWords(QueryRC, MinusWords);
		}
	asserta(g_Index.GetSeqCount() == DB.GetSeqCount());
	g_Index.Search(PlusWords, MinusWords, MinTL, MaxTL, Targets, PlusCounts,
	  MinusCounts);

// Candidates in search order: word count desc, then index asc.
// Heap, not sort: chance matches make most centroids candidates, and few of
// them are tried.
	struct Cand
		{
		uint Count;
		uint Index;
		bool Plus;

	// "Less" = tried later, for std heap functions.
		bool operator<(const Cand &rhs) const
			{
			return Count != rhs.Count ? Count < rhs.Count : Index > rhs.Index;
			}
		};
	static thread_local vector<Cand> Cands;
	Cands.clear();
	const uint NT = SIZE(Targets);
	for (uint i = 0; i < NT; ++i)
		{
		const bool Plus = !(MinusCounts[i] > PlusCounts[i]);
		const uint c = (Plus ? PlusCounts[i] : MinusCounts[i]);
		Cands.push_back(Cand{c, Targets[i], Plus});
		}
	make_heap(Cands.begin(), Cands.end());

	uint Rejects = 0;
	while (!Cands.empty() && SIZE(R.HitADs) < g_MaxAccepts &&
	  Rejects < g_MaxRejects)
		{
		pop_heap(Cands.begin(), Cands.end());
		const Cand Top = Cands.back();
		Cands.pop_back();

		SnapCand C;
		C.WordCount = Top.Count;
		C.TargetIndex = Top.Index;
		C.HitIndex = UINT_MAX;

		if (Top.Count >= GetMinSharedWords(QL, DB.GetSeq(Top.Index),
		  DB.GetSeqLength(Top.Index), MinFractId))
			{
			string TargetLabel;
			string TargetSeq;
			DB.GetStrs(Top.Index, TargetLabel, TargetSeq);

			AlnData AD;
			if (AlignPairStrandId(QueryLabel, QuerySeq, TargetLabel, TargetSeq,
			  Top.Plus, MinFractId, AD))
				{
				C.HitIndex = SIZE(R.HitADs);
				R.HitADs.push_back(AD);
				}
			}
		if (C.HitIndex == UINT_MAX)
			++Rejects;
		R.Cands.push_back(C);
		}
	}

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
	return AlignPairStrandId(QueryLabel, QuerySeq, TargetLabel, TargetSeq,
	  Plus, MinFractId, AD);
	}

/***
Decide the query against all centroids, as if searched serially: snapshot and
batch-new candidates are merged by descending word count (ties by global
index, and every snapshot centroid precedes every new one), with one
g_MaxAccepts and one g_MaxRejects budget. The result therefore does not
depend on batch boundaries, so batch size and thread count only affect speed.

The query is assigned to the accepted centroid with highest identity (ties:
first in search order). Returns false if there were no accepts.

The new candidates that may need aligning are found first, without knowing
which will be accepted, and aligned in parallel. The merged walk is then
replayed with the real outcomes, stopping at the same place or earlier.
***/
static bool RepairQuery(const string &QueryLabel, const string &QuerySeq,
  const SeqDB &NewDB, const vector<uint> &NewToGlobal, double MinFractId,
  const SnapHit &Snap, uint &HitGlobal, AlnData &HitAD)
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

// Merged walk. New candidates which are not rejected by word count have
// unknown outcome until aligned.
	struct Step
		{
		uint Old;		// in Snap.Cands, or UINT_MAX if new
		uint New;		// in CandTarget, or UINT_MAX if old or rejected
		};
	const vector<SnapCand> &SC = Snap.Cands;
	const uint NSC = SIZE(SC);
	vector<Step> Steps;
	vector<uint> CandTarget;
	uint io = 0;
	uint in = 0;
	uint Accepts = 0;		// known accepts
	uint Rejects = 0;		// known rejects
	for (;;)
		{
	// Having taken n steps, the real walk is still going only if it has
	// at most MaxAccepts-1 accepts and MaxRejects-1 rejects.
		if (Accepts >= g_MaxAccepts || Rejects >= g_MaxRejects ||
		  uint64(SIZE(Steps)) + 2 > uint64(g_MaxAccepts) + uint64(g_MaxRejects))
			break;

		const bool HaveOld = (io < NSC);
		const bool HaveNew = (in < N && WordCounts[Order[in]] > 0);
		if (!HaveOld && !HaveNew)
			break;
		const bool TakeOld = HaveOld &&
		  (!HaveNew || SC[io].WordCount >= WordCounts[Order[in]]);

		Step S;
		S.Old = UINT_MAX;
		S.New = UINT_MAX;
		if (TakeOld)
			{
			if (SC[io].HitIndex == UINT_MAX)
				++Rejects;
			else
				++Accepts;
			S.Old = io++;
			}
		else
			{
			const uint Target = Order[in++];
			if (WordCounts[Target] < GetMinSharedWords(QL, NewDB.GetSeq(Target),
			  NewDB.GetSeqLength(Target), MinFractId))
				++Rejects;
			else
				{
				S.New = SIZE(CandTarget);
				CandTarget.push_back(Target);
				}
			}
		Steps.push_back(S);
		}

	const unsigned NC = SIZE(CandTarget);
	vector<char> CandPass(NC, 0);
	vector<AlnData> CandAD(NC);
#pragma omp parallel for schedule(dynamic) if (NC >= 2)
	for (int i = 0; i < (int) NC; ++i)
		{
		if (AlignNewTarget(QueryLabel, QuerySeq, NewDB, CandTarget[i],
		  PlusStrand[CandTarget[i]] != 0, MinFractId, CandAD[i]))
			CandPass[i] = 1;
		}

	const AlnData *BestAD = 0;
	Accepts = 0;
	Rejects = 0;
	for (uint s = 0; s < SIZE(Steps); ++s)
		{
		if (Accepts >= g_MaxAccepts || Rejects >= g_MaxRejects)
			break;

		const Step &S = Steps[s];
		const AlnData *AD = 0;
		uint Global = UINT_MAX;
		if (S.Old != UINT_MAX)
			{
			const SnapCand &C = SC[S.Old];
			Global = C.TargetIndex;
			if (C.HitIndex != UINT_MAX)
				AD = &Snap.HitADs[C.HitIndex];
			}
		else if (S.New != UINT_MAX && CandPass[S.New])
			{
			Global = NewToGlobal[CandTarget[S.New]];
			AD = &CandAD[S.New];
			}

		if (AD == 0)
			{
			++Rejects;
			continue;
			}
		++Accepts;
		if (BestAD == 0 || AD->m_FractId > BestAD->m_FractId)
			{
			BestAD = AD;
			HitGlobal = Global;
			}
		}
	if (BestAD == 0)
		return false;
	HitAD = *BestAD;
	return true;
	}

/***
-rotated: one record per clustered input sequence, in processing order
(decreasing length, ties in file order).
Centroid: as stored, label + " centroid<N>;" (N = 1-based cluster number).
Member: rotated (reverse-complemented first if on the minus strand) to start
where it aligns to the centroid's start, label +
" member<N>;rotated=<P>;strand=<+|->;pctid=<X>;", P = 0-based position in
the input sequence of the first letter written, X = percent identity to the
centroid (as in -tsvout).
***/
static void WriteRotatedCentroid(const string &Label, const string &Seq,
  uint ClusterIndex)
	{
	if (g_fRot == 0)
		return;
	string L = Label;
	Psa(L, " centroid%u;", ClusterIndex + 1);
	SeqToFasta(g_fRot, L, Seq);
	}

static void WriteRotatedMember(const string &Label, const string &InputSeq,
  const AlnData &AD, uint ClusterIndex)
	{
	if (g_fRot == 0)
		return;
	const string &Q = AD.m_SeqQ;		// already revcomp'd if minus
	const uint QL = SIZE(Q);
	asserta(QL == SIZE(InputSeq) && QL > 0);
	const uint S = AD.m_StartPosQ%QL;
	const string Rot = Q.substr(S) + Q.substr(0, S);
	const uint Pos = (AD.m_Plus ? S : QL - 1 - S);
	string L = Label;
	Psa(L, " member%u;rotated=%u;strand=%c;pctid=%.1f;", ClusterIndex + 1,
	  Pos, pom(AD.m_Plus), 100.0*AD.m_FractId);
	SeqToFasta(g_fRot, L, Rot);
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

// IntToStr returns a shared buffer, so copy each value before the next call.
static void ClusterProgress(uint i, uint N, uint ClusterCount, uint HitCount,
  uint LargestCluster, uint LastLength)
	{
	const string C = IntToStr(ClusterCount);
	const string H = IntToStr(HitCount);
	const string Lg = IntToStr(LargestCluster);
	const double Mean = (ClusterCount == 0 ? 0.0 :
	  double(ClusterCount + HitCount)/ClusterCount);
	ProgressStep(i, N, "%s clusters, %s hits, largest %s, mean %.1f, len %u",
	  C.c_str(), H.c_str(), Lg.c_str(), Mean, LastLength);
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
	g_fRot = CreateStdioFile(opt(rotated));

	if (optset_overhangs)
		{
		g_fOv = CreateStdioFile(opt(overhangs));
		setbuf(g_fOv, 0);
		}
	const uint MaxOv = (optset_maxoverhangs ? opt(maxoverhangs) : 50);

	g_RefDB = &g_DB;

	g_MaxAccepts = opt(maxaccepts);
	g_MaxRejects = opt(maxrejects);
	if (g_MaxAccepts == 0)
		g_MaxAccepts = UINT_MAX;
	if (g_MaxRejects == 0)
		g_MaxRejects = UINT_MAX;
// Mark -fulldp used. Workers read opt_fulldp and must not call opt().
	opt(fulldp);
	SetTrustNarrowMinL(opt(trust_narrow_minl));
	SetHspFilter(opt(hsp_minscore), opt(hsp_minfrac));

	SetSubstMx(Input);
	const unsigned ThreadCount = GetRequestedThreadCount();
	omp_set_num_threads((int) ThreadCount);
	PrepareUSort(ThreadCount);
	{
	unsigned DictSize = 1;
	for (unsigned i = 0; i < opt_w; ++i)
		DictSize *= g_AlphaSize;
	g_Index.Init(DictSize);
	}

	const unsigned QuerySeqCount = Input.GetSeqCount();

// Greedy clustering wants the longest sequences first (they become the
// centroids), and the k-mer index needs non-increasing centroid lengths
// to restrict each search to the length band. Stable, so equal lengths keep
// file order and already-sorted input is processed unchanged. All outputs
// follow this order.
	ProgressLog("Sorting by decreasing length...");
	vector<uint> SortedOrder(QuerySeqCount);
	for (uint i = 0; i < QuerySeqCount; ++i)
		SortedOrder[i] = i;
	stable_sort(SortedOrder.begin(), SortedOrder.end(),
	  [&Input](uint a, uint b)
		{ return Input.GetSeqLength(a) > Input.GetSeqLength(b); });
	ProgressLog(" done.\n");
// Output does not depend on batch size (see RepairQuery). Small batches keep
// most work in the parallel snapshot search; the serial repair step only
// covers centroids created within the batch. 2x threads was fastest on
// ambivirus (476 seqs, 32 threads): 27s vs 55s for 32x.
	const unsigned BatchSize = 2*ThreadCount;

	uint ShortCount = 0;
	uint ClusterCount = 0;
	vector<uint> ClusterSizes;	// centroid + members, by cluster index
	uint LargestCluster = 0;
	uint LastLength = 0;		// of the last processed query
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
			Input.GetStrs(SortedOrder[QuerySeqIndex], QueryLabel, QuerySeq);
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
				ClusterProgress(QuerySeqIndex, QuerySeqCount+1, ClusterCount,
				  HitCount, LargestCluster, LastLength);
			LastLength = Input.GetSeqLength(SortedOrder[QuerySeqIndex]);

			const SnapHit &Snap = Results[k];
			if (Snap.Short)
				{
				++ShortCount;
				continue;
				}

			string QueryLabel;
			string QuerySeq;
			Input.GetStrs(SortedOrder[QuerySeqIndex], QueryLabel, QuerySeq);

			uint HitGlobal = UINT_MAX;
			AlnData AD;
			if (RepairQuery(QueryLabel, QuerySeq, NewDB, NewToGlobal, MinFractId,
			  Snap, HitGlobal, AD))
				{
				const uint TargetSeqIndex = HitGlobal;
				++HitCount;
				OnHit(AD, TargetSeqIndex);
				WriteRotatedMember(QueryLabel, QuerySeq, AD, TargetSeqIndex);
				asserta(TargetSeqIndex < SIZE(ClusterSizes));
				if (++ClusterSizes[TargetSeqIndex] > LargestCluster)
					LargestCluster = ClusterSizes[TargetSeqIndex];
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
				WriteRotatedCentroid(QueryLabel, QuerySeq, ClusterCount);
				const uint GIndex = g_DB.AddSeq(QueryLabel.c_str(),
				  (const byte *) QuerySeq.c_str(), SIZE(QuerySeq));
				g_Index.AddSeq(GIndex, (const byte *) QuerySeq.c_str(),
				  SIZE(QuerySeq));
				NewDB.AddSeq(QueryLabel.c_str(),
				  (const byte *) QuerySeq.c_str(), SIZE(QuerySeq));
				NewToGlobal.push_back(GIndex);
				SeqToFasta(g_fFa, QueryLabel, QuerySeq.c_str());
				++ClusterCount;
				ClusterSizes.push_back(1);
				if (LargestCluster == 0)
					LargestCluster = 1;
				}
			}
		BatchStart = BatchEnd;
		}

	if (optset_overhangs)
		ProgressStep(QuerySeqCount, QuerySeqCount+1, "Clustering, %u overhangs", OverhangCount);
	else
		ClusterProgress(QuerySeqCount, QuerySeqCount+1, ClusterCount,
		  HitCount, LargestCluster, LastLength);

	if (ShortCount > 0)
		Warning("%u short sequences < %unt discarded", ShortCount, MINL);

	ProgressLog("Index: %u centroids, %.0f M postings, %.2f GB\n",
	  g_Index.GetSeqCount(), g_Index.GetPostingCount()/1e6,
	  g_Index.GetMemBytes()/1e9);

	uint64 Banded, Full, SeedRejected, TrustedNarrow, HspRejected;
	GetBandStats(Banded, Full, SeedRejected, TrustedNarrow, HspRejected);
	ProgressLog("Alignments: %llu banded (%llu narrow-band rejects trusted), %llu full DP, %llu rejected by k-mer seed, %llu by HSP filter\n",
	  (unsigned long long) Banded, (unsigned long long) TrustedNarrow,
	  (unsigned long long) Full, (unsigned long long) SeedRejected,
	  (unsigned long long) HspRejected);

	CloseStdioFile(g_fTsv);
	CloseStdioFile(g_fFa);
	CloseStdioFile(g_fAln);
	CloseStdioFile(g_fRot);
	}
