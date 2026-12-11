#include "myutils.h"
#include "seqdb.h"
#include "xdpmem.h"
#include "objmgr.h"
#include "seq.h"
#include "alndata.h"
#include "bandalign.h"
#include "kmerindex.h"
#include <algorithm>
#include <math.h>

void AlignPair(const string &LabelQ, const string &SeqQ,
  const string &LabelT, const string &SeqT, AlnData &AD);
void AlignPairStrand(const string &LabelQ, const string &SeqQ,
  const string &LabelT, const string &SeqT, bool Plus, AlnData &AD);
bool AlignPairStrandId(const string &LabelQ, const string &SeqQ,
  const string &LabelT, const string &SeqT, bool Plus, double MinFractId,
  AlnData &AD);
void SetSubstMx(const SeqDB &DB);
void PrepareUSort(unsigned ThreadCount);
void RevCompInPlace(string &Seq);
void GetBandStats(uint64 &Banded, uint64 &Full, uint64 &SeedRejected,
  uint64 &TrustedNarrow, uint64 &HspRejected);
void SetHspFilter(uint MinHsp, double MinHspFrac);
void SetTrustNarrowMinL(uint MinL);

extern unsigned opt_w;
extern uint g_AlphaSize;

static FILE *g_fTsv;
static FILE *g_fFa;
static FILE *g_fAln;

// -align is a deprecated alias for -search. The only difference is -tsvout,
// where -align keeps its original format (see WriteHit).
static bool g_AlignTsv;

// Work items per thread in each parallel chunk. Results are written in input
// order after each chunk, so output does not depend on the thread count.
static const uint CHUNK_PER_THREAD = 16;

// -noself: skip pairs with identical labels, before alignment.
// Workers read opt_noself, Search marks it used.
static bool IsSkippedSelf(const SeqDB &Query, uint QueryIndex,
  const SeqDB &DB, uint TargetIndex)
	{
	return opt_noself &&
	  strcmp(Query.GetLabel(QueryIndex), DB.GetLabel(TargetIndex)) == 0;
	}

/***
-tsvout fields:
  -search: H, query, target, %id, start, strand
           N, query, ., ., ., .		(query has no hits)
  -align:  query, target, start, strand, %id
start is the 0-based position in the query (reverse-complemented if strand
is -) which aligns to the start of the target.
***/
static void WriteHit(const AlnData &AD)
	{
	if (g_AlignTsv)
		AD.WriteTsv(g_fTsv);
	else if (g_fTsv != 0)
		fprintf(g_fTsv, "H\t%s\t%s\t%.1f\t%u\t%c\n", AD.m_LabelQ.c_str(),
		  AD.m_LabelT.c_str(), 100.0*AD.m_FractId, AD.m_StartPosQ,
		  pom(AD.m_Plus));
	AD.WriteFasta(g_fFa);
	AD.WriteAln(g_fAln);
	}

static void WriteNoHit(const char *QueryLabel)
	{
	if (g_fTsv != 0 && !g_AlignTsv)
		fprintf(g_fTsv, "N\t%s\t.\t.\t.\t.\n", QueryLabel);
	}

// Exhaustive: full DP of every query-target pair on both strands.
static void SearchAll(const SeqDB &Query, const SeqDB &DB, uint ThreadCount)
	{
	const uint64 DBSeqCount = DB.GetSeqCount();
	const uint64 PairCount = uint64(Query.GetSeqCount())*DBSeqCount;
	const uint64 ChunkSize = uint64(CHUNK_PER_THREAD)*ThreadCount;
	const uint ChunkCount = uint((PairCount + ChunkSize - 1)/ChunkSize);

	bool HitFound = false;		// for the current query
	for (uint Chunk = 0; Chunk < ChunkCount; ++Chunk)
		{
		ProgressStep(Chunk, ChunkCount, "Aligning");
		const uint64 Start = Chunk*ChunkSize;
		const int n = int(min(ChunkSize, PairCount - Start));

		vector<AlnData> ADs(n);
		vector<char> Skip(n, 0);
#pragma omp parallel for schedule(dynamic)
		for (int k = 0; k < n; ++k)
			{
			const uint64 Pair = Start + uint64(k);
			const uint QueryIndex = uint(Pair/DBSeqCount);
			const uint TargetIndex = uint(Pair%DBSeqCount);
			if (IsSkippedSelf(Query, QueryIndex, DB, TargetIndex))
				{
				Skip[k] = 1;
				continue;
				}
			string LabelQ, SeqQ;
			string LabelT, SeqT;
			Query.GetStrs(QueryIndex, LabelQ, SeqQ);
			DB.GetStrs(TargetIndex, LabelT, SeqT);
			AlignPair(LabelQ, SeqQ, LabelT, SeqT, ADs[k]);
			}

		for (int k = 0; k < n; ++k)
			{
			const uint64 Pair = Start + uint64(k);
			if (Pair%DBSeqCount == 0)
				HitFound = false;
			if (!Skip[k])
				{
				HitFound = true;
				WriteHit(ADs[k]);
				}
			if (Pair%DBSeqCount == DBSeqCount - 1 && !HitFound)
				WriteNoHit(Query.GetLabel(uint(Pair/DBSeqCount)));
			}
		}
	}

/***
Index search, used if -id, -maxaccepts or -maxrejects is given.

Targets are tried in U-sort order (decreasing number of shared words, ties
in db order), on the strand with more shared words, until MaxAccepts
accepts or MaxRejects rejects (0 = no limit). An accept is an alignment
with identity >= MinFractId, so without -id every alignment is an accept.

Targets skipped by -noself count as neither accepts nor rejects.
***/
struct SearchParams
	{
	double MinFractId;
	uint MaxAccepts;
	uint MaxRejects;
	};

struct SearchCand
	{
	uint WordCount;
	uint TargetIndex;	// in DB
	bool Plus;

// "Less" = tried later, for std heap functions.
	bool operator<(const SearchCand &rhs) const
		{
		if (WordCount != rhs.WordCount)
			return WordCount < rhs.WordCount;
		return TargetIndex > rhs.TargetIndex;
		}
	};

static bool CmpFractIdDesc(const AlnData &a, const AlnData &b)
	{
	return a.m_FractId > b.m_FractId;
	}

/***
Target lengths that can reach MinFractId. FractId = Ids/Cols with Cols >= QL
and Ids <= TL gives TL >= id*QL; Cols >= TL and Ids <= QL gives TL <= QL/id.
This is wider than the -cluster limit, where targets are never shorter than
the query.
***/
static void GetLengthBand(uint QL, double MinFractId, uint &MinTL, uint &MaxTL)
	{
	MinTL = 0;
	MaxTL = UINT_MAX;
	if (MinFractId <= 0)
		return;

	const uint MARGIN = 8;
	const uint Lo = uint(floor(QL*MinFractId));
	MinTL = (Lo > MARGIN ? Lo - MARGIN : 0);
	const double Hi = ceil(QL/MinFractId) + MARGIN;
	if (Hi < double(UINT_MAX))
		MaxTL = uint(Hi);
	}

// Index target i is DB sequence IndexToDB[i].
static void SearchQuery(const SeqDB &Query, uint QueryIndex,
  const SeqDB &DB, const KmerIndex &Index, const vector<uint> &IndexToDB,
  const SearchParams &Params, vector<AlnData> &Hits)
	{
	Hits.clear();

	string LabelQ, SeqQ;
	Query.GetStrs(QueryIndex, LabelQ, SeqQ);
	const uint QL = SIZE(SeqQ);
	const double MinFractId = Params.MinFractId;
	uint MinTL, MaxTL;
	GetLengthBand(QL, MinFractId, MinTL, MaxTL);

	static thread_local vector<uint32> Targets;
	static thread_local vector<uint32> PlusCounts;
	static thread_local vector<uint32> MinusCounts;
	static thread_local vector<SearchCand> Cands;
	vector<unsigned> PlusWords;
	vector<unsigned> MinusWords;
	GetUniqueWords(SeqQ, PlusWords);
	if (!opt_plusonly)
		{
		string SeqQRC = SeqQ;
		RevCompInPlace(SeqQRC);
		GetUniqueWords(SeqQRC, MinusWords);
		}
	Index.Search(PlusWords, MinusWords, MinTL, MaxTL, Targets, PlusCounts,
	  MinusCounts);

	Cands.clear();
	for (uint i = 0; i < SIZE(Targets); ++i)
		{
		SearchCand C;
		C.Plus = (PlusCounts[i] >= MinusCounts[i]);
		C.WordCount = (C.Plus ? PlusCounts[i] : MinusCounts[i]);
		C.TargetIndex = IndexToDB[Targets[i]];
		Cands.push_back(C);
		}

// Heap, not sort: chance matches make most of the db a candidate, and few
// of them are tried.
	make_heap(Cands.begin(), Cands.end());
	uint Rejects = 0;
	while (!Cands.empty())
		{
		pop_heap(Cands.begin(), Cands.end());
		const SearchCand C = Cands.back();
		Cands.pop_back();
		if (IsSkippedSelf(Query, QueryIndex, DB, C.TargetIndex))
			continue;

		bool Accept = false;
		AlnData AD;
		if (MinFractId <= 0)
			{
			string LabelT, SeqT;
			DB.GetStrs(C.TargetIndex, LabelT, SeqT);
			AlignPairStrand(LabelQ, SeqQ, LabelT, SeqT, C.Plus, AD);
			Accept = true;
			}
		else if (C.WordCount >= GetMinSharedWords(QL, DB.GetSeq(C.TargetIndex),
		  DB.GetSeqLength(C.TargetIndex), MinFractId))
			{
			string LabelT, SeqT;
			DB.GetStrs(C.TargetIndex, LabelT, SeqT);
			Accept = AlignPairStrandId(LabelQ, SeqQ, LabelT, SeqT, C.Plus,
			  MinFractId, AD);
			}

		if (Accept)
			{
			Hits.push_back(AD);
			if (Params.MaxAccepts > 0 && SIZE(Hits) >= Params.MaxAccepts)
				break;
			}
		else
			{
			++Rejects;
			if (Params.MaxRejects > 0 && Rejects >= Params.MaxRejects)
				break;
			}
		}

	stable_sort(Hits.begin(), Hits.end(), CmpFractIdDesc);
	}

static void SearchIndex(const SeqDB &Query, const SeqDB &DB, uint ThreadCount)
	{
// Read all options here, workers must not call opt().
	SearchParams Params;
	Params.MinFractId = opt(id);
	Params.MaxAccepts = opt(maxaccepts);
	Params.MaxRejects = opt(maxrejects);
	if (Params.MinFractId < 0 || Params.MinFractId > 1)
		Die("-id must be in range 0.0 to 1.0");
	SetTrustNarrowMinL(opt(trust_narrow_minl));
	SetHspFilter(opt(hsp_minscore), opt(hsp_minfrac));

// Decreasing length, so the index can restrict a search to the length band.
	const uint DBSeqCount = DB.GetSeqCount();
	vector<uint> IndexToDB(DBSeqCount);
	for (uint i = 0; i < DBSeqCount; ++i)
		IndexToDB[i] = i;
	stable_sort(IndexToDB.begin(), IndexToDB.end(), [&DB](uint a, uint b)
		{ return DB.GetSeqLength(a) > DB.GetSeqLength(b); });

	unsigned DictSize = 1;
	for (unsigned i = 0; i < opt_w; ++i)
		DictSize *= g_AlphaSize;
	KmerIndex Index;
	Index.Init(DictSize);
	for (uint i = 0; i < DBSeqCount; ++i)
		{
		ProgressStep(i, DBSeqCount, "Indexing db");
		const uint DBIndex = IndexToDB[i];
		Index.AddSeq(i, DB.GetSeq(DBIndex), DB.GetSeqLength(DBIndex));
		}

	const uint QuerySeqCount = Query.GetSeqCount();
	const uint ChunkSize = CHUNK_PER_THREAD*ThreadCount;
	uint QueryHitCount = 0;
	uint64 HitCount = 0;
	for (uint Start = 0; Start < QuerySeqCount; )
		{
		ProgressStep(Start, QuerySeqCount + 1, "Searching, %u queries with hits (%.1f%%)",
		  QueryHitCount, GetPct(QueryHitCount, Start));
		const int n = int(min(ChunkSize, QuerySeqCount - Start));

		vector<vector<AlnData> > Hits(n);
#pragma omp parallel for schedule(dynamic)
		for (int k = 0; k < n; ++k)
			SearchQuery(Query, Start + uint(k), DB, Index, IndexToDB, Params,
			  Hits[k]);

		for (int k = 0; k < n; ++k)
			{
			if (!Hits[k].empty())
				++QueryHitCount;
			else
				WriteNoHit(Query.GetLabel(Start + uint(k)));
			HitCount += SIZE(Hits[k]);
			for (uint h = 0; h < SIZE(Hits[k]); ++h)
				WriteHit(Hits[k][h]);
			}
		Start += uint(n);
		}
	ProgressStep(QuerySeqCount, QuerySeqCount + 1, "Searching, %u queries with hits (%.1f%%)",
	  QueryHitCount, GetPct(QueryHitCount, QuerySeqCount));
	ProgressLog("%u queries, %u with hits, %llu hits\n", QuerySeqCount,
	  QueryHitCount, (unsigned long long) HitCount);

	if (Params.MinFractId > 0)
		{
		uint64 Banded, Full, SeedRejected, TrustedNarrow, HspRejected;
		GetBandStats(Banded, Full, SeedRejected, TrustedNarrow, HspRejected);
		ProgressLog("Alignments: %llu banded (%llu narrow-band rejects trusted), %llu full DP, %llu rejected by k-mer seed, %llu by HSP filter\n",
		  (unsigned long long) Banded, (unsigned long long) TrustedNarrow,
		  (unsigned long long) Full, (unsigned long long) SeedRejected,
		  (unsigned long long) HspRejected);
		}
	}

static void Search(const string &QueryFileName)
	{
	SeqDB Query;
	SeqDB DB;
	Query.FromFasta(QueryFileName);
	DB.FromFasta(opt(db));
	g_fTsv = CreateStdioFile(opt(tsvout));
	g_fFa = CreateStdioFile(opt(rotated));
	g_fAln = CreateStdioFile(opt(alnout));

	SetSubstMx(DB);
	const uint ThreadCount = GetRequestedThreadCount();
	omp_set_num_threads((int) ThreadCount);
// Sets the word dictionary size and marks -plusonly used.
	PrepareUSort(1);
	opt(noself);
	opt(fulldp);	// exhaustive alignment is always full DP

	if (optset_id || optset_maxaccepts || optset_maxrejects)
		SearchIndex(Query, DB, ThreadCount);
	else
		SearchAll(Query, DB, ThreadCount);

	CloseStdioFile(g_fTsv);
	CloseStdioFile(g_fAln);
	CloseStdioFile(g_fFa);
	}

void cmd_search()
	{
	Search(opt(search));
	}

void cmd_align()
	{
	Warning("-align is deprecated, use -search in future");
	g_AlignTsv = true;
	Search(opt(align));
	}
