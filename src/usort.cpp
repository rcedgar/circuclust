/* (C) Copyright 2016 Robert C. Edgar, all rights reserved. */

#include "myutils.h"
#include "seqdb.h"
#include "seq.h"
#include "alpha.h"
#include "sort.h"
#include "partition.h"
#include <algorithm>

extern unsigned opt_w;
extern bool g_IsNucleo;
extern const byte *g_CharToLetter;
extern uint g_AlphaSize;

const vector<float> *g_SortVecFloat;
static byte *g_QueryHasWord;
static unsigned g_DictSize;
unsigned g_QueryUniqueWordCount;
static PartMem *g_Mem;

unsigned GetWord(const byte *Seq)
	{
	unsigned Word = 0;
	const byte *Front = Seq;
	for (unsigned i = 0; i < opt_w; ++i)
		{
		unsigned Letter = g_CharToLetter[*Front++];
		if (Letter >= g_AlphaSize)
			return UINT_MAX;
		Word = (Word*g_AlphaSize) + Letter;
		assert(Word < g_DictSize);
		}
	return Word;
	}

static bool CmpDescVecFloat(unsigned i, unsigned j)
	{
	return (*g_SortVecFloat)[i] > (*g_SortVecFloat)[j];
	}

void GetQueryUniqueWords(const SeqData &Query, vector<unsigned> &Words)
	{
	Words.clear();

	if (g_QueryHasWord == 0)
		{
		g_DictSize = g_AlphaSize;
		for (unsigned i = 1; i < opt_w; ++i)
			g_DictSize *= g_AlphaSize;

		g_QueryHasWord = myalloc(byte, g_DictSize);
		}

	memset(g_QueryHasWord, 0, g_DictSize);

	if (SIZE(Query.Seq) <= opt_w)
		return;

	const unsigned L = SIZE(Query.Seq) - opt_w + 1;
	const byte *Seq = (const byte *) Query.Seq.c_str();
	for (unsigned i = 0; i < L; ++i)
		{
		unsigned Word = GetWord(Seq++);
		if (Word == UINT_MAX)
			continue;
		if (g_QueryHasWord[Word] == 0)
			++g_QueryUniqueWordCount;
		assert(Word < g_DictSize);
		g_QueryHasWord[Word] = 1;
		}

	for (unsigned i = 0; i < g_DictSize; ++i)
		{
		if (g_QueryHasWord[i])
			Words.push_back(i);
		}
	}

void SortDescending(const vector<float> &Values, vector<unsigned> &Order)
	{
	const unsigned N = SIZE(Values);
	Range(Order, N);
	g_SortVecFloat = &Values;
	sort(Order.begin(), Order.end(), CmpDescVecFloat);
	}

static void SetQuery(const string &Query)
	{
	if (g_QueryHasWord == 0)
		{
		g_DictSize = g_AlphaSize;
		for (unsigned i = 1; i < opt_w; ++i)
			g_DictSize *= g_AlphaSize;

		g_QueryHasWord = myalloc(byte, g_DictSize);
		}

	memset(g_QueryHasWord, 0, g_DictSize);

	if (SIZE(Query) <= opt_w)
		return;

	const unsigned L = SIZE(Query) - opt_w + 1;
	const byte *Seq = (const byte *) Query.c_str();
	for (unsigned i = 0; i < L; ++i)
		{
		unsigned Word = GetWord(Seq++);
		if (Word == UINT_MAX)
			continue;
		assert(Word < g_DictSize);
		if (g_QueryHasWord[Word] == 0)
			++g_QueryUniqueWordCount;
		assert(Word < g_DictSize);
		g_QueryHasWord[Word] = 1;
		}
	}

static unsigned GetUniqueWordsInCommon(const string &Target)
	{
	if (SIZE(Target) <= opt_w)
		return 0;

	unsigned Count = 0;
	const unsigned L = SIZE(Target) - opt_w + 1;
	const byte *Seq = (const byte *) Target.c_str();
	for (unsigned i = 0; i < L; ++i)
		{
		unsigned Word = GetWord(Seq++);
		if (Word == UINT_MAX)
			continue;
		assert(Word < g_DictSize);
		if (g_QueryHasWord[Word])
			++Count;
		}
	return Count;
	}

static byte **g_PlusBits;
static byte **g_MinusBits;
static unsigned g_BitsThreads;

struct CmpWordDesc
	{
	const vector<unsigned> *Counts;

// Ties by ascending index, so the order is fully determined (sort is unstable).
	bool operator()(unsigned a, unsigned b) const
		{
		const unsigned ca = (*Counts)[a];
		const unsigned cb = (*Counts)[b];
		if (ca != cb)
			return ca > cb;
		return a < b;
		}
	};

static unsigned WordDictSize()
	{
	unsigned D = g_AlphaSize;
	for (unsigned i = 1; i < opt_w; ++i)
		D *= g_AlphaSize;
	return D;
	}

void PrepareUSort(unsigned ThreadCount)
	{
// Mark -plusonly used. Workers read opt_plusonly and must not call opt().
	opt(plusonly);

	if (ThreadCount < 1)
		ThreadCount = 1;
	if (g_DictSize == 0)
		g_DictSize = WordDictSize();
	asserta(g_DictSize > 0);
	if (g_PlusBits != 0 && ThreadCount <= g_BitsThreads)
		return;

	byte **NewPlus = myalloc(byte *, ThreadCount);
	byte **NewMinus = myalloc(byte *, ThreadCount);
	unsigned i = 0;
	for (; i < g_BitsThreads; ++i)
		{
		NewPlus[i] = g_PlusBits[i];
		NewMinus[i] = g_MinusBits[i];
		}
	for (; i < ThreadCount; ++i)
		{
		NewPlus[i] = myalloc(byte, g_DictSize);
		NewMinus[i] = myalloc(byte, g_DictSize);
		}
	if (g_PlusBits != 0)
		{
		myfree(g_PlusBits);
		myfree(g_MinusBits);
		}
	g_PlusBits = NewPlus;
	g_MinusBits = NewMinus;
	g_BitsThreads = ThreadCount;
	}

static void FillWordBits(byte *Bits, const byte *Seq, unsigned L)
	{
	memset(Bits, 0, g_DictSize);
	if (L < opt_w)
		return;

	const unsigned N = L - opt_w + 1;
	for (unsigned i = 0; i < N; ++i)
		{
		unsigned Word = GetWord(Seq + i);
		if (Word == UINT_MAX)
			continue;
		Bits[Word] = 1;
		}
	}

static void CountStrandWords(const byte *Seq, unsigned L,
  const byte *PlusBits, const byte *MinusBits,
  unsigned &PlusCount, unsigned &MinusCount)
	{
	PlusCount = 0;
	MinusCount = 0;
	if (L < opt_w)
		return;

	const unsigned N = L - opt_w + 1;
	for (unsigned i = 0; i < N; ++i)
		{
		unsigned Word = GetWord(Seq + i);
		if (Word == UINT_MAX)
			continue;
		if (PlusBits[Word])
			++PlusCount;
		if (MinusBits != 0 && MinusBits[Word])
			++MinusCount;
		}
	}

void RevCompInPlace(string &Seq);

// Writes WordCounts[i] and PlusStrand[i] for i in [Begin, End).
// Each thread fills its own word bitmaps, so callers may split the range.
void ScoreQueryRange(const string &Query, uint MinTargetLength, uint MaxTargetLength,
  const SeqDB &DB, unsigned Begin, unsigned End,
  unsigned *WordCounts, char *PlusStrand)
	{
	if (Begin >= End)
		return;

	const unsigned ThreadIndex = (unsigned) omp_get_thread_num();
	asserta(g_PlusBits != 0 && ThreadIndex < g_BitsThreads);

	byte *PlusBits = g_PlusBits[ThreadIndex];
	byte *MinusBits = g_MinusBits[ThreadIndex];
	FillWordBits(PlusBits, (const byte *) Query.c_str(), SIZE(Query));

	const byte *MinusArg = 0;
	if (!opt_plusonly)
		{
		string QueryRC = Query;
		RevCompInPlace(QueryRC);
		FillWordBits(MinusBits, (const byte *) QueryRC.c_str(), SIZE(QueryRC));
		MinusArg = MinusBits;
		}

	for (unsigned SeqIndex = Begin; SeqIndex < End; ++SeqIndex)
		{
		PlusStrand[SeqIndex] = 1;
		WordCounts[SeqIndex] = 0;
		const unsigned L = DB.GetSeqLength(SeqIndex);
		if (L < MinTargetLength || L > MaxTargetLength)
			continue;

		unsigned PlusCount = 0;
		unsigned MinusCount = 0;
		CountStrandWords(DB.GetSeq(SeqIndex), L, PlusBits, MinusArg,
		  PlusCount, MinusCount);
		if (MinusCount > PlusCount)
			{
			WordCounts[SeqIndex] = MinusCount;
			PlusStrand[SeqIndex] = 0;
			}
		else
			WordCounts[SeqIndex] = PlusCount;
		}
	}

// PlusStrand[target] is 1 when the plus word count is >= the minus word count.
void USortS(const string &Query, uint MinTargetLength, uint MaxTargetLength,
  const SeqDB &DB, vector<unsigned> &WordCounts, vector<unsigned> &Order,
  vector<char> &PlusStrand)
	{
	WordCounts.clear();
	Order.clear();
	PlusStrand.clear();

	const unsigned SeqCount = DB.GetSeqCount();
	WordCounts.resize(SeqCount, 0);
	PlusStrand.resize(SeqCount, 1);
	Order.resize(SeqCount);
	if (SeqCount == 0)
		return;

	ScoreQueryRange(Query, MinTargetLength, MaxTargetLength, DB,
	  0, SeqCount, &WordCounts[0], &PlusStrand[0]);

	for (unsigned SeqIndex = 0; SeqIndex < SeqCount; ++SeqIndex)
		Order[SeqIndex] = SeqIndex;

	CmpWordDesc Cmp;
	Cmp.Counts = &WordCounts;
	sort(Order.begin(), Order.end(), Cmp);
	}

void USort(const string &Query, const SeqDB &DB, vector<unsigned> &WordCounts, 
  vector<unsigned> &Order)
	{
	WordCounts.clear();
	Order.clear();

	SetQuery(Query);

	const unsigned SeqCount = DB.GetSeqCount();
	float MaxU = 0;
	float NextU = 0;
	for (unsigned SeqIndex = 0; SeqIndex < SeqCount; ++SeqIndex)
		{
		string Target;
		DB.GetSeqStr(SeqIndex, Target);
		unsigned WordCount = GetUniqueWordsInCommon(Target);
		WordCounts.push_back(WordCount);
		}
//	SortDescending(WordCounts, Order);

	unsigned N = SIZE(WordCounts);
	unsigned *v = myalloc(unsigned, N);
	if (g_Mem == 0)
		g_Mem = new PartMem;
	unsigned m = PartOrderDesc(WordCounts.data(), SIZE(WordCounts), *g_Mem, v);
	for (unsigned i = 0; i < m; ++i)
		Order.push_back(v[i]);
	myfree(v);
	}

//unsigned GetUS(const string &Query, unsigned *ptrTargetIndexes, unsigned *ptrWordCounts)
//	{
//	extern SeqDB *g_RefDB;
//
//	vector<unsigned> WordCounts;
//	vector<unsigned> Order;
//
//	g_QueryUniqueWordCount = 0;
//	USortS(Query, *g_RefDB, WordCounts, Order);
//	unsigned n = SIZE(Order);
//	for (unsigned i = 0; i < n; ++i)
//		{
//		unsigned k = Order[i];
//		ptrTargetIndexes[i] = k;
//		unsigned WordCount = (unsigned) WordCounts[k];
//		ptrWordCounts[i] = WordCount;
//		}
//#if	0
//	{
//	extern SeqDB *g_RefDB;
//	Log("\n");
//	Log("Q>%s\n", Query->Label);
//	Log("%u hot\n", n);
//	for (unsigned k = 0; k < n; ++k)
//		{
//		unsigned TargetIndex = ptrTargetIndexes[k];
//		unsigned WordCount = ptrWordCounts[k];
//		const char *Label = g_RefDB->GetLabel(TargetIndex);
//		Log("%7u  %7u  %s\n", TargetIndex, WordCount, Label);
//		}
//	}
//#endif
//	return n;
//	}

unsigned GetU(const string &Query, unsigned *ptrTargetIndexes, unsigned *ptrWordCounts)
	{
	extern SeqDB *g_RefDB;

	vector<unsigned> WordCounts;
	vector<unsigned> Order;

	g_QueryUniqueWordCount = 0;
	USort(Query, *g_RefDB, WordCounts, Order);
	unsigned n = SIZE(Order);
	for (unsigned i = 0; i < n; ++i)
		{
		unsigned k = Order[i];
		ptrTargetIndexes[i] = k;
		unsigned WordCount = (unsigned) WordCounts[k];
		ptrWordCounts[i] = WordCount;
		}
#if	0
	{
	extern SeqDB *g_RefDB;
	Log("\n");
	Log("Q>%s\n", Query->Label);
	Log("%u hot\n", n);
	for (unsigned k = 0; k < n; ++k)
		{
		unsigned TargetIndex = ptrTargetIndexes[k];
		unsigned WordCount = ptrWordCounts[k];
		const char *Label = g_RefDB->GetLabel(TargetIndex);
		Log("%7u  %7u  %s\n", TargetIndex, WordCount, Label);
		}
	}
#endif
	return n;
	}

unsigned GetQueryUniqueWordCount(SeqData *Query)
	{
	unsigned L = SIZE(Query->Seq);
	if (L <= opt_w)
		return 1;
	return L - opt_w + 1;
	}

void ZeroDict()
	{
	memset(g_QueryHasWord, 0, g_DictSize);
	}

unsigned GetTopTargetIndex(const vector<unsigned> &Words, unsigned n)
	{
	extern SeqDB *g_RefDB;
//	memset(g_QueryHasWord, 0, g_DictSize);
	for (unsigned i = 0; i < n; ++i)
		g_QueryHasWord[Words[i]] = true;

	const unsigned SeqCount = g_RefDB->GetSeqCount();
	unsigned MaxU = 0;
	unsigned TopTargetIndex = UINT_MAX;
	for (unsigned SeqIndex = 0; SeqIndex < SeqCount; ++SeqIndex)
		{
		string Target;
		g_RefDB->GetSeqStr(SeqIndex, Target);
		unsigned U = GetUniqueWordsInCommon(Target);
		if (U > MaxU)
			{
			MaxU = U;
			TopTargetIndex = SeqIndex;
			}
		}
	for (unsigned i = 0; i < n; ++i)
		g_QueryHasWord[Words[i]] = false;
	return TopTargetIndex;
	}
