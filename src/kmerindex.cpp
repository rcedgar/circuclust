#include "myutils.h"
#include "kmerindex.h"
#include <algorithm>

extern unsigned opt_w;
unsigned GetWord(const byte *Seq);

void GetUniqueWords(const string &Seq, vector<unsigned> &Words)
	{
	Words.clear();
	const uint L = SIZE(Seq);
	const uint k = opt_w;
	if (L < k)
		return;
	const byte *s = (const byte *) Seq.c_str();
	for (uint i = 0; i + k <= L; ++i)
		{
		unsigned Word = GetWord(s + i);
		if (Word != UINT_MAX)
			Words.push_back(Word);
		}
	sort(Words.begin(), Words.end());
	Words.erase(unique(Words.begin(), Words.end()), Words.end());
	}

KmerIndex::KmerIndex()
	{
	m_DictSize = 0;
	m_BlockCount = 0;
	m_LengthsSorted = true;
	m_PostingCount = 0;
	}

KmerIndex::~KmerIndex()
	{
	for (uint32 i = 0; i < SIZE(m_Chunks); ++i)
		myfree(m_Chunks[i]);
	}

void KmerIndex::Init(unsigned DictSize)
	{
	asserta(m_Words.empty());
	m_DictSize = DictSize;
	m_Words.resize(DictSize);
	}

uint32 KmerIndex::NewBlock()
	{
	if (m_BlockCount%CHUNK_BLOCKS == 0)
		m_Chunks.push_back(myalloc(uint32, size_t(CHUNK_BLOCKS)*BLOCK));
	return m_BlockCount++;
	}

void KmerIndex::AddSeq(uint32 SeqIndex, const byte *Seq, unsigned L)
	{
	asserta(SeqIndex == SIZE(m_Lengths));
// Counts are uint16 in Search.
	if (L > 65535)
		Die("KmerIndex: sequence too long (%u)", L);
	if (!m_Lengths.empty() && L > m_Lengths.back())
		m_LengthsSorted = false;
	m_Lengths.push_back(L);

	const unsigned k = opt_w;
	if (L < k)
		return;
	for (unsigned i = 0; i + k <= L; ++i)
		{
		unsigned Word = GetWord(Seq + i);
		if (Word == UINT_MAX)
			continue;
		WordList &WL = m_Words[Word];
		if (WL.Count%BLOCK == 0)
			WL.Blocks.push_back(NewBlock());
		GetBlock(WL.Blocks.back())[WL.Count%BLOCK] = SeqIndex;
		++WL.Count;
		++m_PostingCount;
		}
	}

uint64 KmerIndex::GetMemBytes() const
	{
	uint64 Bytes = uint64(SIZE(m_Chunks))*CHUNK_BLOCKS*BLOCK*sizeof(uint32);
	for (unsigned w = 0; w < m_DictSize; ++w)
		Bytes += m_Words[w].Blocks.capacity()*sizeof(uint32);
	Bytes += m_Lengths.capacity()*sizeof(uint32);
	return Bytes;
	}

// Centroid index range [Lo, Hi) that can hold lengths in [MinTL, MaxTL].
// Exact when lengths are non-increasing, else the whole range.
void KmerIndex::GetIdRange(unsigned MinTL, unsigned MaxTL,
  uint32 &Lo, uint32 &Hi) const
	{
	const uint32 N = SIZE(m_Lengths);
	if (!m_LengthsSorted)
		{
		Lo = 0;
		Hi = N;
		return;
		}
// First index with length <= MaxTL, first index with length < MinTL.
	Lo = uint32(std::partition_point(m_Lengths.begin(), m_Lengths.end(),
	  [MaxTL](uint32 x) { return x > MaxTL; }) - m_Lengths.begin());
	Hi = uint32(std::partition_point(m_Lengths.begin(), m_Lengths.end(),
	  [MinTL](uint32 x) { return x >= MinTL; }) - m_Lengths.begin());
	if (Hi < Lo)
		Hi = Lo;
	}

void KmerIndex::Search(const vector<unsigned> &PlusWords,
  const vector<unsigned> &MinusWords, unsigned MinTL, unsigned MaxTL,
  vector<uint32> &Targets, vector<uint16> &PlusCounts,
  vector<uint16> &MinusCounts) const
	{
	struct Cell { uint16 Plus; uint16 Minus; };
	static thread_local vector<Cell> Cells;

	Targets.clear();
	PlusCounts.clear();
	MinusCounts.clear();

	const uint32 N = SIZE(m_Lengths);
	if (Cells.size() < N)
		Cells.resize(N + N/4 + 1024, Cell{0, 0});

	uint32 Lo, Hi;
	GetIdRange(MinTL, MaxTL, Lo, Hi);
	if (Lo >= Hi)
		return;
	const bool CheckLength = !m_LengthsSorted;

	for (int Strand = 0; Strand < 2; ++Strand)
		{
		const vector<unsigned> &Words = (Strand == 0 ? PlusWords : MinusWords);
		for (unsigned wi = 0; wi < SIZE(Words); ++wi)
			{
			const WordList &WL = m_Words[Words[wi]];
			const uint32 NB = SIZE(WL.Blocks);
			if (NB == 0)
				continue;

		// Last block whose first entry is <= Lo.
			uint32 b0 = 0;
			{
			uint32 l = 0;
			uint32 r = NB;
			while (r - l > 1)
				{
				uint32 m = (l + r)/2;
				if (GetBlock(WL.Blocks[m])[0] <= Lo)
					l = m;
				else
					r = m;
				}
			b0 = l;
			}

			for (uint32 b = b0; b < NB; ++b)
				{
				const uint32 *Block = GetBlock(WL.Blocks[b]);
				const uint32 n = (b + 1 < NB ? BLOCK : WL.Count - b*BLOCK);
				if (Block[0] >= Hi)
					break;
				for (uint32 e = 0; e < n; ++e)
					{
					const uint32 t = Block[e];
					if (t < Lo)
						continue;
					if (t >= Hi)
						break;
					if (CheckLength)
						{
						const uint32 L = m_Lengths[t];
						if (L < MinTL || L > MaxTL)
							continue;
						}
					Cell &C = Cells[t];
					if (C.Plus == 0 && C.Minus == 0)
						Targets.push_back(t);
					if (Strand == 0)
						++C.Plus;
					else
						++C.Minus;
					}
				}
			}
		}

	const uint32 NT = SIZE(Targets);
	PlusCounts.resize(NT);
	MinusCounts.resize(NT);
	for (uint32 i = 0; i < NT; ++i)
		{
		Cell &C = Cells[Targets[i]];
		PlusCounts[i] = C.Plus;
		MinusCounts[i] = C.Minus;
		C.Plus = 0;
		C.Minus = 0;
		}
	}
