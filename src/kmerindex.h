#pragma once

/***
Inverted word index over the -cluster centroids or the -search db (below,
"centroid" means either): word -> centroid indexes,
one entry per occurrence, so per-target counts equal ScoreQueryRange's
(number of target positions whose word is in the query's word set).

Postings are appended in centroid order and stored in fixed-size blocks
from a shared pool. Appends happen only on the main thread, between the
parallel searches.
***/

// Distinct words of Seq, sorted; words with non-alphabet letters are skipped.
void GetUniqueWords(const string &Seq, vector<unsigned> &Words);

class KmerIndex
	{
public:
	static const unsigned BLOCK = 256;			// entries per block
	static const unsigned CHUNK_BLOCKS = 4096;	// blocks per pool chunk

private:
	struct WordList
		{
		vector<uint32> Blocks;	// pool block indexes, in posting order
		uint32 Count;			// total entries
		WordList() : Count(0) {}
		};

	unsigned m_DictSize;
	vector<WordList> m_Words;
	vector<uint32 *> m_Chunks;
	uint32 m_BlockCount;
	vector<uint32> m_Lengths;	// centroid lengths
	bool m_LengthsSorted;		// non-increasing, so a length band is an id range
	uint64 m_PostingCount;

public:
	KmerIndex();
	~KmerIndex();

	void Init(unsigned DictSize);
	void AddSeq(uint32 SeqIndex, const byte *Seq, unsigned L);
	unsigned GetSeqCount() const { return SIZE(m_Lengths); }
	uint64 GetPostingCount() const { return m_PostingCount; }
	uint64 GetMemBytes() const;

// Word counts of all centroids with length in [MinTL, MaxTL] sharing at
// least one word with the query (plus) or its reverse complement (minus).
// Returns the targets and their counts in Targets, PlusCounts, MinusCounts,
// in no particular order.
	void Search(const vector<unsigned> &PlusWords,
	  const vector<unsigned> &MinusWords, unsigned MinTL, unsigned MaxTL,
	  vector<uint32> &Targets, vector<uint32> &PlusCounts,
	  vector<uint32> &MinusCounts) const;

private:
	uint32 *GetBlock(uint32 BlockIndex) const
		{
		return m_Chunks[BlockIndex/CHUNK_BLOCKS] +
		  size_t(BlockIndex%CHUNK_BLOCKS)*BLOCK;
		}
	uint32 NewBlock();
	void GetIdRange(unsigned MinTL, unsigned MaxTL, uint32 &Lo, uint32 &Hi) const;
	};
