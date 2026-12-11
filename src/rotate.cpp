#include "myutils.h"
#include "seqdb.h"
#include "xdpmem.h"
#include "objmgr.h"
#include "seq.h"
#include "alndata.h"

void AlignPair(const string &LabelQ, const string &SeqQ,
  const string &LabelT, const string &SeqT, AlnData &AD);
void SetSubstMx(const SeqDB &DB);
void RotateLongorf(string &Seq);
void StrToFasta(FILE *f, const string &Label, const string &Seq);

// Rotate all sequences to match the first, reverse-complementing if needed.
// If -rotate_longorf, the first is itself rotated to start at its longest ORF,
// otherwise it is unchanged.
void cmd_rotate()
	{
	SeqDB Input;
	Input.FromFasta(opt(rotate));
	FILE *fOut = CreateStdioFile(opt(output));

	SetSubstMx(Input);
	opt(plusonly);	// mark used, AlignPair reads opt_plusonly
	opt(fulldp);	// mark used, AlignPair is always full DP
	const bool Longorf = opt(rotate_longorf);

	const unsigned SeqCount = Input.GetSeqCount();

	string CentroidLabel;
	string CentroidSeq;
	for (unsigned i = 0; i < SeqCount; ++i)
		{
		ProgressStep(i, SeqCount, "Rotating");

		if (i == 0)
			{
			Input.GetStrs(0, CentroidLabel, CentroidSeq);
			if (Longorf)
				RotateLongorf(CentroidSeq);
			StrToFasta(fOut, CentroidLabel, CentroidSeq);
			continue;
			}

		string LabelQ, SeqQ;
		Input.GetStrs(i, LabelQ, SeqQ);

		AlnData AD;
		AlignPair(LabelQ, SeqQ, CentroidLabel, CentroidSeq, AD);

		string RotatedQ;
		AD.StripGapsFromQRow(RotatedQ);
		StrToFasta(fOut, LabelQ, RotatedQ);
		}

	CloseStdioFile(fOut);
	}
