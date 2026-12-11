#include "myutils.h"
#include "translator.h"

// Rotate a circular sequence to start at the first base of the given codon
// in the current frame, reverse-complementing if it is a minus frame.
static void RotateToCodon(const Translator &T, uint AaPos, string &Seq)
	{
	const uint L = T.m_NtL;

// T refers to the bytes of Seq, so Seq must not change until this is done.
	string Rotated;
	for (uint i = 0; i < L; ++i)
		Rotated += (char) T.GetNt(AaPos + i/3, i%3);
	Seq = Rotated;
	}

void RotateLongorf(string &Seq)
	{
	Translator T;
	T.SetStr(Seq, true);

	int Frame;
	uint OrfIndex;
	T.GetLongestOrf(Frame, OrfIndex);

	if (Frame == 0)
		return;		// no ORF, leave unchanged

// GetLongestOrf leaves T set to the last frame, so find the ORFs again.
	T.SetFrame(Frame, true);
	asserta(OrfIndex < SIZE(T.m_OrfAaStarts));
	RotateToCodon(T, T.m_OrfAaStarts[OrfIndex], Seq);
	}
