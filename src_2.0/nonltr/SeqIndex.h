/*
 * SeqIndex.h
 *
 * Sequence-level work units for multi-threading.
 *
 * Red 2.0 parallelised over input *files*: a genome given as one multi-FASTA
 * file ran on a single thread, which is why wrappers such as Red2Ensembl.py
 * split the genome into one file per sequence. This index lists every
 * sequence of every input file (file, byte offset, ordinal within the file,
 * approximate length) so that the stages can schedule individual sequences,
 * largest first, and load one sequence at a time.
 *
 * Within a sequence, the per-segment work (segments are at most 1 Mb, see
 * Chromosome::makeSegmentList) is split further with OpenMP taskloops, so a
 * few large chromosomes still keep all threads busy. Every segment is
 * processed independently in the original code too, so the output does not
 * depend on the number of threads.
 */

#ifndef SEQINDEX_H_
#define SEQINDEX_H_

#include <string>
#include <vector>
#include <functional>

#include "Chromosome.h"
#include "ChromosomeOneDigit.h"

using namespace std;

namespace nonltr {

struct SeqRecord {
	unsigned int fileIndex;   // index into the file list
	unsigned int ordinal;     // position of the sequence within its file
	long long offset;         // byte offset of the '>' header line
	long long approxLength;   // number of sequence characters (incl. N)
};

class SeqIndex {
public:
	/**
	 * Index every sequence of every file. The records are returned sorted by
	 * decreasing length (ties: file order), which is the scheduling order.
	 */
	static vector<SeqRecord> build(const vector<string> & fileList);

	/**
	 * Read one sequence. The caller owns the returned object. Returns NULL
	 * when the sequence has no effective bases (all N), exactly like
	 * ChromListMaker, which drops such sequences.
	 */
	static Chromosome * loadChrom(const string & file, const SeqRecord & r);
	static ChromosomeOneDigit * loadChromOneDigit(const string & file,
			const SeqRecord & r);
	/**
	 * Read the header and the bases of one sequence as they are in the file,
	 * without the upper-casing that Chromosome does (for -ksm).
	 */
	static void loadRaw(const string & file, const SeqRecord & r,
			string & header, string & bases);

	/**
	 * Run f on every record using Util::CORE_NUM threads. Each record is an
	 * OpenMP task, so taskloops inside f share the same threads.
	 */
	static void forEach(const vector<SeqRecord> & records,
			const function<void(const SeqRecord &)> & f);

	/**
	 * Per-sequence output is written to a part file and the parts of each
	 * input file are concatenated in their original order afterwards. This
	 * keeps the output identical to the single-threaded one.
	 */
	static string partFile(const string & finalFile, unsigned int ordinal);
	/**
	 * Concatenate the existing parts of finalFile for ordinals [0, count) and
	 * delete them. Returns false, and creates nothing, if no part exists.
	 */
	static bool mergeParts(const string & finalFile, unsigned int count);

	/** Number of sequences in each file, as recorded in records. */
	static vector<unsigned int> countPerFile(const vector<SeqRecord> & records,
			unsigned int fileCount);

	/** "dir/name.fa" -> "name", as Red names its output files. */
	static string nickName(const string & path);
};

} /* namespace nonltr */
#endif /* SEQINDEX_H_ */
