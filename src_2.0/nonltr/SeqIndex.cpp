/*
 * SeqIndex.cpp
 *
 * See SeqIndex.h.
 */

#include <fstream>
#include <iostream>
#include <algorithm>
#include <exception>
#include <cstdio>

#include "SeqIndex.h"
#include "../utility/Util.h"

using namespace utility;

namespace nonltr {

vector<SeqRecord> SeqIndex::build(const vector<string> & fileList) {
	vector<vector<SeqRecord> > perFile(fileList.size());

	# pragma omp parallel for schedule(dynamic) num_threads(Util::CORE_NUM)
	for (unsigned int f = 0; f < fileList.size(); f++) {
		ifstream in(fileList[f].c_str());
		string line;
		long long pos = 0;
		vector<SeqRecord> & list = perFile[f];
		while (getline(in, line)) {
			if (!line.empty() && line[0] == '>') {
				SeqRecord r;
				r.fileIndex = f;
				r.ordinal = list.size();
				r.offset = pos;
				r.approxLength = 0;
				list.push_back(r);
			} else if (!list.empty()) {
				long long n = line.size();
				if (n > 0 && line[n - 1] == '\r') {
					n--;
				}
				list.back().approxLength += n;
			}
			pos += line.size() + 1;
		}
	}

	vector<SeqRecord> all;
	for (unsigned int f = 0; f < perFile.size(); f++) {
		all.insert(all.end(), perFile[f].begin(), perFile[f].end());
	}
	stable_sort(all.begin(), all.end(),
			[](const SeqRecord & a, const SeqRecord & b) {
				return a.approxLength > b.approxLength;
			});
	return all;
}

/**
 * Same parsing as ChromListMaker::makeChromList: the header line, then every
 * line up to the next header is appended to the sequence.
 */
template<class C>
static C * loadRecord(const string & file, const SeqRecord & r) {
	ifstream in(file.c_str());
	in.seekg(r.offset);
	string line;
	getline(in, line);
	C * chrom = new C();
	chrom->setHeader(line);
	// The appended sequence would otherwise grow by repeated reallocation.
	chrom->reserveSequence(r.approxLength);
	bool hasSequence = false;
	while (getline(in, line)) {
		if (!line.empty() && line[0] == '>') {
			break;
		}
		chrom->appendToSequence(line);
		hasSequence = true;
	}
	if (!hasSequence) {
		string empty("");
		chrom->appendToSequence(empty);
	}
	chrom->finalize();
	if (chrom->getEffectiveSize() > 0) {
		return chrom;
	}
	delete chrom;
	return NULL;
}

Chromosome * SeqIndex::loadChrom(const string & file, const SeqRecord & r) {
	return loadRecord<Chromosome>(file, r);
}

ChromosomeOneDigit * SeqIndex::loadChromOneDigit(const string & file,
		const SeqRecord & r) {
	return loadRecord<ChromosomeOneDigit>(file, r);
}

void SeqIndex::loadRaw(const string & file, const SeqRecord & r,
		string & header, string & bases) {
	ifstream in(file.c_str());
	in.seekg(r.offset);
	getline(in, header);
	bases.clear();
	bases.reserve(r.approxLength);
	string line;
	while (getline(in, line)) {
		if (!line.empty() && line[0] == '>') {
			break;
		}
		bases.append(line);
	}
}

void SeqIndex::forEach(const vector<SeqRecord> & records,
		const function<void(const SeqRecord &)> & f) {
	exception_ptr error = nullptr;

	# pragma omp parallel num_threads(Util::CORE_NUM)
	# pragma omp single
	{
		for (unsigned int i = 0; i < records.size(); i++) {
			# pragma omp task firstprivate(i) shared(error, records, f)
			{
				try {
					f(records[i]);
				} catch (...) {
					# pragma omp critical(seqindex_error)
					{
						if (!error) {
							error = current_exception();
						}
					}
				}
			}
		}
	}

	if (error) {
		rethrow_exception(error);
	}
}

string SeqIndex::partFile(const string & finalFile, unsigned int ordinal) {
	return finalFile + ".part" + Util::int2string(ordinal);
}

bool SeqIndex::mergeParts(const string & finalFile, unsigned int count) {
	ofstream out;
	bool opened = false;
	for (unsigned int i = 0; i < count; i++) {
		string part = partFile(finalFile, i);
		ifstream in(part.c_str(), ios::binary);
		if (!in) {
			continue;
		}
		if (!opened) {
			out.open(finalFile.c_str(), ios::out | ios::binary);
			opened = true;
		}
		// An empty part (no repeats in that sequence) has no buffer to copy.
		if (in.peek() != char_traits<char>::eof()) {
			out << in.rdbuf();
		}
		in.close();
		remove(part.c_str());
	}
	if (opened) {
		out.flush();
		Util::checkStream(out, finalFile, "write to");
		out.close();
		Util::checkStream(out, finalFile, "close");
	}
	return opened;
}

vector<unsigned int> SeqIndex::countPerFile(const vector<SeqRecord> & records,
		unsigned int fileCount) {
	vector<unsigned int> count(fileCount, 0);
	for (unsigned int i = 0; i < records.size(); i++) {
		count[records[i].fileIndex]++;
	}
	return count;
}

string SeqIndex::nickName(const string & path) {
	int slashLastIndex = path.find_last_of(Util::fileSeparator);
	int dotLastIndex = path.find_last_of(".");
	return path.substr(slashLastIndex + 1, dotLastIndex - slashLastIndex - 1);
}

} /* namespace nonltr */
