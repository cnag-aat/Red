/*
 * Trainer.cpp
 *
 *  Created on: Aug 20, 2013
 *      Author: Hani Zakaria Girgis, PhD
 */

#include "Trainer.h"
#include "SeqIndex.h"

namespace nonltr {

// Pass the isCND and the isCON parameters

Trainer::Trainer(string genomeDirIn, int orderIn, int kIn, double sIn,
		double tIn, string candidateDirIn, int m) :
		minObs(m) {
	candidateDir = candidateDirIn;
	canPrintCandidates = true;
	isCND = true;
	isCON = false;
	initialize(genomeDirIn, orderIn, kIn, sIn, tIn);
}

Trainer::Trainer(string genomeDirIn, int orderIn, int kIn, double sIn,
		double tIn, string candidateDirIn, bool isCNDIn, string otherDirIn,
		int m) :
		minObs(m) {
	candidateDir = candidateDirIn;
	canPrintCandidates = true;
	isCND = isCNDIn;
	isCON = true;
	otherDir = otherDirIn;
	initialize(genomeDirIn, orderIn, kIn, sIn, tIn);
}

Trainer::Trainer(string genomeDirIn, int orderIn, int kIn, double sIn,
		double tIn, int m) :
		minObs(m) {
	canPrintCandidates = false;
	isCND = true;
	isCON = false;
	initialize(genomeDirIn, orderIn, kIn, sIn, tIn);
}

Trainer::Trainer(string genomeDirIn, int orderIn, int kIn, double sIn,
		double tIn, bool isCNDIn, string otherDirIn, int m) :
		minObs(m) {
	canPrintCandidates = false;
	isCND = isCNDIn;
	isCON = true;
	otherDir = otherDirIn;
	initialize(genomeDirIn, orderIn, kIn, sIn, tIn);
}

void Trainer::initialize(string genomeDirIn, int orderIn, int kIn, double sIn,
		double tIn) {

	if (isCND == false && isCON == false) {
		string msg(
				"Training using the candidates or the other repeats is required. ");
		msg.append("Please specify which regions to be used for training. ");
		msg.append("Any of the two sets or a combination of both can be used.");
		throw InvalidStateException(msg);
	}

	genomeDir = genomeDirIn;
	fileList = new vector<string>();
	Util::readChromList(genomeDir, fileList, string("fa"));
	chromCount = fileList->size();
	order = orderIn;
	k = kIn;
	s = sIn;
	t = tIn;
	p = 0.0;
	tDetector = tIn + 0.1;
	max = -1;

	stage1();

	if (isCND) {
		stage2();
	}
	stage3();
}

Trainer::~Trainer() {
	fileList->clear();
	delete fileList;
	delete builder;
	delete hmm;
}

/**
 * Stage 1: Building the table
 */
void Trainer::stage1() {
	cout << endl << endl;
	cout << "Stage 1: Building the table ..." << endl;
	builder = new TableBuilder(genomeDir, k, order, minObs);
	table = builder->getKmerTable();
	genomeLength = builder->getGenomeLength();
	max = builder->getMaxValue();
}

void Trainer::stage2() {
	cout << endl << endl;
	cout << "Stage 2: Calculating the percentage ..." << endl;

	double effectiveSize = 0.0;
	double countLessOrEqual = 0.0;

	vector<SeqRecord> records = SeqIndex::build(*fileList);
	SeqIndex::forEach(records, [&](const SeqRecord & r) {
		ChromosomeOneDigit * chrom = SeqIndex::loadChromOneDigit(
				fileList->at(r.fileIndex), r);
		if (chrom) {
			// Integer counts held in doubles: exact in any order.
			double effSize = chrom->getEffectiveSize();
			Scorer * scorer = new Scorer(chrom, table);
			double lessOrEqual = scorer->countLessOrEqual(t);
			delete scorer;
			delete chrom;
			# pragma omp atomic update
			effectiveSize += effSize;
			# pragma omp atomic update
			countLessOrEqual += lessOrEqual;
		}
	});

	if (effectiveSize == 0) {
		string msg("The size of the genome cannot be zero.");
		throw InvalidStateException(msg);
	} else {
		p = 100.00 * countLessOrEqual / effectiveSize;
		cout << "The percentage is " << p << endl;
		if (p < 52.5) {
			p = 52.5;
			cout << "The percentage is increased to " << p << endl;
		}
	}
}

/**
 * Stage 3: Training
 */
void Trainer::stage3() {
	cout << endl << endl;
	cout << "Stage 3: Training ..." << endl;

	// Handle the case when the threshold is one.
	bool isOne = false;
	if (fabs(t - 1.0) < std::numeric_limits<double>::epsilon()) {
		isOne = true;
	}
	double hmmBase = isOne ? 1.5 : t;

	// log(0) would give a meaningless number of states
	if (max < 1) {
		cout << "Warning: the maximum k-mer score is " << max;
		cout << ", using 1 instead." << endl;
		max = 1;
	}

	// Make a list of candidate HMM
	int stateCount = 2 * (ceil(log(max) / log(hmmBase)) + 1);

	// Initialize the HMM
	hmm = new HMM(hmmBase, stateCount);

	// Start training the models: one task per sequence. The HMM only
	// accumulates integer counts, so the training order does not matter.
	vector<SeqRecord> records = SeqIndex::build(*fileList);
	vector<unsigned int> seqPerFile = SeqIndex::countPerFile(records,
			fileList->size());
	vector<LocationListCollection *> otherCollections(fileList->size(), NULL);
	if (isCON) {
		for (int i = 0; i < chromCount; i++) {
			string otherFile = otherDir + Util::fileSeparator
					+ SeqIndex::nickName(fileList->at(i)) + ".rpt";
			ifstream f1(otherFile.c_str());
			if (!f1) {
				cout << "Warning: " << otherFile << " does not exist. ";
				cout << "Repeats of this sequence will not used for training the HMM.";
				cout << endl;
			} else {
				otherCollections[i] = new LocationListCollection(otherFile);
				otherCollections[i]->convertToRedFormat();
				otherCollections[i]->trim(k - 1);
			}
			f1.close();
		}
	}

	SeqIndex::forEach(records, [&](const SeqRecord & r) {
		const string & file = fileList->at(r.fileIndex);
		// Candidates of this sequence go to a part of the file's .cnd file
		string cndFile = candidateDir + Util::fileSeparator
				+ SeqIndex::nickName(file) + ".cnd";
		LocationListCollection * otherRegionListCollection =
				otherCollections[r.fileIndex];
		bool isConRepAvailable = otherRegionListCollection != NULL;

		ChromosomeOneDigit * chrom = SeqIndex::loadChromOneDigit(file, r);
		if (!chrom) {
			return;
		}
		Scorer * scorer = new Scorer(chrom, table);
		vector<int> * scoreList = scorer->getScores();

		// Detect candidates if desired
		ChromDetectorMaxima * detector;
		const vector<ILocation*> * trainingRegionList;
		bool canDeleteDetector = true;
		if (isCND) {
			if (canPrintCandidates) {
				detector = new ChromDetectorMaxima(s, 10, 0, tDetector, p,
						s, scoreList, chrom);
				detector->printIndex(SeqIndex::partFile(cndFile, r.ordinal));
			} else {
				detector = new ChromDetectorMaxima(s, 10, 0, tDetector, p,
						s, scoreList, chrom->getSegment());
			}
			trainingRegionList = detector->getRegionList();
		}

		LocationList * locList = NULL;
		if (isCON && isConRepAvailable) {
			// The collection is shared by the sequences of a file
			# pragma omp critical(red_other_regions)
			{
				locList = otherRegionListCollection->getLocationList(
						chrom->getHeader());
				if (isCND) {
					locList->mergeWithAnotherList(detector->getRegionList());
				}
			}
			trainingRegionList = locList->getList();
		}

		// The candidate regions are already copied to the location list
		if (isCND && isCON && isConRepAvailable) {
			delete detector;
			canDeleteDetector = false;
		}

		// Train the HMM
		if (isCND || (isCON && isConRepAvailable)) {
			scorer->takeLog(t);
			scoreList = scorer->getScores();
			# pragma omp critical(red_hmm_train)
			{
				hmm->train(scoreList, chrom->getSegment(), trainingRegionList);
			}
		}

		// Free more memory
		if (isCND && canDeleteDetector) {
			delete detector;
		}
		delete scorer;
		delete chrom;
	});

	for (int i = 0; i < chromCount; i++) {
		if (otherCollections[i]) {
			delete otherCollections[i];
		}
		if (isCND && canPrintCandidates) {
			string cndFile = candidateDir + Util::fileSeparator
					+ SeqIndex::nickName(fileList->at(i)) + ".cnd";
			if (SeqIndex::mergeParts(cndFile, seqPerFile[i])) {
				cout << "Printing candidates to: " << cndFile << endl;
			}
		}
	}

	// Normalize HMM's once training is finished
	hmm->normalize();
}

void Trainer::printTable(string fileName) {
	table->printTable(fileName);
}

HMM*& Trainer::getHmm() {
	return hmm;
}

KmerHashTable<unsigned long, int> * Trainer::getTable() {
	return table;
}

void Trainer::printHmm(string fileName) {
	hmm->print(fileName);
}

} /* namespace nonltr */
