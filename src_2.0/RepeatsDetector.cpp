//============================================================================
// Name        : RepeatsDetector.cpp
// Author      : Hani Zakaria Girgis, PhD
// Version     : 2.1.0 (threads, cnag-aat/Red; based on 2.0)
// Description : Red (RepeatsDetector)
//============================================================================
#include <stdio.h>
#include <stdlib.h>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <cmath>
#include <vector>

#include "nonltr/Trainer.h"
#include "nonltr/KmerHashTable.h"
#include "nonltr/TableBuilder.h"
#include "nonltr/HMM.h"
#include "nonltr/Scanner.h"
#include "nonltr/ChromListMaker.h"
#include "nonltr/SeqIndex.h"
#include "utility/Util.h"

using namespace std;
using namespace nonltr;
using namespace utility;
using namespace exception;

/**
 * Parameters
 */
// Required parameters
const static string LEN_PRM = string("-len"); // k - length of the motif.

// Train and Scan the whole genome
const static string GNM_PRM = string("-gnm"); // Train and scan.
const static string ORD_PRM = string("-ord"); // order of background markov chain.
const static string GAU_PRM = string("-gau"); // Half width of the Gaussian mask.
const static string THR_PRM = string("-thr"); // The threshold part of the definition of non-repeats
const static string MIN_PRM = string("-min"); // The minimum number of observations

// Scan using pre-calculated scores and a trained HMM
const static string HMI_PRM = string("-hmi"); // File including the trained model
const static string SEQ_PRM = string("-seq"); // File including the sequence
const static string SCI_PRM = string("-sci"); // File including the scores of the sequence

// Output options with -gnm only
const static string TBL_PRM = string("-tbl"); // Write the k-mer to the provided file
const static string SCO_PRM = string("-sco"); // Write the scores to the
const static string HMO_PRM = string("-hmo"); // The Markov model is writen to this file.
const static string CND_PRM = string("-cnd"); // Write candidate region to a directory

// Output options with -gnm and -hmm
const static string MSK_PRM = string("-msk"); // Write masked sequence(s) to file or directory
const static string RPT_PRM = string("-rpt"); // Write coordinates to file or directory
const static string DIR_PRM = string("-dir"); // Read additional sequences(.fa) or scores (.sc) under directory
const static string FRM_PRM = string("-frm"); // Format of the ouput

// Cores 
const static string COR_PRM = string("-cor");
const static string HRD_PRM = string("-hrd"); // 1: mask repeats with N instead of lower case
const static string KSM_PRM = string("-ksm"); // 1: keep lower case of the input in the masked output

void drive(map<string, string> * const param) {
	// -hrd 1: repeats become N in the masked sequences, else lower case
	const bool hardMask = param->count(HRD_PRM) > 0
			&& param->at(HRD_PRM) == "1";
	// -ksm 1: the masked sequences keep the case of the input, so masking
	// already there (e.g. from RepeatMasker) is kept and Red's is added
	const bool keepCase = param->count(KSM_PRM) > 0
			&& param->at(KSM_PRM) == "1";

	// Delete old output files
	if (param->count(MSK_PRM) > 0) {
		if (param->count(GNM_PRM) > 0) {
			cout << "Deleting pre-existing files under " << param->at(MSK_PRM);
			cout << endl;
			Util::deleteFilesUnderDirectory(param->at(MSK_PRM));
		} else if (param->count(HMI_PRM) > 0) {
			cout << "Deleting pre-existing " << param->at(MSK_PRM) << endl;
			Util::deleteFile(param->at(MSK_PRM));
		}
	}

	if (param->count(RPT_PRM) > 0) {
		if (param->count(GNM_PRM) > 0) {
			cout << "Deleting pre-existing files under " << param->at(RPT_PRM);
			cout << endl;
			Util::deleteFilesUnderDirectory(param->at(RPT_PRM));
		} else if (param->count(HMI_PRM) > 0) {
			cout << "Deleting pre-existing " << param->at(RPT_PRM) << endl;
			Util::deleteFile(param->at(RPT_PRM));
		}
	}

	if (param->count(SCO_PRM) > 0 && param->count(GNM_PRM) > 0) {
		cout << "Deleting pre-existing files under " << param->at(SCO_PRM);
		cout << endl;
		Util::deleteFilesUnderDirectory(param->at(SCO_PRM));
	}

	if (param->count(HMO_PRM) > 0 && param->count(GNM_PRM) > 0) {
		cout << "Deleting pre-existing " << param->at(HMO_PRM) << endl;
		Util::deleteFile(param->at(HMO_PRM));
	}

	if (param->count(TBL_PRM) > 0 && param->count(GNM_PRM) > 0) {
		cout << "Deleting pre-existing " << param->at(TBL_PRM) << endl;
		Util::deleteFile(param->at(TBL_PRM));
	}

	// Process the input
	int k = atoi(param->at(LEN_PRM).c_str());

	if (param->count(GNM_PRM) > 0) {
		string genomeDir = param->at(GNM_PRM);
		int order = atoi(param->at(ORD_PRM).c_str());
		double s = atoi(param->at(GAU_PRM).c_str());
		double t = atoi(param->at(THR_PRM).c_str());
		int minObs = atoi(param->at(MIN_PRM).c_str());

		// Adjust the threshold when it is one because of the log base.
		if (((int) t) == 1) {
			t = 1.5;
			cout << "The base of the logarithmic function is adjusted." << endl;
		}

		// This part or the next
		Trainer * trainer;
		if (param->count(CND_PRM) > 0) {
			trainer = new Trainer(genomeDir, order, k, s, t, param->at(CND_PRM),
					minObs);
		} else {
			trainer = new Trainer(genomeDir, order, k, s, t, minObs);
		}

		if (param->count(TBL_PRM)) {
			cout << "Printing the count of the kmer's to: ";
			cout << param->at(TBL_PRM) << endl;
			trainer->printTable(param->at(TBL_PRM));
		}

		if (param->count(HMO_PRM) > 0) {
			cout << "Printing the HMM to: " << endl;
			cout << param->at(HMO_PRM) << endl;
			trainer->printHmm(param->at(HMO_PRM));
		}

		// Stage 4: Scan
		cout << endl << endl;
		cout << "Stage 4: Scanning ..." << endl;
		vector<string> *fileList = new vector<string>();
		Util::readChromList(genomeDir, fileList, string("fa"));
		if (param->count(DIR_PRM) > 0) {
			Util::readChromList(param->at(DIR_PRM), fileList, string("fa"));
		}

		unsigned long genomeLen = 0;
		unsigned long repeatLen = 0;
		unsigned int chromCount = fileList->size();

		int format = atoi(param->at(FRM_PRM).c_str());
		string rptExt = (format == 2) ? string(".bed") : string(".rpt");
		// Final output file of the ith input file
		auto outFile = [&](const string & prm, unsigned int i,
				const string & ext) {
			return param->at(prm) + Util::fileSeparator
					+ SeqIndex::nickName(fileList->at(i)) + ext;
		};

		// One task per sequence, largest first. Each sequence writes its
		// output to part files that are concatenated per input file below.
		vector<SeqRecord> records = SeqIndex::build(*fileList);
		vector<unsigned int> seqPerFile = SeqIndex::countPerFile(records,
				fileList->size());
		cout << "Scanning " << records.size() << " sequences in ";
		cout << fileList->size() << " file(s) using " << Util::CORE_NUM;
		cout << " threads ..." << endl;

		SeqIndex::forEach(records, [&](const SeqRecord & r) {
			const string & file = fileList->at(r.fileIndex);
			ChromosomeOneDigit * chrom = SeqIndex::loadChromOneDigit(file, r);
			if (!chrom) {
				return;
			}
			unsigned long chromLen = chrom->size();

			HMM * copyHMM = new HMM(*trainer->getHmm());

			// Scan the forward strand
			Scanner * scanner = new Scanner(copyHMM, k, chrom,
					trainer->getTable());

			// Scan the reverse complement
			chrom->makeRC();
			Scanner * scannerRC = new Scanner(copyHMM, k, chrom,
					trainer->getTable());
			scannerRC->makeForwardCoordinates();
			scanner->mergeWithOtherRegions(scannerRC->getRegionList());
			delete scannerRC;
			chrom->makeRC();

			// Scan the reverse
			chrom->makeR();
			Scanner * scannerR = new Scanner(copyHMM, k, chrom,
					trainer->getTable());
			scannerR->makeForwardCoordinates();
			scanner->mergeWithOtherRegions(scannerR->getRegionList());
			delete scannerR;

			unsigned long chromRepeatLen = scanner->getTotalRegionLength();

			//@@ The chromosome now has the sequence of the reverse strand
			// The actual strand is calculated if the user requested the scores.

			if (param->count(SCO_PRM) > 0) {
				// Calculate the forward strand from the reverse
				chrom->makeR();
				// Make sure to print the original E-values not their logarithm
				Scorer * scorer = new Scorer(chrom, trainer->getTable());
				scorer->printScores(SeqIndex::partFile(
						outFile(SCO_PRM, r.fileIndex, ".scr"), r.ordinal), false);
				delete scorer;
			}

			if (param->count(RPT_PRM) > 0) {
				scanner->printIndex(SeqIndex::partFile(
						outFile(RPT_PRM, r.fileIndex, rptExt), r.ordinal), false,
						format);
			}

			if (param->count(MSK_PRM) > 0) {
				string mskPart = SeqIndex::partFile(
						outFile(MSK_PRM, r.fileIndex, ".msk"), r.ordinal);
				if (keepCase) {
					string header, bases;
					SeqIndex::loadRaw(file, r, header, bases);
					scanner->printMasked(mskPart, header, bases, false,
							hardMask);
				} else {
					Chromosome * oChrom = SeqIndex::loadChrom(file, r);
					scanner->printMasked(mskPart, *oChrom, false, hardMask);
					delete oChrom;
				}
			}

			// Free memory
			delete scanner;
			delete copyHMM;
			delete chrom;

			# pragma omp atomic update
			genomeLen += chromLen;
			# pragma omp atomic update
			repeatLen += chromRepeatLen;
		});

		// Assemble the output of each input file in sequence order
		for (unsigned int i = 0; i < chromCount; i++) {
			if (param->count(SCO_PRM) > 0) {
				string f = outFile(SCO_PRM, i, ".scr");
				if (SeqIndex::mergeParts(f, seqPerFile[i])) {
					cout << "Printing scores to: " << f << endl;
				}
			}
			if (param->count(RPT_PRM) > 0) {
				string f = outFile(RPT_PRM, i, rptExt);
				if (SeqIndex::mergeParts(f, seqPerFile[i])) {
					cout << "Printing locations to: " << f << endl;
				}
			}
			if (param->count(MSK_PRM) > 0) {
				string f = outFile(MSK_PRM, i, ".msk");
				if (SeqIndex::mergeParts(f, seqPerFile[i])) {
					cout << "Printing masked sequence to: " << f << endl;
				}
			}
		}

		cout << "Genome length: " << genomeLen;
		cout << " - Repeats length: " << repeatLen;
		cout << " - Repeats content: "
				<< 100.00 * ((double) repeatLen / genomeLen) << "%" << endl;

		// Free memory
		fileList->clear();
		delete fileList;
		delete trainer;
	} else if (param->count(HMI_PRM) > 0) {
		HMM * hmm = new HMM(param->at(HMI_PRM));

		string chromFile = param->at(SEQ_PRM);
		string scoresFile = param->at(SCI_PRM);

		ChromosomeOneDigit * chrom = new ChromosomeOneDigit(chromFile);
		Scanner * scanner = new Scanner(hmm, k, chrom, scoresFile);

		if (param->count(RPT_PRM) > 0) {
			string rptFile = param->at(RPT_PRM);
			cout << "Printing locations to: " << rptFile << endl;
			scanner->printIndex(rptFile, false,
					atoi(param->at(FRM_PRM).c_str()));
		}

		if (param->count(MSK_PRM) > 0) {
			string mskFile = param->at(MSK_PRM);
			cout << "Printing masked sequence to: " << mskFile << endl;
			if (keepCase) {
				vector<string> files(1, chromFile);
				vector<SeqRecord> records = SeqIndex::build(files);
				string header, bases;
				SeqIndex::loadRaw(chromFile, records.at(0), header, bases);
				scanner->printMasked(mskFile, header, bases, false, hardMask);
			} else {
				Chromosome oChrom(chromFile);
				scanner->printMasked(mskFile, oChrom, false, hardMask);
			}
		}

		// Free memory
		delete scanner;
		delete chrom;
		delete hmm;
	}
}

int main(int argc, char * argv[]) {
	cout << endl << endl;
	cout << "This is Red (REpeat Detector) designed and developed by ";
	cout << "Hani Zakaria Girgis, PhD." << endl << endl;

	cout << "Version: 2.1.0 (multi-threaded, https://github.com/cnag-aat/Red)" << endl << endl;

	string message = string("Valid argument pairs:\n");

	message.append("\t-gnm input genome directory, required.\n");
	message.append("\t\tA single FASTA file (any extension) is accepted too; its output\n");
	message.append("\t\tfiles are named after it, as for a file in a directory.\n");
	message.append(
			"\t\tFiles with \".fa\" extension in this directory are used for completing the table of the adjusted counts.\n");
	message.append("\t\tThese Files are scanned for repeats.\n");
	message.append(
			"\t-dir directory including additional input sequences, optional.\n");
	message.append(
			"\t\tFiles with \".fa\" extension in this directory are NOT used for completing the table.\n");
	message.append(
			"\t\tThese Files MUST have different names from those in the genome directory.\n");
	message.append("\t\tThese Files are scanned for repeats.\n");

	message.append(
			"\t-len word length equals k defining the k-mer. The default is floor(log_4(genome size)).\n");
	message.append(
			"\t-ord order of the background Markov chain. The default is floor(k/2)-1.\n");
	message.append(
			"\t-gau half width of the mask. The default is based on the GC content.\n");
	message.append("\t\t20 if the GC content > 33% and < 67%, 40 otherwise.\n");

	message.append(
			"\t-thr the threshold score of the low adjusted scores of non-repeats. The default is 2.\n");
	message.append(
			"\t-min the minimum number of the observed k-mers. The default is 3.\n");
	message.append(
			"\t-tbl file where the table of the adjusted counts is written, optional.\n");
	message.append("\t-sco directory where scores are saved, optional.\n");
	message.append("\t\tScore files have the \".scr\" extension.\n");

	message.append(
			"\t-cnd directory where candidate regions are saved, optional.\n");
	message.append("\t\tCandidates files have the \".cnd\" extension.\n");
	message.append(
			"\t-rpt directory where repeats locations are saved, optional.\n");
	message.append("\t\tRepeats files have the \".rpt\" extension.\n");
	message.append(
			"\t-msk directory where masked sequences are saved, optional.\n");
	message.append("\t\tMasked sequences files have the \".msk\" extension.\n");
	message.append("\t\tOutput directories that do not exist are created.\n");
	message.append(
			"\t-hrd 1 to hard-mask (repeats replaced by N), 0 to soft-mask (repeats\n");
	message.append(
			"\t\tin lower case, the rest in upper case). The default is 0.\n");
	message.append(
			"\t-ksm 1 to keep the lower case of the input in the masked sequences,\n");
	message.append(
			"\t\tso that existing soft-masking is kept and Red's is added.\n");
	message.append(
			"\t\tThe default (0) writes the sequences in upper case.\n");

	message.append(
			"\t-frm the format of the output: 1 (chrName:start-end) or 2 (chrName\tstart\tend).\n");
	message.append(
			"\t\tThe output format are zero based and the end is exclusive.\n");
	message.append("\t-hmo file where the HMM is saved, optional.\n");
	message.append("\t-cor integer of the number of threads, optional.\n");
	message.append("\t\tSequences are processed in parallel, largest first, and the\n");
	message.append("\t\t1-Mb segments of a sequence too, so a single multi-FASTA file\n");
	message.append("\t\tis processed as fast as one file per sequence.\n");
	message.append("\t\tThe more threads, the higher the memory requirement.\n");
	message.append("\t\tThe defaul is the number of cores - 1, or 1 if single core is found.\n\n");

	message.append("Examples:\n");
	message.append(
			"\tThe following command runs Red with the defaults and generates the masked sequences.\n");
	message.append("\tRed -gnm genome_directory -msk output_directory\n\n");
	message.append(
			"\tThe following command runs Red with the defaults and generates the masked sequences and the locations of repeats.\n");
	message.append(
			"\tRed -gnm genome_directory -msk output_directory -rpt output_directory\n\n");


	// Table of valid argument pairs
	map<string, string> *validParam = new map<string, string>();
	validParam->insert(map<string, string>::value_type(LEN_PRM, "DUMMY"));
	validParam->insert(map<string, string>::value_type(GNM_PRM, "DUMMY"));
	validParam->insert(map<string, string>::value_type(ORD_PRM, "DUMMY"));
	validParam->insert(map<string, string>::value_type(GAU_PRM, "DUMMY"));
	validParam->insert(map<string, string>::value_type(THR_PRM, "DUMMY"));
	validParam->insert(map<string, string>::value_type(HMI_PRM, "DUMMY"));
	validParam->insert(map<string, string>::value_type(SEQ_PRM, "DUMMY"));
	validParam->insert(map<string, string>::value_type(SCI_PRM, "DUMMY"));
	validParam->insert(map<string, string>::value_type(TBL_PRM, "DUMMY"));
	validParam->insert(map<string, string>::value_type(SCO_PRM, "DUMMY"));
	validParam->insert(map<string, string>::value_type(HMO_PRM, "DUMMY"));
	validParam->insert(map<string, string>::value_type(MSK_PRM, "DUMMY"));
	validParam->insert(map<string, string>::value_type(RPT_PRM, "DUMMY"));
	validParam->insert(map<string, string>::value_type(CND_PRM, "DUMMY"));
	validParam->insert(map<string, string>::value_type(DIR_PRM, "DUMMY"));
	validParam->insert(map<string, string>::value_type(MIN_PRM, "DUMMY"));
	validParam->insert(map<string, string>::value_type(FRM_PRM, "DUMMY"));
	validParam->insert(map<string, string>::value_type(COR_PRM, "DUMMY"));
	validParam->insert(map<string, string>::value_type(HRD_PRM, "DUMMY"));
	validParam->insert(map<string, string>::value_type(KSM_PRM, "DUMMY"));

	// Make a table of the user provided arguments
	map<string, string> *param = new map<string, string>();
	if (argc > 1 && argc % 2 == 1) {
		for (int i = 1; i < argc - 1; i += 2) {
			if (validParam->count(argv[i]) > 0) {
				param->insert(
						map<string, string>::value_type(argv[i], argv[i + 1]));
			} else {
				cerr << "Invalid argument: " << argv[i] << " " << argv[i + 1];
				cerr << endl;
				cerr << message << endl;
				return 1;
			}
		}

		// Set the number of threads
		if(param->count(COR_PRM) > 0) {
			int corNum = atoi(param->at(COR_PRM).c_str());
			if (corNum < 1) {
				cerr << "The number of threads must be at least 1." << endl;
				return 1;
			}
			Util::CORE_NUM = corNum;
		}
		cout << "Using " << Util::CORE_NUM << " threads." << endl;

		if (param->count(HRD_PRM) > 0) {
			string h = param->at(HRD_PRM);
			if (h != "0" && h != "1") {
				cerr << "-hrd must be 0 (soft-mask) or 1 (hard-mask)." << endl;
				return 1;
			}
		}
		if (param->count(KSM_PRM) > 0) {
			string h = param->at(KSM_PRM);
			if (h != "0" && h != "1") {
				cerr << "-ksm must be 0 or 1." << endl;
				return 1;
			}
		}

		// With -gnm the outputs are directories: create the missing ones now
		// rather than fail after the k-mer length and GC have been computed.
		if (param->count(GNM_PRM) > 0) {
			const string outDirs[] = { SCO_PRM, CND_PRM, MSK_PRM, RPT_PRM };
			for (const string & flag : outDirs) {
				if (param->count(flag) > 0
						&& !Util::makeDirectory(param->at(flag))) {
					cerr << "Cannot create the output directory ";
					cerr << param->at(flag) << " (" << flag << ")." << endl;
					return 1;
				}
			}
		}

		// Check if the user provided the essential arguments

		if (param->count(LEN_PRM) == 0) {
			if (param->count(GNM_PRM) > 0) {
				// Calculate the size of the genome
				long genomeLength = 0;
				vector<string> *fileList = new vector<string>();
				Util::readChromList(param->at(GNM_PRM), fileList, "fa");
				cout << "Calculating the length, k, of the k-mer ";
				cout << "based on the input genome ... " << endl;

				vector<SeqRecord> records = SeqIndex::build(*fileList);
				SeqIndex::forEach(records, [&](const SeqRecord & r) {
					Chromosome * chrom = SeqIndex::loadChrom(
							fileList->at(r.fileIndex), r);
					if (chrom) {
						# pragma omp atomic update
						genomeLength += chrom->getEffectiveSize();
						delete chrom;
					}
				});
				fileList->clear();
				delete fileList;

				if (genomeLength == 0) {
					cerr << "The genome has no bases other than N: ";
					cerr << "cannot calculate the k-mer length." << endl;
					return 1;
				}
				double temp = log(genomeLength) / log(4.0);

				int k = floor(temp);
				cout << "The recommended k is " << k << "." << endl;
				if (k > 15) {
					cout << "Due to a memory constraint, k is set to 15.";
					cout << endl;
					k = 15;
				}

				if (k < 12) {
					cout
							<< "Due to a statistical consideration, k is set to 12.";
					cout << endl;
					k = 12;
				}
				cout << endl;

				string kString = Util::int2string(k);
				param->insert(
						map<string, string>::value_type(LEN_PRM, kString));

			} else {
				cerr << "The word length is required." << endl;
				cerr << message << endl;
				return 1;
			}
		}

		if (param->count(FRM_PRM) == 0) {
			cout << "Using the default output format chrName:start-end" << endl;
			param->insert(
					map<string, string>::value_type(FRM_PRM,
							Util::int2string(Scanner::FRMT_POS)));
		} else {
			if (atoi(param->at(FRM_PRM).c_str()) != Scanner::FRMT_POS
					&& atoi(param->at(FRM_PRM).c_str()) != Scanner::FRMT_BED) {
				cerr << "The output format must be " << Scanner::FRMT_POS
						<< " or ";
				cerr << Scanner::FRMT_BED << ". The format received is ";
				cerr << param->at(FRM_PRM) << "." << endl;
				return 1;
			}
		}

		if (param->count(GNM_PRM) > 0) {
			Util::checkFile(param->at(GNM_PRM));

			if (param->count(ORD_PRM) == 0) {
				double k = atoi(param->at(LEN_PRM).c_str());
				int o = floor(k / 2.0) - 1;

				cout << "Using the default background order: " << o << ".";
				cout << endl;

				string oString = Util::int2string(o);
				param->insert(
						map<string, string>::value_type(ORD_PRM, oString));
			}

			if (param->count(THR_PRM) == 0) {
				cout << "Using the default threshold: 2." << endl;
				param->insert(
						map<string, string>::value_type(THR_PRM, string("2")));
			} else {
				if (atoi(param->at(THR_PRM).c_str()) < 1) {
					cerr << "The threshold cannot be less than 1.";
					cerr << endl;
					cerr << message << endl;
					return 1;
				}
			}

			if (param->count(MIN_PRM) == 0) {
				cout
						<< "Using the default minimum of the observed count of k-mers: 3."
						<< endl;
				param->insert(
						map<string, string>::value_type(MIN_PRM, string("3")));
			} else {
				if (atoi(param->at(MIN_PRM).c_str()) < 0) {
					cerr
							<< "The minimum of the observed count of k-mers cannot be less than 0.";
					cerr << endl;
					cerr << message << endl;
					return 1;
				}
			}

			if (param->count(GAU_PRM) == 0) {
				cout << "Calculating GC content ..." << endl;

				// 1: Count the gc content of the input genome
				long genomeLength = 0;
				long genomeGc = 0;
				vector<string> *fileList = new vector<string>();
				Util::readChromList(param->at(GNM_PRM), fileList, "fa");

				vector<SeqRecord> records = SeqIndex::build(*fileList);
				SeqIndex::forEach(records, [&](const SeqRecord & r) {
					Chromosome * chrom = SeqIndex::loadChrom(
							fileList->at(r.fileIndex), r);
					if (chrom) {
						# pragma omp atomic update
						genomeGc += chrom->getGcContent();
						# pragma omp atomic update
						genomeLength += chrom->getEffectiveSize();
						delete chrom;
					}
				});
				fileList->clear();
				delete fileList;

				// 2: Calculate the gc content of the input genome
				double gc = 50.0;
				if (genomeLength > 0) {
					gc = 100.00 * genomeGc / genomeLength;
				} else {
					cout << "Warning: the genome has no bases other than N, ";
					cout << "assuming a GC content of 50%." << endl;
				}
				int w = 20;
				if (gc < 33 || gc > 67) {
					w = 40;
				}
				cout << "Using the default half width: " << w;
				cout << " based on the GC content of " << gc << endl;
				string wString = Util::int2string(w);
				param->insert(
						map<string, string>::value_type(GAU_PRM, wString));
			}
		} else if (param->count(HMI_PRM) > 0) {
			Util::checkFile(param->at(HMI_PRM));

			if (param->count(SEQ_PRM) == 0) {
				cerr << "The sequence file is required.";
				cerr << endl;
				cerr << message << endl;
				return 1;
			} else {
				Util::checkFile(param->at(SEQ_PRM));
			}

			if (param->count(SCI_PRM) == 0) {
				cerr << "The scores file is required.";
				cerr << endl;
				cerr << message << endl;
				return 1;
			} else {
				Util::checkFile(param->at(SCI_PRM));
			}

		} else {
			cerr << "A mode is required: training and scanning (-gnm) or ";
			cerr << "scanning only (-hmi)." << endl;
			cerr << message << endl;
			return 1;
		}

		// Check optional parameters
		if (param->count(TBL_PRM) > 0 && param->count(GNM_PRM) == 0) {
			cerr << "Printing the k-mer table is optional with -gnm only.";
			cerr << endl;
			cerr << message << endl;
			return 1;
		}

		if (param->count(HMO_PRM) > 0 && param->count(GNM_PRM) == 0) {
			cerr << "Printing the HMM is optional with -gnm only.";
			cerr << endl;
			cerr << message << endl;
			return 1;
		}

		if (param->count(SCO_PRM) > 0 && param->count(GNM_PRM) == 0) {
			cerr << "Printing the scores is optional with -gnm only.";
			cerr << endl;
			cerr << message << endl;
			return 1;
		} else if (param->count(SCO_PRM) > 0 && param->count(GNM_PRM) > 0) {
			Util::checkFile(param->at(SCO_PRM));
		}

		if (param->count(CND_PRM) > 0 && param->count(GNM_PRM) == 0) {
			cerr << "Printing candidate regions is optional with -gnm only.";
			cerr << endl;
			cerr << message << endl;
			return 1;
		} else if (param->count(CND_PRM) > 0 && param->count(GNM_PRM) > 0) {
			Util::checkFile(param->at(CND_PRM));
		}

		if (param->count(DIR_PRM) > 0 && param->count(GNM_PRM) == 0) {
			cerr
					<< "Processing additional sequences is optional with -gnm only.";
			cerr << endl;
			cerr << message << endl;
			return 1;
		} else if (param->count(DIR_PRM) > 0 && param->count(GNM_PRM) > 0) {
			Util::checkFile(param->at(DIR_PRM));
		}

		if (param->count(MSK_PRM) > 0 && param->count(GNM_PRM) > 0) {
			Util::checkFile(param->at(MSK_PRM));
		}

		if (param->count(RPT_PRM) > 0 && param->count(GNM_PRM) > 0) {
			Util::checkFile(param->at(RPT_PRM));
		}

		// Print out the parameters table
		typedef map<string, string> myMap;
		myMap::iterator sIter = param->begin();
		myMap::iterator eIter = param->end();
		cout << endl << "List of final parameters: " << endl;
		while (sIter != eIter) {
			cout << (*sIter).first << ": " << (*sIter).second << endl;
			sIter++;
		}
		cout << endl;

		// Start! Anything that goes wrong in here, a failed write above all,
		// must reach the caller as a non-zero exit status: a pipeline cannot
		// tell a truncated output file from a complete one.
		try {
			drive(param);
		} catch (const std::exception & e) {
			cerr << endl << "Red failed: " << e.what() << endl;
			return EXIT_FAILURE;
		} catch (...) {
			// Red's other exception types print their message when created.
			cerr << endl << "Red failed." << endl;
			return EXIT_FAILURE;
		}

		// Clear parameters when done.
		param->clear();
		delete param;
	} else {
		cerr << "Argument pairs of the form: -flag value are required.";
		cerr << endl;
		cerr << message << endl;
		return EXIT_FAILURE;
	}

	return EXIT_SUCCESS;
}
