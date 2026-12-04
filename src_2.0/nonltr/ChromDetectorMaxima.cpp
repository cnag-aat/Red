/*
 * ChromDetectorMaxima.cpp
 *
 *  Created on: Jun 6, 2013
 *      Author: Hani Zakaria Girgis, PhD
 */

#include "ChromDetectorMaxima.h"

namespace nonltr {

ChromDetectorMaxima::ChromDetectorMaxima(double s, double w, double m,
		double t, double p, int e, vector<int> * oScores,
		ChromosomeOneDigit * chrom) {
	header = chrom->getHeader();
	start(s, w, m, t, p, e, oScores, chrom->getSegment());

}

ChromDetectorMaxima::ChromDetectorMaxima(double s, double w, double m,
		double t, double p, int e, vector<int> * oScores, const vector<vector<
				int> *> * segmentList) {
	header = string("chrUnknown");
	start(s, w, m, t, p, e, oScores, segmentList);
}

void ChromDetectorMaxima::start(double s, double w, double m, double t,
		double p, int e, vector<int> * oScores,
		const vector<vector<int> *> * segmentList) {

	regionList = new vector<ILocation *> ();

	// Segments are independent: detect them in parallel and keep the regions
	// in segment order.
	int segmentCount = segmentList->size();
	vector<vector<ILocation *> > perSegment(segmentCount);
	# pragma omp taskloop grainsize(1) shared(perSegment)
	for (int i = 0; i < segmentCount; i++) {
		int segStart = segmentList->at(i)->at(0);
		int segEnd = segmentList->at(i)->at(1);

		// The effective length is shorter than the actual length by 2w
		int effLen = 2 * w + 10;
		int segLen = segEnd - segStart + 1;

		if (segLen > effLen) {
			DetectorMaxima * detector = new DetectorMaxima(segStart, segEnd, s,
					w, m, t, p, e, oScores);

			const vector<ILocation *> * segRegions = detector->getRegionList();
			int segRegionCount = segRegions->size();
			for (int h = 0; h < segRegionCount; h++) {
				perSegment[i].push_back(new Location(*(segRegions->at(h))));
			}

			delete detector;
		} else {
			# pragma omp critical(red_cout)
			{
				cout << "\tSkipping a short segment: ";
				cout << segStart << "-" << segEnd << endl;
			}
		}
	}

	for (int i = 0; i < segmentCount; i++) {
		regionList->insert(regionList->end(), perSegment[i].begin(),
				perSegment[i].end());
	}
}

ChromDetectorMaxima::~ChromDetectorMaxima() {
	Util::deleteInVector(regionList);
	regionList->clear();
	delete regionList;
}

void ChromDetectorMaxima::printIndex(string outputFile) {
	printIndex(outputFile, false);
}

void ChromDetectorMaxima::printIndex(string outputFile, bool canAppend) {
	ofstream outIndex;

	if (canAppend) {
		outIndex.open(outputFile.c_str(), ios::out | ios::app);
	} else {
		outIndex.open(outputFile.c_str(), ios::out);
	}

	// Write the index of the repeat segment [x,y[
	for (unsigned int j = 0; j < regionList->size(); j++) {
		outIndex << header << ":";
		outIndex << ((int) (regionList->at(j)->getStart())) << "-";
		outIndex << ((int) (regionList->at(j)->getEnd() + 1)) << " ";
		outIndex << endl;
	}

	outIndex.flush();
	Util::checkStream(outIndex, outputFile, "write to");
	outIndex.close();
	Util::checkStream(outIndex, outputFile, "close");
}

const vector<ILocation*>* ChromDetectorMaxima::getRegionList() const {
	return regionList;
}

} /* namespace nonltr */
