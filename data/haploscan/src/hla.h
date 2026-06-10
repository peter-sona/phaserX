/**************************************************************************
*
*       Syntekabio, inc.
*
*  Copyright(c) 2016 Syntekabio, inc., 187, Techro 2-Gil, 
*  Yuseong-Gu, Daejeon, Korea.
*  All rights are reserved. No part of this work covered by the copyright
*  may be reproduced, stored in retrieval systems, in any form or by any
*  means, electronics, mechanical, photocopying, recording or otherwise,
*  without the prior permission of Syntekabio.
*
*  FILE NAME : hla.h
*  LAST MODIFIED DATE : 2016-03-23
*
*  AUTHOR : Sunho Lee
*  E-MAIL : shlee@syntekabio.com
*
*  DESCRIPTION : header file for HLA_synteka
*
**************************************************************************/

#ifndef HLA_H_
#define HLA_H_

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string>
#include <vector>
#include <iomanip>
#include <map>
#include <algorithm>
#include <sstream>
#include <pthread.h>
#include <tr1/unordered_map>

#include "../header/bio_files.h"
#include "../header/trace_syn.h"

using namespace std;

class CHLA_SCAN;

struct IMGT
{
	string sId;
	vector<string> vsExonSeq;
	vector<string> vsExonName;
};

class CEXON_INFO
{
public:
	vector<string> vsExon;
	unsigned long ulCntExon;
	unsigned long ulCntPriorExon;
public:
	bool DefineExon(string sGene, vector<IMGT> &vIMGT);
	bool DefineExonFromFile(string m_sExonDb, string sGene, vector<IMGT> &vIMGT);
};

class CTYPE
{
public:
	bool m_bIsFiltered;

	string m_sGene;
	string m_sType;
	string m_sLev1;
	string m_sLev2;
	string m_sLev3;
	string m_sLev4;
	
	int m_nLev1;
	int m_nLev2;
	int m_nLev3;
	int m_nLev4;

	double m_dAveScore;
	double m_dAveCoverage;
	unsigned long m_ulCntUniqueRead;
	double m_dScorePerExon[20];			//score for each exon
	double m_dCoveragePerExon[20];

	vector<unsigned long> m_vulReadIdx[20];
	vector<unsigned long> m_vulCntReadPerPos[20];
	vector<unsigned long> m_vulDepthPerPos[20];
	map<unsigned long, unsigned long> m_hsRead[20];
public:
	bool CalcRead(unsigned long ulReadIdx, int nExonIdx, int nSPos, int nMPos, int nEPos);
	
	bool CalcScorePerExon(vector<IMGT> &vIMGT, unsigned long ulTypeIdx, double dScoreConstant, unsigned long ulExtraLen);
	bool Init(IMGT Imgt);
public:
	//CalcScorePerExon
	double CalcScore(const unsigned long ulLenZero, const double dScoreConstant);
	bool FilterUsingScore(CEXON_INFO info, double dScoreCutoff);






	bool OutputType(CEXON_INFO &info);
};

inline bool CompareSeqName(CTYPE a, CTYPE b){        return a.m_nLev1 < b.m_nLev1;         }
inline bool CompareScore(CTYPE a, CTYPE b){ 		return a.m_dAveScore < b.m_dAveScore;	}
inline bool CompareCoverage(CTYPE a, CTYPE b){        return a.m_dAveCoverage > b.m_dAveCoverage;       }
//line bool CompareAveCoverage(CTYPE a, CTYPE b){		return a.dCoverage > b.dCoverage;		}
inline bool CompareUniqueRead(CTYPE a, CTYPE b){        return a.m_ulCntUniqueRead > b.m_ulCntUniqueRead;       }


struct MAPPING_THREAD
{
	CHLA_SCAN *HLA_SCAN;
	string sText;
	unsigned long ulTypeIdx;
	unsigned long ulThreadIdx;
};

class CHLA_SCAN
{
public:
	bool m_bIsDebug;
	unsigned long m_ulCntThread;
	unsigned long m_ulLenReadCutoff;
	unsigned long m_ulStatus;		//1:bam, 2:fastq1, 3:fastq1,fastq2
	double m_dScoreCutoff;
	double m_dScoreConstant;
	string m_sGene;
	unsigned long m_ulVersion;
	string m_sBamFile;
	string m_sFastq1;
	string m_sFastq2;
	string m_sSeqDb;
	string m_sRangeDb;
	string m_sExonDb;
	string m_sChr;
	
	map<string, char> m_hRead;
	vector<string> m_vsRead;
	vector<CTYPE> m_vType;
	vector<IMGT> m_vIMGT;
public:
	//main function
	bool HaploScan();	

	bool CheckParameter();		//check parameter
	bool ExtractRead(string sBamFile, unsigned long ulVersion, vector<string> &vsRead);	//extract reads from bam
	bool GetReadFromFastq(string sFastq, vector<string> &vsRead);				//get reads from fastq
	bool OutputAllType(const string sSubject, vector<CTYPE> &vType, CEXON_INFO info);	//output type

	//Mapping
	bool ReadSeqDb(string sSeqDb, string sGene, vector<IMGT> &vIMGT);
	
	//alignment
	bool Mapping(vector<string> &vsRead, vector<IMGT> &vIMGT);

	bool DetermineType(CEXON_INFO info, vector<CTYPE> vType, vector<IMGT> &m_vIMGT);

	bool ResolvePhase(vector<CTYPE> &vInput, vector<CTYPE> &vOutput, CEXON_INFO info);
	bool ResolvePhaseLowFrq(vector<CTYPE> &vFinalType, vector<CTYPE> &vTypeLowFrqCand, vector<CTYPE> &vFinalLowFrqType, CEXON_INFO info);

	//determine hla type
	bool DetermineHlaType(vector<CTYPE> &vInput, vector<CTYPE> &vOutput, CEXON_INFO info);

	//report
	bool Report(vector<CTYPE> &vType, vector<CTYPE> &vLowType, CEXON_INFO info);

private:
	//ExtractRead
	bool GetPositionFromFile(string m_sRangeDb, vector<string> &vsContig, vector<unsigned long> &vulSPos, vector<unsigned long> &vulEPos);
	bool GetPosition(string sSeqDb, unsigned long ulVersion, vector<unsigned long> &vulSPos, vector<unsigned long> &vulEPos);
	bool GetEtcPosition(unsigned long ulVersion, unsigned long ulSPos, vector<unsigned long> &vulSPos, vector<unsigned long> &vulEPos);

	bool GetRead(bamFile &finBam, bam_header_t *header, bam_index_t *idx, string sChr, vector<string> &vsRead, 
				uint32_t nChr, unsigned long ulSPos, unsigned long ulEPos);
	bool GetReadHla(bamFile &finBam, bam_header_t *header, bam_index_t *idx, string sChr, vector<string> &vsRead, uint32_t nChr);
	uint32_t ConvertChrToTid(string sChr, bam_header_t *header);
	int ExtractReadInBound(bamFile &finBam, bam_header_t *header, uint32_t &nBlockLen, uint32_t *nMetaData, uint8_t *pcName,
		uint32_t *pnCigar, uint8_t *pcSeq, uint8_t *pcQual, string sChr, unsigned long ulSPos, unsigned long ulEPos);
	int ExtractReadInHlaBound(bamFile &finBam, bam_header_t *header, uint32_t &nBlockLen, uint32_t *nMetaData, uint8_t *pcName,
		uint32_t *pnCigar, uint8_t *pcSeq, uint8_t *pcQual);

	
	bool DecodeSequence(string &sDecodeSeq, string &sDecodeQual, uint32_t nSeqLen, uint8_t *pcSeq, uint8_t *pcQual);

	//alignment
	bool MakeSA(string sText, vector<string> &vsSA);
	int SearchSA(string sPat, vector<string> &vsSA);
	static void *Mapping_helper(void *object)
	{
		MAPPING_THREAD *my = (MAPPING_THREAD*)object;
		my->HLA_SCAN->AlignPattern(my->sText, my->ulTypeIdx, my->ulThreadIdx);
		return (void*)0;
	}
	void* AlignPattern(string sText, unsigned long ulTypeIdx, unsigned long ulThreadIdx);

	//Determine type
	bool RemoveDupType(vector<CTYPE> &vType, vector<CTYPE> &vType1, CEXON_INFO info);
	bool FilterLowLev2(vector<CTYPE> &Input, vector<CTYPE> &Output, unsigned long ulCntLev1Group, CEXON_INFO info);
	bool FilterLowFrqType(vector<CTYPE> &vType, vector<CTYPE> &vCand, vector<CTYPE> &vCandLowFrq);
	CTYPE GetHighFrqTypeForLev1Group(vector<CTYPE> &vType);

	//resolve phase
	bool CalcUniqueRead(unsigned long ulIdx, vector<CTYPE> &vInput, CEXON_INFO info);
	bool CalcUniqueReadOtherGroup(unsigned long ulIdx, vector<CTYPE> &vInput, CEXON_INFO info);
	bool CalcUniqueReadLowFrq(CTYPE &type, vector<CTYPE> &vType, vector<CTYPE> &vTypeLowFrq, CEXON_INFO info);

};

struct BAM_INFO
{
	string sBamPath;
	string sType;
	string sGene;
	string sId;
};

class VISUAL
{
private:
	CFA_FILE m_FaFile;


	vector<BAM_INFO> vBam;
	string m_sRefFile;

	vector<string> vsBedExon;
	vector<string> vsBedChr;
	vector<unsigned long> vulBedSPos;
	vector<unsigned long> vulBedEPos;

	unsigned long m_ulCntCase;
	unsigned long m_ulCntControl;

	unsigned long ulA[50][5000];
	unsigned long ulC[50][5000];
	unsigned long ulG[50][5000];
	unsigned long ulT[50][5000];
	unsigned long ulD[50][5000];

	vector<string> m_vsSeq[50];
	unsigned long m_ulCntRef;


public:
	bool Visual(string sBamPath, string sBamPath2, string sRefFile, string sGene, string sBound);
	bool CalcConsensus(CBAM_FILE &BAM_FILE);
	char HighBase(int Tid, int nPos);
};

struct EXON
{
	double dCoverage;
	int nIdx;
};


class OUTPUT
{
public :
	string m_sGene;
	string m_sSeqName;				//A*01:01:01:01
	CEXON_INFO m_info;					//exon info

	vector<unsigned long> m_vulCntReadPerPos[200];	//for read distribution
	double m_dScorePerExon[200];			//score for each exon
	double m_dAveScore;
	vector<unsigned long> m_vulDepthPerPos[200];	//for coverage
	double m_dCoveragePerExon[200];
	double m_dAveCoverage;

	
	string m_sLev1;
	string m_sLev2;
	string m_sLev3;
	string m_sLev4;

	map<string, unsigned long> m_hsRead[200];	//for phasing check
	vector<string> m_vsRead[200];
	unsigned long m_ulCntUniqueRead;

	bool m_bIsFiltered;
public :
	bool InitVariable();
	bool CalcCntReadPerPos(CBAM_FILE &BAM_FILE);
	
	bool CalcScorePerExon(const double dScoreConstant, unsigned long ulExtraLen);
	double CalcScore(const unsigned long ulLenZero, const double dScoreConstant);

	bool PrepareOutput(string sSeqName);
	bool SelectHighAllele(double dScoreCutoff);
	bool OutputAllele(unsigned long ulStatus);
	bool OutputAlleleInfo();

	bool SelectHighAllele2(unsigned long ulExon);	
};




bool RemoveDupAlleles(vector<OUTPUT> &vOUTPUT, vector<OUTPUT> &vOUT2);
bool SecondFilterInLev1(vector<OUTPUT> &Input, vector<OUTPUT> &Output, unsigned long ulCntLev1Group);

bool FilterLowAllele(vector<OUTPUT> &vInput, vector<OUTPUT> &vOUTCand, vector<OUTPUT> &vOUTLowFrq);
bool ResolvePhase(vector<OUTPUT> &vInput, vector<OUTPUT> &vOUTFinal);
bool ResolvePhaseLowFrq(vector<OUTPUT> &vOUTFinal, vector<OUTPUT> &vOUTLowFrq, vector<OUTPUT> &vOUTFinalLowFrq);
bool CalcUniqueRead(unsigned long ulIdx, vector<OUTPUT> &vInput);
bool CalcUniqueReadLowFrq(OUTPUT &allele, vector<OUTPUT> &vInput, vector<OUTPUT> &vOUTFinalLowFrq);
bool CalcUniqueReadOtherGroup(unsigned long ulIdx, vector<OUTPUT> &vInput);
bool CalcUniqueReadOtherGroupLev2(unsigned long ulIdx, vector<OUTPUT> &vInput);

bool DetermineFinalAllele(vector<OUTPUT> &vOUTLastFinal, vector<OUTPUT> &vOUTFinal);
bool Report(vector<OUTPUT> &vFinal, vector<OUTPUT> &vLowFrq, unsigned long ulCntAlleles, string sGene);

OUTPUT GetHighFrequencyAlleleForLev1Group(vector<OUTPUT> &vOut);

vector<string> SplitString(string str, char Delimiter);

#endif





