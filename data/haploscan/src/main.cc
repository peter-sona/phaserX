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
*  FILE NAME : main.cc
*  LAST MODIFIED DATE : 2016-03-23
*
*  AUTHOR : Sunho Lee
*  E-MAIL : shlee@syntekabio.com
*
*  DESCRIPTION : source file for HLA_synteka
*
**************************************************************************/



#include  <stdio.h>
#include  <string.h>
#include  <stdlib.h>
#include  <iomanip>
#include <getopt.h>


#include "../header/bio_files.h"
#include "../header/trace_syn.h"

#include "./hla.h"

using namespace std;

int parse_opt(const int argc, char **argv, unsigned long &ulStatus, double &dScoreCutoff, double &dScoreConstant,
		string &sGene, string &sBamFile, string &sFastq1, string &sFastq2, string &sSeqDb, string &sRangeDb, string &sExonDb, unsigned long &ulVersion,
		unsigned long &ulCntThread, unsigned long &ulLenReadCutoff, bool &bIsDebug);

bool manual()
{
	cout << "================================= HAPLOscan v1.0.0 manual =============================" << endl;
	cout << "1. Commands" << endl;
	cout <<	"  (1) HAPLO typing (input : bam file)" << endl;
	cout << "     ./HAPLOscan -b [bam] -d [Haplotype DB] -a [Range DB] -x [Exon DB]" << endl;
	cout << "  (2) HAPLO typing (input : fastq files)" << endl;
	cout << "     ./HAPLOscan -l [fastq] (-r [fastq2]) -d [Haplotype DB] -a [Range DB] -x [Exon DB]" << endl;
//	cout << "  (3) Visualization" << endl;
//	cout << "     ./HAPLOscan -v [input_path_case] [input_path_control] [reference file] [gene] [boundary file]" << endl;
	cout << endl;
	cout << "2. Options" << endl;
    cout << "   (1) Range File	-a,	--range	[string], default=''"	<< endl;
    cout << "   (2) Exon File	-x,	--exon	[string], default=''"	<< endl;
    cout << "   (3) Gene List	-g,	--gene 	[string], default=''"	<< endl;
	cout << "   (4) # of threads	-t,	--threads 	[int], default=1"	<< endl;
    cout << "   (5) HG Version	--hg	[int], default=38"	<< endl;
	cout << "   (6) Score Cutoff	--score-cutoff 	[int], default=50"	<< endl;
	cout << "   (7) Score Constant	--score-const	[int], default=30"	<< endl;
	cout << "   (8) Read Cutoff	--read-cutoff	[int], default=90"	<< endl;
	cout << "   (9) debug mode	--debug	[Void], default=NULL"	<< endl;
	cout << "======================================================================================" << endl;

	return false;
}
bool version()
{
	cout<<"================================= HAPLOscan_v1.0.0 ================================="<<endl;
	cout<<"Copyright(c) 2024-2025 Syntekabio, inc, Yuseong-Gu, Daejeon, Korea."<<endl;
	cout<<"All rights are reserved."<<endl;
	cout<<"developed by Koo Ji Wan (kjwan@syntekabio.com)"<<endl;
	cout<<"===================================================================================="<<endl;

	return false;
}

int main(int argc, char **argv)
{
	bool bIsDebug = false;
	unsigned long ulStatus = 0;
	double dScoreCutoff = 50;			//50
	double dScoreConstant = 30;			//30
	unsigned long ulLenReadCutoff = 90; //90
	
	string sGene = "";
	string sBamFile = "";
	string sFastq1 = "";
	string sFastq2 = "";
	string sSeqDb = "";
	string sRangeDb = "";
	string sExonDb = "";

	unsigned long ulVersion = 0;
	unsigned long ulCntThread = 1;

	try
	{
		parse_opt(argc, argv, ulStatus, dScoreCutoff, dScoreConstant, sGene, sBamFile, sFastq1, sFastq2, sSeqDb, sRangeDb, sExonDb, ulVersion, ulCntThread, ulLenReadCutoff, bIsDebug);

		if(ulStatus == 0)
		{	
			throw std::logic_error("command args not found");
			exit(EXIT_FAILURE);
		}	
		else if(ulStatus == 4)	
		{
			manual();
			exit(EXIT_SUCCESS);
		}
		else if(ulStatus == 5)
		{
			version();
			exit(EXIT_SUCCESS);
		}
		else if(ulVersion == 0 && ulStatus == 1)
		{
			throw std::logic_error("Version is necessary");
		}

		CHLA_SCAN HLA_SCAN;
		HLA_SCAN.m_ulStatus = ulStatus;
		HLA_SCAN.m_dScoreCutoff = dScoreCutoff;
		HLA_SCAN.m_dScoreConstant = dScoreConstant;
		HLA_SCAN.m_sGene = sGene;
		HLA_SCAN.m_sBamFile = sBamFile;
		HLA_SCAN.m_sFastq1 = sFastq1;
		HLA_SCAN.m_sFastq2 = sFastq2;
		HLA_SCAN.m_sSeqDb = sSeqDb;
		HLA_SCAN.m_sRangeDb = sRangeDb;
		HLA_SCAN.m_sExonDb = sExonDb;
		HLA_SCAN.m_ulVersion = ulVersion;
		HLA_SCAN.m_ulCntThread = ulCntThread;
		HLA_SCAN.m_ulLenReadCutoff = ulLenReadCutoff;
		HLA_SCAN.m_bIsDebug = bIsDebug;

		HLA_SCAN.HaploScan();	//main function

	}
	catch (std::logic_error const& s)
	{
		cout << s.what() << endl;
		exit(EXIT_FAILURE);
	}
	catch (bad_alloc &ba)
	{
		cout << ba.what() << endl;
		exit(EXIT_FAILURE);
	}
	catch (...)
	{
		cout << "ERROR: Unexpected Exception" << endl;
		exit(EXIT_FAILURE);
	}

	return EXIT_SUCCESS;
}

//241104 updated parse by jwkoo
int parse_opt(const int argc, char **argv, unsigned long &ulStatus, double &dScoreCutoff, double &dScoreConstant,
		string &sGene, string &sBamFile, string &sFastq1, string &sFastq2, string &sSeqDb, string & sRangeDb, string &sExonDb, 
		unsigned long &ulVersion, unsigned long &ulCntThread, unsigned long &ulLenReadCutoff, bool &bIsDebug)
{
	bool bBamOption = false;
	bool bLfastqOption = false;
	bool bRfastqOption = false;
	bool bDbOption = false;
	bool bRangeOption = false;
	bool bExonOption = false;
	bool bGeneOption = false;
	bool bHgOption = false;
	bool bHelpOption = false;
	bool bVersionOption = false;

	struct option long_options[] = 
	{
		{"bam", required_argument, 0, 'b'},
		{"gene", required_argument, 0, 'g'},
		{"db", required_argument, 0, 'd'},
		{"range", required_argument, 0, 'a'},
		{"exon", required_argument, 0, 'x'},
		{"threads",	required_argument, 0, 't'},
		{"fastq1", required_argument, 0, 'l'},
		{"fastq2", required_argument, 0, 'r'},
		{"hg", required_argument, 0, 0},
		{"score-cutoff", required_argument, 0, 0},
		{"score-const", required_argument, 0, 0},
		{"read-cutoff", required_argument, 0, 0},
		{"debug", no_argument, 0, 0},
		{"help", no_argument, 0, 'h'},
		{"version", no_argument, 0, 'v'},
		{0, 0, 0, 0},
	};

	int opt;
	int option_index = 0;
	while ((opt = getopt_long(argc, argv, "hvb:l:r:g:d:a:x:t:", long_options, &option_index)) != -1){
		char *pcEnd;

		// short options process
		if(opt=='h'){
			ulStatus = 4;
			bHelpOption = true;
		}
		else if(opt=='v'){
			ulStatus = 5;
			bVersionOption = true;
		}
		if(opt=='b'){
			bBamOption = true;
			sBamFile = optarg;
		}
		else if(opt=='l'){
			bLfastqOption = true;
			sFastq1 = optarg;
		}
		else if(opt=='r'){
			bRfastqOption = true;
			sFastq2 = optarg;
		}
		else if(opt=='g'){
			bGeneOption = true;
			sGene = optarg;
		}
		else if(opt=='d'){
			bDbOption = true;
			sSeqDb = optarg;
		}
		else if(opt=='a'){
			bRangeOption = true;
			sRangeDb = optarg;
		}
		else if(opt=='x'){
			bExonOption = true;
			sExonDb = optarg;
		}
		else if(opt=='t'){
			ulCntThread = strtol(optarg, &pcEnd, 10);
		}
		
		// long options process
		else if(opt==0){
			if(strcmp(long_options[option_index].name, "help") == 0){
				ulStatus = 4;
			}
			else if(strcmp(long_options[option_index].name, "version") == 0){
				ulStatus = 5;
			}
			else if(strcmp(long_options[option_index].name, "debug") == 0){
				bIsDebug = true;
			}
			else if(strcmp(long_options[option_index].name, "bam") == 0){
				bBamOption = true;
				sBamFile = optarg;
			}
			else if(strcmp(long_options[option_index].name, "fastq1") == 0){
				bLfastqOption = true;
				sFastq1 = optarg;
			}
			else if(strcmp(long_options[option_index].name, "fastq2") == 0){
				bRfastqOption = true;
				sFastq2 = optarg;
			}
			else if(strcmp(long_options[option_index].name, "gene") == 0){
				bGeneOption = true;
				sGene = optarg;
			}
			else if(strcmp(long_options[option_index].name, "db") == 0){
				bDbOption = true;
				sSeqDb = optarg;
			}
			else if(strcmp(long_options[option_index].name, "range") == 0){
				bRangeOption = true;
				sRangeDb = optarg;
			}
			else if(strcmp(long_options[option_index].name, "exon") == 0){
				bExonOption = true;
				sExonDb = optarg;
			}
			else if(strcmp(long_options[option_index].name, "hg") == 0){
				bHgOption = true;
				ulVersion = strtol(optarg, &pcEnd, 10);
			}
			else if(strcmp(long_options[option_index].name, "score-cutoff") == 0){
				dScoreCutoff = strtod(optarg, &pcEnd);
			}
			else if(strcmp(long_options[option_index].name, "score-const") == 0){
				dScoreConstant = strtod(optarg, &pcEnd);
			}
			else if(strcmp(long_options[option_index].name, "read-cutoff") == 0){
				ulLenReadCutoff = strtol(optarg, &pcEnd, 10);
			}
			else if(strcmp(long_options[option_index].name, "threads") == 0){
				ulCntThread = strtol(optarg, &pcEnd, 10);
			}
		}
		// unknown options
		else if (opt==-1) {
			cout << "Unknown option in HAPLOscan!" << endl;
			return true;
		}
	}

	// check options
	if(bHelpOption || bVersionOption){
		return true;
	}
	else if(!bBamOption && !bLfastqOption){
		cout << "Input File(Bam or Fastq) is necessary" << endl;
		return true;
	}		
	else if(bBamOption)
	{
		if(bLfastqOption){
			cout << "Fastq is not necessary in bam process" << endl;
			return true;
		}
		if(!bDbOption)	
		{
			cout << "Haplotype DB is necessary" << endl;
			return true;
		}
		if(!bRangeOption)	
		{
			cout << "Range DB is necessary" << endl;
			return true;
		}
		if(!bExonOption)	
		{
			cout << "Exon DB is necessary" << endl;
			return true;
		}
		if(!bHgOption)
		{
			cout << "Reference Version of Bam is necessary" << endl;
			return true;
		}
		if(!bGeneOption)
		{
			cout << "Gene name is necessary" << endl;
			return true;
		}
		ulStatus = 1;
	}
	else if(bLfastqOption)
	{
		if(bBamOption){
			cout << "BAM is not necessary in fastq process" << endl;
			return true;
		}
			
		if(!bDbOption)	
		{
			cout << "Haplotype DB is necessary" << endl;
			return true;
		}
	
		if(bRfastqOption){
			ulStatus = 3;
		}
		else{
			ulStatus = 2;
		}		
	}

	return false;
}












