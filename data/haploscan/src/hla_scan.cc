/**************************************************************************
*
*       Syntekabio, inc.
*
*  Copyright(c) 2018 Syntekabio, inc., 187, Techro 2-Gil, 
*  Yuseong-Gu, Daejeon, Korea.
*  All rights are reserved. No part of this work covered by the copyright
*  may be reproduced, stored in retrieval systems, in any form or by any
*  means, electronics, mechanical, photocopying, recording or otherwise,
*  without the prior permission of Syntekabio.
*
*  FILE NAME : hla_scan.cc
*  LAST MODIFIED DATE : 2018-01-17
*
*  AUTHOR : Sunho Lee
*  E-MAIL : shlee@syntekabio.com
*
*  DESCRIPTION : source file for HLA_synteka
*
**************************************************************************/


#include "./hla.h"






bool CHLA_SCAN::HaploScan()
{
	if(m_ulCntThread > 32)	m_ulCntThread = 32;
	if(m_bIsDebug)		cout << "##HAPLOscan main function" << endl;
	
	//Check parameter
	CheckParameter();

	if(m_bIsDebug)		cout << "DONE: check parameter" << endl;
	

	//Get Reads with genes

    // cout << "m_ulStatus : " << m_ulStatus << endl;

	if(m_ulStatus == 1)
	{
		ExtractRead(m_sBamFile, m_ulVersion, m_vsRead);
	}
	else if(m_ulStatus == 2)
	{
		GetReadFromFastq(m_sFastq1, m_vsRead);
	}
	else if(m_ulStatus == 3)
	{
		GetReadFromFastq(m_sFastq1, m_vsRead);
		GetReadFromFastq(m_sFastq2, m_vsRead);
	}


	if(m_bIsDebug)		cout << "DONE: Extract Reads" << endl;
	// cout << "vsRead.size  : " << m_vsRead.size() << endl;
	
	//Read IMGT
    
	ReadSeqDb(m_sSeqDb, m_sGene, m_vIMGT);
	
    // cout <<"m_vIMGT.size" << m_vIMGT.size() << endl;
    // cout <<"m_vIMGT.capa" << m_vIMGT.capacity() << endl;

    //cout << "insOF_vIMGT : ";
    //vector<int>::iterator iter;
    //for(iter = m_vIMGT.begin(); iter!=m_vIMGT.end(); iter++){
    //  cout << *iter << " ";
    //}
    //cout << endl << endl;



	if(m_bIsDebug)		cout << "DONE: Read Seq DB" << endl;

	//mapping
	for(unsigned long i=0; i<m_vIMGT.size(); i++)		
	{
		CTYPE tempType;
		m_vType.push_back(tempType);
		m_vType[i].Init(m_vIMGT[i]);		//Init type
	}
	
	if(m_vsRead.size() < 32)		
	{
		cout << "ERROR: # of reads is not enough to determine types." << endl;
		cout << "# of reads: " << m_vsRead.size() << endl; 
		return true;
	}

	Mapping(m_vsRead, m_vIMGT);	
	if(m_bIsDebug)		cout << "DONE: Mapping" << endl;


	//Get major exon info per a gene
	CEXON_INFO info;
	// if(info.DefineExon(m_sGene, m_vIMGT))
	if(info.DefineExonFromFile(m_sExonDb, m_sGene, m_vIMGT))
	{
		cout << m_sGene << endl;
		throw std::logic_error("ERROR: wrong gene name");
	}

	if(m_bIsDebug)		cout << "DONE: Get gene info" << endl;


	//determination of HLA-type
	DetermineType(info, m_vType, m_vIMGT);
	

	if(m_bIsDebug)		cout << "DONE: Determine type" << endl;



	return false;
}





bool CHLA_SCAN::CheckParameter()
{
	if(m_ulStatus == 1)	//bam input
	{
		if(m_sSeqDb == "")	throw std::logic_error("Haplotype DB is necessary");	
		if(m_sExonDb == "")	throw std::logic_error("Exon DB is necessary");	
		if(m_sBamFile == "")	throw std::logic_error("Bam file is necessary");
		if(m_ulVersion != 37 && m_ulVersion != 38)	
		{
			throw std::logic_error("Reference version is not correct");
		}
	}
	else if(m_ulStatus == 2)	//single fastq input
	{
		if(m_sSeqDb == "")	throw std::logic_error("HLA DB is necessary");	
		if(m_sFastq1 == "")	throw std::logic_error("Fastq file is necessary");

	}
	else if(m_ulStatus == 3)	//paired fastq input
	{
		if(m_sSeqDb == "")	throw std::logic_error("HLA DB is necessary");	
		if(m_sFastq1 == "" || m_sFastq2 == "")	throw std::logic_error("Paired fastq file is necessary");
	}

	return false;
}


vector<string> SplitString(string str, char Delimiter){
	istringstream iss(str);             
    string buffer;                      
 
    vector<string> result;
 
    while (getline(iss, buffer, Delimiter)) {
        result.push_back(buffer);
    }
 
    return result;
}

