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
*  FILE NAME : determine_type.cc
*  LAST MODIFIED DATE : 2018-01-23
*
*  AUTHOR : Sunho Lee
*  E-MAIL : shlee@syntekabio.com
*
*  DESCRIPTION : source file for HLA_synteka
*
**************************************************************************/


#include "./hla.h"

bool CHLA_SCAN::DetermineType(CEXON_INFO info, vector<CTYPE> vType, vector<IMGT> &vIMGT)
{

	//1st filtering using score & coverage
	vector<CTYPE> vType0;
	for(unsigned long i=0; i<vIMGT.size(); i++)
	{
		//Calculate score & coverage per each type
		vType[i].CalcScorePerExon(vIMGT, i, m_dScoreConstant, 30);		//calc score per each exon
		//filtering
		if(!vType[i].FilterUsingScore(info, m_dScoreCutoff))		vType0.push_back(vType[i]);
	}
	if(m_bIsDebug)	OutputAllType("ALL Types", vType, info);



	//Raking for types
	sort(vType0.begin(), vType0.end(), CompareSeqName);
	stable_sort(vType0.begin(), vType0.end(), CompareCoverage);
	stable_sort(vType0.begin(), vType0.end(), CompareScore);
	
	if(m_bIsDebug)	OutputAllType("Types after filtering using score&coverage", vType0, info);
	if(m_bIsDebug)	cout << endl;

	//2st filtering using removing duplicate types
	vector<CTYPE> vType1;
	RemoveDupType(vType0, vType1, info);


	if(m_bIsDebug)	OutputAllType("Type after filtering using removing duplicated type", vType1, info);
	if(m_bIsDebug)	cout << endl;

	
	//grouping using lev1
	// vector<CTYPE> vTypeGroupLev1[100];
	vector<CTYPE> vTypeGroupLev1[300];
	unsigned long ulCntLev1Group = 0;
	for(unsigned long i=0; i<vType1.size(); i++)
	{
		unsigned long j = 0;
		for(j=0; j<ulCntLev1Group; j++)
		{
			if(vTypeGroupLev1[j][0].m_nLev1 == vType1[i].m_nLev1)		break;
		}
		vTypeGroupLev1[j].push_back(vType1[i]);
        // cout << "vTypeGroupLev1[j].msType :: " << vTypeGroupLev1[j][0].m_nLev1 << endl;
		if(j == ulCntLev1Group || ulCntLev1Group == 0)			ulCntLev1Group++;
	}
	if(m_bIsDebug)
	{
		for(unsigned long i=0; i<ulCntLev1Group; i++)	OutputAllType("Group Lev1" , vTypeGroupLev1[i], info);
		cout << endl;
	}


	//3st filtering using lev2 type
	vector<CTYPE> vTypeLev1[100];
	unsigned long ulCntLev1 = 0;
	for(unsigned long i=0; i<ulCntLev1Group; i++)
	{
		if(!FilterLowLev2(vTypeGroupLev1[i], vTypeLev1[ulCntLev1], ulCntLev1Group, info))	ulCntLev1++;
	}
	if(m_bIsDebug)
	{
		for(unsigned long i=0; i<ulCntLev1; i++)	OutputAllType("Group Lev1 after filtering" , vTypeLev1[i], info);
		cout << endl;
	}

	//determine lev1 group
	vector<CTYPE> vTypeCand;
	vector<CTYPE> vTypeLowFrqCand;

	if(ulCntLev1 == 2)
	{
		for(unsigned long i=0; i<ulCntLev1; i++)	FilterLowFrqType(vTypeLev1[i], vTypeCand, vTypeLowFrqCand);
	}
	else if(ulCntLev1 > 2)
	{
		vector<CTYPE> vTopType;
		for(unsigned long i=0; i<ulCntLev1; i++)
		{
			CTYPE HighType = GetHighFrqTypeForLev1Group(vTypeLev1[i]);
			if(HighType.m_nLev1 < 100)	vTopType.push_back(HighType);
		}

		sort(vTopType.begin(), vTopType.end(), CompareScore);
		ulCntLev1 = vTopType.size();
		vector<CTYPE> vTempCand;
		vector<CTYPE> vTempOut;
		for(unsigned long i=0; i<min(ulCntLev1, (unsigned long)4); i++)
		{
			if(i >= 2 && vTopType[i].m_dAveScore > vTopType[0].m_dAveScore*2)	break;
			vTempCand.push_back(vTopType[i]);
		}
		ResolvePhase(vTempCand, vTempOut, info);	//determine Lev1 group
		vector<unsigned long> vulLev1Group;
		if(vTempOut.size() > 0)		vulLev1Group.push_back((unsigned long)vTempOut[0].m_nLev1);
		
		if(vTempOut.size() >= 2)	vulLev1Group.push_back((unsigned long)vTempOut[1].m_nLev1);
		for(unsigned long i=0; i<ulCntLev1; i++)
		{
			bool bIsSelectedLev1 = false;
			for(unsigned long j=0; j<vulLev1Group.size(); j++)
			{
				if(vulLev1Group[j] == (unsigned long)vTypeLev1[i][0].m_nLev1)		bIsSelectedLev1 = true;
			}
			if(bIsSelectedLev1 == true)	FilterLowFrqType(vTypeLev1[i], vTypeCand, vTypeLowFrqCand);
		}	
	}


	//count Lev1 group
	vector<CTYPE> vCountType[100];
	ulCntLev1Group = 0;
	int nLev1Idx = 0;
	for(unsigned long i=0; i<vTypeCand.size(); i++)
	{
		//check same Lev1 group
		unsigned long j=0;
		for(j=0; j<ulCntLev1Group; j++)
		{
			if(vCountType[j][0].m_nLev1 == vTypeCand[i].m_nLev1)	break;
		}
		vCountType[j].push_back(vTypeCand[i]);
		nLev1Idx = vTypeCand[i].m_nLev1;
		if(ulCntLev1Group == 0 || j == ulCntLev1Group)		ulCntLev1Group++;
	}

	//determine types when Lev1 group is one
	if(ulCntLev1 == 1 || ulCntLev1Group == 1)
	{
		int nGroupIdx = 0;
		if(ulCntLev1Group == 1)
		{
			vTypeCand.erase(vTypeCand.begin(), vTypeCand.end());
			vTypeLowFrqCand.erase(vTypeLowFrqCand.begin(), vTypeLowFrqCand.end());

			for(unsigned long i=0; i<ulCntLev1; i++)
			{
				if(nLev1Idx == vTypeLev1[i][0].m_nLev1)
				{
					nGroupIdx = i;
					break;
				}
			}
		}

		//Divide into Lev2 Groups
		vector<CTYPE> vTypeLev2[100];
		unsigned long ulCntLev2 = 0;
		for(unsigned long i=0; i<vTypeLev1[nGroupIdx].size(); i++)
		{
			//check same lev2 group
			unsigned long j =0;
			for(j=0; j<ulCntLev2; j++)
			{
				if(vTypeLev2[j][0].m_nLev2 == vTypeLev1[nGroupIdx][i].m_nLev2)	break;
			}

			vTypeLev2[j].push_back(vTypeLev1[nGroupIdx][i]);

			if(ulCntLev2 == 0 || j == ulCntLev2)	ulCntLev2++;
		}

		for(unsigned long i=0; i<ulCntLev2; i++)
		{
			FilterLowFrqType(vTypeLev2[i], vTypeCand, vTypeLowFrqCand);
		}
	}

	if(m_bIsDebug)	OutputAllType("Candidate type" , vTypeCand, info);
	if(m_bIsDebug)	cout << endl;
	if(m_bIsDebug)	OutputAllType("Low Frq Candidate type" , vTypeLowFrqCand, info);
	if(m_bIsDebug)	cout << endl;

	//final resolve phase
	vector<CTYPE> vFinalType;
	vector<CTYPE> vFinalLowFrqType;
	ResolvePhase(vTypeCand, vFinalType, info);
	ResolvePhaseLowFrq(vFinalType, vTypeLowFrqCand, vFinalLowFrqType, info);

	stable_sort(vFinalType.begin(), vFinalType.end(), CompareScore);
	stable_sort(vFinalLowFrqType.begin(), vFinalLowFrqType.end(), CompareScore);

	if(m_bIsDebug)	OutputAllType("Gene type after phase" , vFinalType, info);
	if(m_bIsDebug)	cout << endl;
	if(m_bIsDebug)	OutputAllType("Low Frq gene type after phase" , vFinalLowFrqType, info);
	if(m_bIsDebug)	cout << endl;

	//determine HLA type
	vector<CTYPE> vHLAType;
	DetermineHlaType(vFinalType, vHLAType, info);
	
	if(m_bIsDebug)	OutputAllType("HAPLOscan-v1.0.0" , vHLAType, info);
	if(m_bIsDebug)	cout << endl;

	Report(vHLAType, vFinalLowFrqType, info);

	return false;
}

bool CHLA_SCAN::Report(vector<CTYPE> &vType, vector<CTYPE> &vLowType, CEXON_INFO info)
{
	time_t curr_time = time(NULL);
	struct tm *curr_tm = localtime(&curr_time);

	cout << endl << "=====================================================" << endl;
	cout << "HAPLOscan v1.0.0" << endl;
	cout << "Report created" << endl;
	cout << curr_tm->tm_year+1900 << ". " << curr_tm->tm_mon+1 << ". " << curr_tm->tm_mday << ".\t";
	cout << curr_tm->tm_hour << ":" << curr_tm->tm_min << ":" << curr_tm->tm_sec << endl;
	cout << "========================================================" << endl;
	cout << "Gene : " << m_sGene << endl;
	cout << "# of considered types : " << m_vIMGT.size() << endl;
	cout << endl << "------------ Determine-Types -----------" << endl;
	if(vType.size() == 0)		cout << "HAPLOscan cannot determine proper types" << endl;
	
	for(unsigned long i=0; i<vType.size(); i++)
	{
		cout << "[Type " << i+1 << "]\t" << vType[i].m_sType << "\t";
		char *cPtr;
		for(unsigned long j=0; j<info.vsExon.size(); j++)
		{
			string sExon = info.vsExon[j].substr(2);
			unsigned long ulExon = (unsigned long)strtol(sExon.c_str(), &cPtr, 10) - 1;

			double dAveDepth = 0;
			for(unsigned long k=0; k<m_vIMGT[0].vsExonSeq[ulExon].size(); k++)
			{
				dAveDepth += vType[i].m_vulDepthPerPos[ulExon][k];
			}

			dAveDepth /= m_vIMGT[0].vsExonSeq[ulExon].size();
			cout << info.vsExon[j] << "_" << dAveDepth << "_" << vType[i].m_dCoveragePerExon[ulExon] << "\t";
		}
		cout << endl;
	}

	return false;
}



bool CHLA_SCAN::DetermineHlaType(vector<CTYPE> &vInput, vector<CTYPE> &vOutput, CEXON_INFO info)
{
	//divide into lev1 groups
	vector<CTYPE> vTypeLev1[100];
	unsigned long ulCntLev1 = 0;
	for(unsigned long i=0; i<vInput.size(); i++)
	{
		unsigned long j=0;
		for(j=0; j<ulCntLev1; j++)
		{
			if(vTypeLev1[j][0].m_nLev1 == vInput[i].m_nLev1)	break;
		}
		vTypeLev1[j].push_back(vInput[i]);
		if(ulCntLev1 == 0 || j == ulCntLev1)	ulCntLev1++;
	}

	//determine HLA-type
	if(ulCntLev1 == 1)
	{

        
		//divide into lev2 groups
		vector<CTYPE> vTypeLev2[100];
		unsigned long ulCntLev2 = 0;
		for(unsigned long i=0; i<vTypeLev1[0].size(); i++)
		{
			unsigned long j=0;
			for(j=0; j<ulCntLev2; j++)
			{
				if(vTypeLev2[j][0].m_nLev2 == vTypeLev1[0][i].m_nLev2)	break;
			}
			vTypeLev2[j].push_back(vTypeLev1[0][i]);
			if(ulCntLev2 == 0 || j == ulCntLev2)	ulCntLev2++;
		}

		//determine HLA-type
		if(ulCntLev2 == 1)
		{
            // cout << "ulCntLev1 == 1 , and ulCntLev2 ==2 " << endl;
			//divide into lev3 groups
			vector<CTYPE> vTypeLev3[100];
			unsigned long ulCntLev3 = 0;
			for(unsigned long i=0; i<vTypeLev2[0].size(); i++)
			{
                // cout << vTypeLev2[0][i].m_sType << endl;
				unsigned long j=0;
				for(j=0; j<ulCntLev3; j++)
				{
					if(vTypeLev3[j][0].m_nLev3 == vTypeLev2[0][i].m_nLev3)	break;
				}
				vTypeLev3[j].push_back(vTypeLev2[0][i]);
				if(ulCntLev3 == 0 || j == ulCntLev3)	ulCntLev3++;
			}

			//determine HLA-type
			if(ulCntLev3 == 1)
            {
                // cout << "ulCntLev1 == 1 , and ulCntLev2 ==2 and ulCntLev == 3 " << endl;
				if(vTypeLev3[0].size() == 1)	
				{
                
					vOutput.push_back(vTypeLev3[0][0]);
					vOutput.push_back(vTypeLev3[0][0]);
				}
				else
				{
					vOutput.push_back(vTypeLev3[0][0]);
					vOutput.push_back(vTypeLev3[0][1]);
				}
			}
			else
			{
				vOutput.push_back(vTypeLev3[0][0]);
				vOutput.push_back(vTypeLev3[1][0]);
			}
		}
		else
		{
			vector<CTYPE> vTemp;
			vTemp.push_back(vTypeLev2[0][0]);
			vTemp.push_back(vTypeLev2[1][0]);

			vTemp[0].m_ulCntUniqueRead = 0;
			vTemp[1].m_ulCntUniqueRead = 0;

			CalcUniqueRead(0, vTemp, info);
			CalcUniqueRead(1, vTemp, info);

			if(vTemp[1].m_ulCntUniqueRead > min((unsigned long)2, vTemp[0].m_ulCntUniqueRead-1))
			{
				vOutput.push_back(vTemp[0]);
				vOutput.push_back(vTemp[1]);
			}
			else
			{
				vOutput.push_back(vTemp[0]);
				vOutput.push_back(vTemp[0]);
			}
		}
	}
	else if(ulCntLev1 >= 2)
	{
        
        // cout << "ulCntLev1 higher than 2 " << endl;


		// for(unsigned long i=0; i<vTypeLev1[0].size(); i++)
        // {
        // cout << "vTypeLev1[0].size() " <<  i << vTypeLev1[0][i].m_sType << endl;
        // }
    
		// for(unsigned long i=0; i<vTypeLev1[1].size(); i++)
        // {
        // cout << "vTypeLev1[1].size() " << i << vTypeLev1[1][i].m_sType << endl;
        // }


		for(unsigned long i=1; i<vTypeLev1[0].size(); i++)
		{   
            // cout << "vTypeLev1[0].size :: " << i << endl;
			if(vTypeLev1[0][i].m_dAveScore < vTypeLev1[0][0].m_dAveScore*1.5
			&& vTypeLev1[0][i].m_ulCntUniqueRead > vTypeLev1[0][0].m_ulCntUniqueRead)
			{
				vOutput.push_back(vTypeLev1[0][i]);
				break;
			}
		}
        if(vOutput.size() == 0)		vOutput.push_back(vTypeLev1[0][0]);


		if(vTypeLev1[1][0].m_dAveScore < (vTypeLev1[0][0].m_dAveScore+1)*10
		|| vTypeLev1[1][0].m_dAveScore < 50)
		{
			for(unsigned long i=0; i<vTypeLev1[1].size(); i++)
			{
				if(vTypeLev1[1][i].m_dAveScore < vTypeLev1[1][0].m_dAveScore*1.5
				&& vTypeLev1[1][i].m_ulCntUniqueRead > vTypeLev1[1][0].m_ulCntUniqueRead)
				{
					vOutput.push_back(vTypeLev1[1][i]);
					break;
				}
			}
			if(vOutput.size() == 1)		vOutput.push_back(vTypeLev1[1][0]);
		}
		else 	vOutput.push_back(vOutput[0]);
	}

	return false;
}



bool CHLA_SCAN::ResolvePhaseLowFrq(vector<CTYPE> &vFinalType, vector<CTYPE> &vTypeLowFrqCand, vector<CTYPE> &vFinalLowFrqType, CEXON_INFO info)
{
	//Init
	for(unsigned long i=0; i<vTypeLowFrqCand.size(); i++)
	{
		vTypeLowFrqCand[i].m_ulCntUniqueRead = 0;
	}

	//calculate unique read for each allele
	for(unsigned long i=0; i<vTypeLowFrqCand.size(); i++)
	{
		CalcUniqueReadLowFrq(vTypeLowFrqCand[i], vFinalType, vFinalLowFrqType, info);
		if(vTypeLowFrqCand[i].m_ulCntUniqueRead == 0)	continue;
		vFinalLowFrqType.push_back(vTypeLowFrqCand[i]);
	}

	return false;
}

bool CHLA_SCAN::CalcUniqueReadLowFrq(CTYPE &type, vector<CTYPE> &vType, vector<CTYPE> &vTypeLowFrq, CEXON_INFO info)
{
	char *cPtr;
	//for each exon 
	for(unsigned long i=0; i<info.vsExon.size(); i++)
	{
		//select examine exon
		string sExon = (info.vsExon[i]).substr(2);
		unsigned long ulExon = (unsigned long)strtol(sExon.c_str(), &cPtr, 10)-1;

		//for each read
		for(unsigned long j=0; j<type.m_vulReadIdx[ulExon].size(); j++)
		{
			bool bIsUnique = true;
			unsigned long ulReadIdx = type.m_vulReadIdx[ulExon][j];
			
			//check other alleles
			for(unsigned long other=0; other<vType.size(); other++)
			{	
				//check if same alleles are exist
				map<unsigned long, unsigned long>::iterator iter;
				iter = vType[other].m_hsRead[ulExon].find(ulReadIdx);
				if(iter != vType[other].m_hsRead[ulExon].end())
				{
					bIsUnique = false;
					break;
				}

			}
			
			for(unsigned long other=0; other<vTypeLowFrq.size(); other++)
			{	
				//check if same alleles are exist
				map<unsigned long, unsigned long>::iterator iter;
				iter = vTypeLowFrq[other].m_hsRead[ulExon].find(ulReadIdx);
				if(iter != vTypeLowFrq[other].m_hsRead[ulExon].end())
				{
					bIsUnique = false;
					break;
				}

			}
			if(bIsUnique == true)		type.m_ulCntUniqueRead++;
		}
	}
	return false;
}



bool CHLA_SCAN::ResolvePhase(vector<CTYPE> &vInput, vector<CTYPE> &vOutput, CEXON_INFO info)
{
	//divide into lev1 group
	vector<CTYPE> vTypeLev1[100];
	unsigned long ulCntLev1Group = 0;
	for(unsigned long i=0; i<vInput.size(); i++)
	{
		//check same lev1 group
		unsigned long j=0;
		for(j=0; j<ulCntLev1Group; j++)
		{
			if(vTypeLev1[j][0].m_nLev1 == vInput[i].m_nLev1)	break;
		}
		vTypeLev1[j].push_back(vInput[i]);

		//new lev1 group
		if(ulCntLev1Group == 0 || j == ulCntLev1Group)		ulCntLev1Group++;
	}

	if(ulCntLev1Group == 1)
	{
		//calc # of unique reads
		for(unsigned long i=0; i<vInput.size(); i++)	vInput[i].m_ulCntUniqueRead = 0;
		for(unsigned long i=0; i<vInput.size(); i++)	CalcUniqueRead(i, vInput, info);
		stable_sort(vInput.begin(), vInput.end(), CompareUniqueRead);
	
		//cout << vInput[0].m_ulCntUniqueRead << "\t" << vInput[1].m_ulCntUniqueRead << endl;

		//store
		vOutput.push_back(vInput[0]);
		
		for(unsigned long i=1; i<vInput.size(); i++)
		{
			vector<CTYPE> vTempType;
			vTempType.push_back(vInput[0]);
			vTempType.push_back(vInput[i]);
			
			vTempType[1].m_ulCntUniqueRead = 0;
			CalcUniqueRead(1, vTempType, info);

			if(vOutput[0].m_ulCntUniqueRead < vTempType[1].m_ulCntUniqueRead){}
			else if(vTempType[1].m_ulCntUniqueRead < 6)	continue;

			vOutput.push_back(vTempType[1]);
		}
	
	}
	else
	{
		//calc # of unique reads
		vector<CTYPE> vTempType;
		for(unsigned long i=0; i<vInput.size(); i++)	vInput[i].m_ulCntUniqueRead = 0;
		for(unsigned long i=0; i<vInput.size(); i++)
		{
			CalcUniqueReadOtherGroup(i, vInput, info);
			if(vInput[i].m_ulCntUniqueRead < 5)	continue;
			vTempType.push_back(vInput[i]);
		}
		stable_sort(vTempType.begin(), vTempType.end(), CompareUniqueRead);

		//divide into lev1 group
		vector<CTYPE> vTempTypeLev1[100];
		ulCntLev1Group = 0;
		for(unsigned long i=0; i<vTempType.size(); i++)
		{
			unsigned long j=0;
			for(j=0; j<ulCntLev1Group; j++)
			{
				if(vTempTypeLev1[j][0].m_nLev1 == vTempType[i].m_nLev1)		break;
			}
			vTempTypeLev1[j].push_back(vTempType[i]);
			if(ulCntLev1Group == 0 || j == ulCntLev1Group)		ulCntLev1Group++;
		}

		//store
		if(ulCntLev1Group == 0)
		{
			stable_sort(vInput.begin(), vInput.end(), CompareScore);
			for(unsigned long i=0; i<vInput.size(); i++)
			{
				if(vInput[i].m_nLev2 < 15)		vOutput.push_back(vInput[i]);
				if(vOutput.size() > 2)		break;
			}
		}
		else
		{
			vOutput.push_back(vTempTypeLev1[0][0]);
			for(unsigned long i=1; i<ulCntLev1Group; i++)
			{
				unsigned long ulMax = 0;
				unsigned long ulIdx = 0;
				for(unsigned long j=0; j<vTempTypeLev1[i].size(); j++)
				{
					vector<CTYPE> vTemp;
					vTemp.push_back(vOutput[0]);
					vTemp.push_back(vTempTypeLev1[i][j]);
					vTemp[1].m_ulCntUniqueRead = 0;
					CalcUniqueRead(1, vTemp, info);
					
					if(vTemp[1].m_ulCntUniqueRead > ulMax)
					{
						ulMax = vTemp[1].m_ulCntUniqueRead;
						ulIdx = j;
					}
				}
				vOutput.push_back(vTempTypeLev1[i][ulIdx]);
			}
		}
	}
	return false;
}


bool CHLA_SCAN::CalcUniqueRead(unsigned long ulIdx, vector<CTYPE> &vInput, CEXON_INFO info)
{
	char *cPtr;

	for(unsigned long i=0; i<info.vsExon.size(); i++)
	{
		string sExon = info.vsExon[i].substr(2);
		unsigned long ulExon = (unsigned long)strtol(sExon.c_str(), &cPtr, 10) - 1;

		//for each read
		for(unsigned long j=0; j<vInput[ulIdx].m_vulReadIdx[ulExon].size(); j++)
		{
			bool bIsUnique = true;
			unsigned long ulReadIdx = vInput[ulIdx].m_vulReadIdx[ulExon][j];

			//check other types
			for(unsigned long k=0; k<vInput.size(); k++)
			{
				if(vInput[ulIdx].m_nLev1 == vInput[k].m_nLev1 
				&& vInput[ulIdx].m_nLev2 == vInput[k].m_nLev2)		continue;

				map<unsigned long, unsigned long>::iterator iter;
				iter = vInput[k].m_hsRead[ulExon].find(ulReadIdx);
				if(iter != vInput[k].m_hsRead[ulExon].end())
				{
					bIsUnique = false;
					break;
				}
			}
			if(bIsUnique == true)		vInput[ulIdx].m_ulCntUniqueRead++;
		}	
	}
	return false;
}

bool CHLA_SCAN::CalcUniqueReadOtherGroup(unsigned long ulIdx, vector<CTYPE> &vInput, CEXON_INFO info)
{
	char *cPtr;

	for(unsigned long i=0; i<info.vsExon.size(); i++)
	{
		string sExon = info.vsExon[i].substr(2);
		unsigned long ulExon = (unsigned long)strtol(sExon.c_str(), &cPtr, 10) - 1;

		//for each read
		for(unsigned long j=0; j<vInput[ulIdx].m_vulReadIdx[ulExon].size(); j++)
		{
			bool bIsUnique = true;
			unsigned long ulReadIdx = vInput[ulIdx].m_vulReadIdx[ulExon][j];

			//check other types
			for(unsigned long k=0; k<vInput.size(); k++)
			{
				if(vInput[ulIdx].m_nLev1 == vInput[k].m_nLev1)		continue;

				map<unsigned long, unsigned long>::iterator iter;
				iter = vInput[k].m_hsRead[ulExon].find(ulReadIdx);
				if(iter != vInput[k].m_hsRead[ulExon].end())
				{
					bIsUnique = false;
					break;
				}
			}
			if(bIsUnique == true)		vInput[ulIdx].m_ulCntUniqueRead++;
		}	
	}
	return false;
}



CTYPE CHLA_SCAN::GetHighFrqTypeForLev1Group(vector<CTYPE> &vType)
{
	CTYPE result;
	unsigned long i=0;
	for(i=0; i<vType.size(); i++)
	{
		if(vType[i].m_nLev2 < 18)	break;
	}

	if(i == vType.size())
    {
            // cout << "v == vType.size() :::: " << vType[i].m_sType << endl;
            // cout << "v == vType.size() :::: " << vType[i].m_nLev2 << endl;
    		result = vType[0];
    }
	else
    {
            // cout << "v != vType.size() :::: " << vType[i].m_sType << endl;
            // cout << "v != vType.size() :::: " << vType[i].m_nLev2 << endl;
		    result = vType[i];
    }

	return result;
}


bool CHLA_SCAN::FilterLowFrqType(vector<CTYPE> &vType, vector<CTYPE> &vCand, vector<CTYPE> &vCandLowFrq)
{
	vector<CTYPE> vTemp;
	for(unsigned long i=0; i<vType.size(); i++)
	{
		if(vCand.size() >= 1 && vType[i].m_dAveScore> (vCand[0].m_dAveScore+1)*15)	continue;

		bool bIsHigh = false;
        // cout << "vType[i].m_sLev1 " << vType[i].m_sLev1 << endl;
        // cout << "vType[i].m_sLev2 " << vType[i].m_sLev2 << endl;
		if(vType[i].m_nLev1 < 100 && vType[i].m_nLev2 == -1)	bIsHigh = true;
		if(vType[i].m_nLev1 < 100 && vType[i].m_nLev2 < 15)	bIsHigh = true;
		
		if(bIsHigh == true && vTemp.size() < 2)				vTemp.push_back(vType[i]);
		else if(bIsHigh == true && vTemp.size() >= 2)
		{
			if(vType[i].m_dAveScore <= vTemp[0].m_dAveScore*2)	vTemp.push_back(vType[i]);	
		}
		if(bIsHigh == false)						vCandLowFrq.push_back(vType[i]);

		if(vTemp.size() >= 3)	break;
	}

	//sorting with score
	stable_sort(vTemp.begin(), vTemp.end(), CompareScore);

	for(unsigned long i=0; i<vTemp.size(); i++)
	{
		if(vTemp[i].m_dAveScore <= (vTemp[0].m_dAveScore+1)*5)		vCand.push_back(vTemp[i]);
	}


	return false;
}

bool CHLA_SCAN::FilterLowLev2(vector<CTYPE> &Input, vector<CTYPE> &Output, unsigned long ulCntLev1Group, CEXON_INFO info)
{
	vector<CTYPE> vTemp[20];
	char* cPtr;

	//filtering
	if(Input.size() == 0)		return true;

	unsigned long ulLev2Rep = 100000;
	for(unsigned long i=0; i<Input.size(); i++)
	{
		if(Input[i].m_nLev2 < 15)	
		{
			ulLev2Rep = i;
			break;
		}
	}
	if(ulLev2Rep == 100000)		return true;

	//init
	for(unsigned long i=0; i<Input.size(); i++)
	{
		if(Input[i].m_dAveScore < (Input[ulLev2Rep].m_dAveScore+1)*5)		vTemp[0].push_back(Input[i]);
	}

	//filtering using minor exon
	unsigned long ulCntLoop = 1;
	for(unsigned long i=info.ulCntPriorExon; i<info.vsExon.size(); i++)
	{
		string sExon = info.vsExon[i].substr(2);
		unsigned long ulExon = (unsigned long)strtol(sExon.c_str(), &cPtr, 10) - 1;

		//check available type
		bool bIsExistType = false;
		unsigned long ulTempIdx = 0;
		double dTempScore = 0;
		double dTempCoverage = 0;
		for(unsigned long j=0; j<vTemp[ulCntLoop-1].size(); j++)
		{
			if(vTemp[ulCntLoop-1][j].m_dCoveragePerExon[ulExon] != 0 && vTemp[ulCntLoop-1][j].m_nLev2 < 15)
			{
				bIsExistType = true;
				ulTempIdx = j;
				dTempScore = vTemp[ulCntLoop-1][j].m_dAveScore;
				dTempCoverage = vTemp[ulCntLoop-1][j].m_dAveCoverage;
				break;
			}
		}

		//filtering
		for(unsigned long j=0; j<vTemp[ulCntLoop-1].size(); j++)
		{
			if(bIsExistType == false || vTemp[ulCntLoop-1][j].m_dCoveragePerExon[ulExon] != 0)
			{
				vTemp[ulCntLoop].push_back(vTemp[ulCntLoop-1][j]);
			}
			else if(ulCntLev1Group == 1 && j < ulTempIdx && vTemp[ulCntLoop-1][j].m_dAveCoverage >= dTempCoverage
				&& vTemp[ulCntLoop-1][j].m_dAveScore <= dTempScore)
			{
				vTemp[ulCntLoop].push_back(vTemp[ulCntLoop-1][j]);
			}
		}
		ulCntLoop++;
	}

	//store
	for(unsigned long i=0; i<vTemp[ulCntLoop-1].size(); i++)	Output.push_back(vTemp[ulCntLoop-1][i]);

	return false;
}

bool CHLA_SCAN::RemoveDupType(vector<CTYPE> &vType, vector<CTYPE> &vType1, CEXON_INFO info)
{
	char *pcEnd;
	for(unsigned long i=0; i<vType.size(); i++)
	{
		if(vType[i].m_nLev2 >= 15)	continue;		//filtering with low frequency type
		if(vType[i].m_bIsFiltered == true)	continue;	

		//calc unique reads
		map<unsigned long, unsigned long>::iterator iter;
		for(unsigned long j=i+1; j<vType.size(); j++)
		{
			if(vType[j].m_bIsFiltered == true)	continue;
			
			//check all exon
			bool bIsUnique = false;
			for(unsigned long k=0; k<info.vsExon.size(); k++)
			{
				//select examine enon
				unsigned long ulExon = (unsigned long)strtol(info.vsExon[k].substr(2).c_str(), &pcEnd, 10) - 1;

				for(unsigned long l=0; l<vType[j].m_vulReadIdx[ulExon].size(); l++)
				{
					unsigned long ulReadIdx = vType[j].m_vulReadIdx[ulExon][l];

					//if read is unique
					iter = vType[i].m_hsRead[ulExon].find(ulReadIdx);
					if(iter == vType[i].m_hsRead[ulExon].end())
					{
						bIsUnique = true;
						break;
					}
				}
				if(bIsUnique == true)	break;
			}
			if(bIsUnique == false)		vType[j].m_bIsFiltered = true;
		}
	}
	//store non-dup types
	for(unsigned long i=0; i<vType.size(); i++)
	{
		if(vType[i].m_bIsFiltered == true)	continue;

		if(vType[i].m_dAveScore < max(vType[0].m_dAveScore*5, 20.0))	vType1.push_back(vType[i]);
	}
	return false;
}


bool CHLA_SCAN::OutputAllType(const string sSubject, vector<CTYPE> &vType, CEXON_INFO info)
{
	cout << "====================== " << sSubject << " =======================" << endl;
	cout << "[Allele]\t[Score & Coverage]" << endl;
	for(unsigned long i=0; i<vType.size(); i++)	vType[i].OutputType(info);

	return false;
}

bool CTYPE::OutputType(CEXON_INFO &info)
{
	cout << m_sType;
	if(m_sType.size() < 8)		cout << "\t";
	if(m_sType.size() < 16)		cout << "\t";

	cout << "\t" << setprecision(4) << "AVE: " << m_dAveScore << " " << m_dAveCoverage << " (" << m_ulCntUniqueRead <<") |\t";

	char *cPtr;
	for(unsigned long i=0; i<info.vsExon.size(); i++)
	{
		//select exon
		string sExon = (info.vsExon[i]).substr(2);
		unsigned long ulExon = (unsigned long)strtol(sExon.c_str(), &cPtr, 10) - 1;
		cout << info.vsExon[i] << ": " << m_dScorePerExon[ulExon] << " " << m_dCoveragePerExon[ulExon] << "\t";
	}
	cout << endl;
	return false;
}


bool CTYPE::FilterUsingScore(CEXON_INFO info, double dScoreCutoff)
{
	unsigned long ulCntPriorExon = info.ulCntPriorExon;
	char *cPtr;

	m_dAveScore = 0;
	m_dAveCoverage = 0;

	double dCutScoreMajor = dScoreCutoff;
	double dCutScoreMinor = dScoreCutoff*2;
	double dCutCoverageMajor = 0;
	double dCutCoverageMinor = 0;

	//calc averager score & coverage
	for(unsigned long i=0; i<ulCntPriorExon; i++)
	{
		//select examine exon
		string sExon = (info.vsExon[i]).substr(2);
		unsigned long ulExon = (unsigned long)strtol(sExon.c_str(), &cPtr, 10) - 1;
		m_dAveScore += m_dScorePerExon[ulExon];
		m_dAveCoverage += m_dCoveragePerExon[ulExon];
	}
	m_dAveScore /= ulCntPriorExon;
	m_dAveCoverage /= ulCntPriorExon;



	//filtering using major exon
	for(unsigned long i=0; i<ulCntPriorExon; i++)
	{
		//select examine exon
		string sExon = (info.vsExon[i]).substr(2);
		unsigned long ulExon = (unsigned long)strtol(sExon.c_str(), &cPtr, 10) - 1;

		//filtering
		if(m_dScorePerExon[ulExon] > dCutScoreMajor || m_dCoveragePerExon[ulExon] < dCutCoverageMajor) 	return true;
	}

	//filtering using minor exon
	for(unsigned long i=ulCntPriorExon; i<info.vsExon.size(); i++)
	{
		//select examine exon
		string sExon = (info.vsExon[i]).substr(2);
		unsigned long ulExon = (unsigned long)strtol(sExon.c_str(), &cPtr, 10) - 1;

		//filtering
		if(m_dCoveragePerExon[ulExon] != 0)
		{
			if(m_dScorePerExon[ulExon] > dCutScoreMinor || m_dCoveragePerExon[ulExon] < dCutCoverageMinor) 	return true;
		}
	}
	return false;
}









bool CTYPE::CalcScorePerExon(vector<IMGT> &vIMGT, unsigned long ulTypeIdx, double dScoreConstant, unsigned long ulExtraLen)
{
	for(unsigned long i=0; i<vIMGT[ulTypeIdx].vsExonSeq.size(); i++)
	{
		unsigned long ulRefLen = vIMGT[ulTypeIdx].vsExonSeq[i].size();
		unsigned long ulLenZero = 0;
        // cout << "ulRefLen : " << ulRefLen << endl;
        // cout << "vIMGT[ulTypeIdx]" << ulTypeIdx << endl;
        // cout << "vsExonSeq : " << vIMGT[ulTypeIdx].vsExonSeq[i] << endl;
		
		//calc read distribution
		for(int j=(int)ulExtraLen; j<(int)ulRefLen-(int)ulExtraLen; j++)
		{
			if(m_vulCntReadPerPos[i][j] == 0)	ulLenZero++;
			else
			{
				m_dScorePerExon[i] += CalcScore(ulLenZero, dScoreConstant);
				ulLenZero = 0;
			}
		}
        // cout << "ulLenZero : " << ulLenZero << endl;
		if(ulLenZero != 0)	
		{
			m_dScorePerExon[i] += CalcScore(ulLenZero, dScoreConstant);
		}
        // cout << i <<"th m_dScorePerExon : " << m_dScorePerExon[i] << endl;

		//calc coverage
		unsigned long ulUnmappedPos = 0;
		for(unsigned long j=0; j<ulExtraLen; j++)
		{
			if(m_vulDepthPerPos[i][j] == 0)		ulUnmappedPos++;
		}
		for(unsigned long j=ulRefLen-ulExtraLen; j<ulRefLen; j++)
		{
			if(m_vulDepthPerPos[i][j] == 0)		ulUnmappedPos++;
		}
		m_dCoveragePerExon[i] = (((double)ulExtraLen*2)-(double)ulUnmappedPos)/((double)ulExtraLen*2)*100;
    // cout <<"UnmappedPos  : " << ulUnmappedPos << endl;

	}
	return false;
}

double CTYPE::CalcScore(const unsigned long ulLenZero, const double dScoreConstant)
{
	double dDiv = dScoreConstant;
	double dScore = (double)ulLenZero/dDiv;
    // cout << "dScore : " << dScore << endl;
	if(dScore < 1)	dScore = 0;
	return dScore*dScore*dScore*dScore;
}

bool CTYPE::CalcRead(unsigned long ulReadIdx, int nExonIdx, int nSPos, int nMPos, int nEPos)
{
    
	// cout << "ulReadIdx : " << ulReadIdx << " / nExonIdx : " << nExonIdx << endl;
    // cout << "nEPos : " << nEPos << "  /  nSPos : " << nSPos << "  /  nMPos : " << nMPos << endl; 
	if(nSPos > nMPos || nMPos > nEPos)	return true;

	if(nEPos - nSPos + 1 >= 70)
	{
		m_vulCntReadPerPos[nExonIdx][nMPos]++;
		m_hsRead[nExonIdx].insert(pair<unsigned long, unsigned long>(ulReadIdx, 1));
		m_vulReadIdx[nExonIdx].push_back(ulReadIdx);

		for(int i=nSPos; i<=nEPos; i++)	m_vulDepthPerPos[nExonIdx][i]++;
	}

	return false;
}

bool CTYPE::Init(IMGT Imgt)
{
	//init
	m_bIsFiltered = false;
	m_sType = Imgt.sId;
	m_dAveScore = 0;
	m_dAveCoverage = 0;
	m_ulCntUniqueRead = 0;
	for(unsigned long i=0; i<Imgt.vsExonSeq.size(); i++)
	{
		m_dScorePerExon[i] = 0;
		m_dCoveragePerExon[i] = 0;
		for(unsigned long j=0; j<Imgt.vsExonSeq[i].size(); j++)
		{
			m_vulCntReadPerPos[i].push_back(0);
			m_vulDepthPerPos[i].push_back(0);
		}
	}

	//Init lev
	m_sLev1 = "";
	m_sLev2 = "";
	m_sLev3 = "";
	m_sLev4 = "";

	m_nLev1 = -1;
	m_nLev2 = -1;
	m_nLev3 = -1;
	m_nLev4 = -1;

	string sTempType = m_sType;
	unsigned long ulMarker = sTempType.find_first_of(':');
	m_sLev1 = sTempType.substr(0, ulMarker);
	sTempType = sTempType.substr(ulMarker+1);

	ulMarker = sTempType.find_first_of(':');
	if(ulMarker != string::npos)
	{
		m_sLev2 = sTempType.substr(0, ulMarker);
		sTempType = sTempType.substr(ulMarker+1);

		ulMarker = sTempType.find_first_of(':');
		if(ulMarker != string::npos)
		{
			m_sLev3 = sTempType.substr(0, ulMarker);
			m_sLev4 = sTempType.substr(ulMarker+1);
		}
		else		m_sLev3 = sTempType;
	}
	else		m_sLev2 = sTempType;

	char *pcEnd;
	if(m_sLev1 != "")	m_nLev1 = (int)strtol(m_sLev1.c_str(), &pcEnd, 10);
	if(m_sLev2 != "")	m_nLev2 = (int)strtol(m_sLev2.c_str(), &pcEnd, 10);
	if(m_sLev3 != "")	m_nLev3 = (int)strtol(m_sLev3.c_str(), &pcEnd, 10);
	if(m_sLev4 != "")	m_nLev4 = (int)strtol(m_sLev4.c_str(), &pcEnd, 10);

	return false;
}





//////////////////////////////////////INFO//////////////////////////////////////////

// new function of DefineExon
// is in exon db file
// 241105 jwkoo edit
bool CEXON_INFO::DefineExonFromFile(string m_sExonDb, string sGene, vector<IMGT> &vIMGT){
	ulCntPriorExon = 0;
	ulCntExon = 0;

	ifstream infile;
	infile.open(m_sExonDb.c_str());

	// 241106 change code
	if(infile.is_open()){
		while(!infile.eof()){
			// read file line
			string str;
			getline(infile,str);
			str.erase(std::remove(str.begin(), str.end(), '\n'), str.end());
			
			string tmp;
			stringstream ss(str);
			vector<string> exon_major_minor_out;
			while(getline(ss,tmp,'\t')){
				exon_major_minor_out.push_back(tmp);
			}
			
			if (str.find(sGene) != string::npos){
				if(exon_major_minor_out[2] == "1"){
					vsExon.push_back("EX" + exon_major_minor_out[1]);
					ulCntPriorExon++;
				}
				else if(exon_major_minor_out[3] == "1"){
					vsExon.push_back("EX" + exon_major_minor_out[1]);
				}
				// else if(exon_major_minor_out[4] == "1"){
					// vsExon.push_back("EX" + exon_major_minor_out[1]);
				// }
				ulCntExon++;
			}
			
			// if (str.find(sGene) != string::npos){
			// 	// split read line at tab seperated
			// 	string tmp;
			// 	stringstream ss(str);
			// 	vector<string> major_minor_out;
			// 	while(getline(ss,tmp,'\t')){
			// 		major_minor_out.push_back(tmp);
			// 	}

			// 	stringstream ss_major(major_minor_out[5]);
			// 	stringstream ss_minor(major_minor_out[6]);
			// 	stringstream ss_out(major_minor_out[7]);
			// 	unsigned long ul_major_count = 0;
			// 	unsigned long ul_minor_count = 0;
			// 	unsigned long ul_out_count = 0;

			// 	// first, major in exon range
			// 	while(getline(ss_major,tmp,',')){
			// 		if (tmp!="NA"){
			// 			vsExon.push_back(tmp);
			// 			ul_major_count++;
			// 		}
			// 	}

			// 	// second, minor in exon range 
			// 	while(getline(ss_minor,tmp,',')){
			// 		if (tmp!="NA"){
			// 			vsExon.push_back(tmp);
			// 			ul_minor_count++;
			// 		}
			// 	}

			// 	// third, out in exon range 
			// 	while(getline(ss_out,tmp,',')){
			// 		if (tmp!="NA"){
			// 			ul_out_count++;
			// 		}
			// 	}

			// 	ulCntPriorExon = ul_major_count;
			// 	ulCntExon = ul_major_count+ul_minor_count+ul_out_count;
			// }
		}
		infile.close();
	}
	return false;
}


bool CEXON_INFO::DefineExon(string sGene, vector<IMGT> &vIMGT)
{
	if(vIMGT.size() != 0)		
		ulCntExon = vIMGT[0].vsExonSeq.size();
	else						
		return true;

	if(strcmp(sGene.c_str(), "MUC6") == 0)
	{
		// ulCntPriorExon = 1;
		// ulCntExon = 33;

		vsExon.push_back("EX1");

		ulCntPriorExon = 1;
		ulCntExon = 1;
	}
	else
	{
		ulCntPriorExon = 0;
		ulCntExon = 0;
	}

	return false;
}





















