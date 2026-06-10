#include <dirent.h>
#include <iostream>
#include <string>

#include "./hla.h"


using namespace std;

bool VISUAL::Visual(string sBamPath, string sBamPath2, string sRefFile, string sGene, string sBound)
{	
	m_ulCntCase = 0;
	m_ulCntControl = 0;

	//read reference
	m_FaFile.Init();
	m_FaFile.ReadFaFile(sRefFile);

	//get bound
	ifstream fin;
	fin.open(sBound.c_str());
	
	string sLine;
	while(!fin.eof())
	{
		getline(fin, sLine);
		
		string sKey = sLine.substr(0, sLine.find_first_of("\t"));
		string sTempGene = sKey;
		sLine = sLine.substr(sLine.find_first_of("\t")+1);
		string sExon = sLine.substr(0, sLine.find_first_of("\t"));
		sKey = sKey + "_" + sExon;
		sLine = sLine.substr(sLine.find_first_of("\t")+1);


		if(sKey == sGene || sTempGene == sGene)
		{
			char *pcEnd;
			string sChr = sLine.substr(0, sLine.find_first_of("\t"));
			sLine = sLine.substr(sLine.find_first_of("\t")+1);
			unsigned long ulSPos = strtol(sLine.substr(0, sLine.find_first_of("\t")).c_str(), &pcEnd, 10);
			sLine = sLine.substr(sLine.find_first_of("\t")+1);
			unsigned long ulEPos = strtol(sLine.c_str(), &pcEnd, 10);
			
			vsBedExon.push_back(sExon);
			vsBedChr.push_back(sChr);
			vulBedSPos.push_back(ulSPos);
			vulBedEPos.push_back(ulEPos);
			if(sKey == sGene)	break;
		}
	}
	fin.close();




	//read bam list file
	vector<string> vsPath1;
	vector<string> vsPath2;
	
	DIR *dir;
	struct dirent *ent;
	dir = opendir(sBamPath.c_str());
	if(dir == NULL)		
	{
		cout << "ERROR: bam file path is not exists" << endl;
		return false;
	}
	while((ent = readdir(dir)) != NULL)
	{
		string sLine = ent->d_name;
		if(sLine[sLine.size()-1] != 'm' || sLine[sLine.size()-2] != 'a' || sLine[sLine.size()-3] != 'b')	continue;
		vsPath1.push_back(sLine);
	}
	closedir(dir);

	//read bam2
	dir = opendir(sBamPath2.c_str());
	if(dir == NULL)		
	{
		cout << "ERROR: bam file path is not exists" << endl;
		return false;
	}
	while((ent = readdir(dir)) != NULL)
	{
		string sLine = ent->d_name;
		if(sLine[sLine.size()-1] != 'm' || sLine[sLine.size()-2] != 'a' || sLine[sLine.size()-3] != 'b')	continue;
		vsPath2.push_back(sLine);
	}
	closedir(dir);

	//sort
	sort(vsPath1.begin(), vsPath1.end());
	sort(vsPath2.begin(), vsPath2.end());


	for(unsigned long i=0; i<vsPath1.size(); i++)
	{
		string sLine = vsPath1[i];

		BAM_INFO temp;
		if(sBamPath[sBamPath.size()-1] == '/')	temp.sBamPath = sBamPath + sLine;
		else					temp.sBamPath = sBamPath + "/" + sLine;
	
		size_t found = sLine.find_last_of("_");
		temp.sId = sLine.substr(0, found);
		sLine = sLine.substr(found+1);

		found = sLine.find_last_of("*+");
		temp.sGene = sLine.substr(0, found);
		sLine = sLine.substr(found+1);
		
		found = sLine.find_first_of(".");
		temp.sType = sLine.substr(0, found);

		vBam.push_back(temp);
		m_ulCntCase++;
	}
	
	for(unsigned long i=0; i<vsPath2.size(); i++)
	{
		string sLine = vsPath2[i];

		BAM_INFO temp;
		if(sBamPath[sBamPath.size()-1] == '/')	temp.sBamPath = sBamPath2 + sLine;
		else					temp.sBamPath = sBamPath2 + "/" + sLine;
	
		size_t found = sLine.find_last_of("_");
		temp.sId = sLine.substr(0, found);
		sLine = sLine.substr(found+1);

		found = sLine.find_last_of("*+");
		temp.sGene = sLine.substr(0, found);
		sLine = sLine.substr(found+1);
		
		found = sLine.find_first_of(".");
		temp.sType = sLine.substr(0, found);

		vBam.push_back(temp);
		m_ulCntControl++;
	}


	

	//read bam file
	for(unsigned long i=0; i<vBam.size(); i++)
	{
		//Init
		for(unsigned long k=0; k<50; k++)
		{
			for(unsigned long j=0; j<5000; j++)
			{
				ulA[k][j] = 0;
				ulC[k][j] = 0;
				ulG[k][j] = 0;
				ulT[k][j] = 0;
				ulD[k][j] = 0;
			}
		}

		CBAM_FILE BAM_FILE;
		BAM_FILE.ReadBamFile(vBam[i].sBamPath);

		//determine consensus for each bamfile
		CalcConsensus(BAM_FILE);


	}
	
	//output
	for(unsigned long i=0; i<m_ulCntRef; i++)
	{
		cout << ">" << vsBedExon[i] << endl;
		cout << "REFERENCE\tHAPLO_TYPE\t";
		for(unsigned long j=vulBedSPos[i]; j<=vulBedEPos[i]; j++)	cout << m_FaFile.GetSeq(vsBedChr[i], j);
		cout << endl;
		for(unsigned long j=0; j<m_vsSeq[i].size(); j++)
		{
			if(j < m_ulCntCase)	cout << "A:";
			else			cout << "B:";
			cout << vBam[j].sId << "\t" << vBam[j].sType << "\t" << m_vsSeq[i][j] << endl;
		}

	}

	return false;
}

bool VISUAL::CalcConsensus(CBAM_FILE &BAM_FILE)
{
	// resolve cigar
	for(unsigned long i=0; i<(unsigned long)BAM_FILE.GetReadCnt(); i++)
	{
		int nRef = (int)BAM_FILE.GetTidNumForRead(i);
		int nStartPos = (int)BAM_FILE.GetStartPosForRead(i);
		string sReadName = BAM_FILE.GetNameForRead(i);
		string sSeq = BAM_FILE.GetSeqForRead(i);
		
		if(BAM_FILE.GetCigarNumForRead(i) == 1)
		{
			int op = BAM_FILE.GetCigarOp(i,0);
			int l = BAM_FILE.GetCigarLen(i,0);
			if(op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF)
			{
				for(int j=0; j<l; j++)
				{
					int nPos = nStartPos + j + 50;
					if(nPos < 0)	continue;

					if(sSeq[j] == 'A')		ulA[nRef][nPos]++;
					if(sSeq[j] == 'C')		ulC[nRef][nPos]++;
					if(sSeq[j] == 'G')		ulG[nRef][nPos]++;
					if(sSeq[j] == 'T')		ulT[nRef][nPos]++;

				}
			}
		}
		else
		{
			int x = nStartPos;
			int y = 0;

			for(unsigned long k=0; k<BAM_FILE.GetCigarNumForRead(i); k++)
			{
				int op = BAM_FILE.GetCigarOp(i, k);
				int l = BAM_FILE.GetCigarLen(i, k);
				if(op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF)
				{
					for(int j=0; j<l; j++)
					{
						int nPos = x + j + 50;
						if(nPos < 0)	continue;

						if(sSeq[y+j] == 'A')		ulA[nRef][nPos]++;
						if(sSeq[y+j] == 'C')		ulC[nRef][nPos]++;
						if(sSeq[y+j] == 'G')		ulG[nRef][nPos]++;
						if(sSeq[y+j] == 'T')		ulT[nRef][nPos]++;

					}
					x += l;
					y += l;
				}
				else if(op == BAM_CDEL)
				{
					for(int j=0; j<l; j++)
					{
						int nPos = x + j + 50;
						if(nPos < 0)	continue;

						ulD[nRef][nPos]++;
					}
					x += l;
				}
				else if(op == BAM_CINS)
				{
					y += l;
				}
				else if(op == BAM_CSOFT_CLIP)
				{
					y += l;
				}
				else if(op == BAM_CHARD_CLIP){}
				else if(op == BAM_CREF_SKIP)
				{
					x += l;
					y += l;
				}
			}

		}
	}
	
	for(unsigned long i=0; i<(unsigned long)BAM_FILE.GetCntRef(); i++)
	{
		string sSeq = "";
		
		int nRefLen = (int)BAM_FILE.GetRefLen((int)i);
		for(int j=50; j<nRefLen+50; j++)
		{
			char cBase = HighBase(i, j);
			//cout << "|"<<ulA[i][j] << "/" << ulC[i][j] << "/" << ulG[i][j] << "/" << ulT[i][j] << "/";

			if(cBase != 'X' && cBase != 'N')	sSeq += cBase;
		}
		if(sSeq.size() == 0)	sSeq = 'X';
		m_vsSeq[i].push_back(sSeq);
	}
	m_ulCntRef = (unsigned long)BAM_FILE.GetCntRef();

	return false;
}




char VISUAL::HighBase(int Tid, int nPos)
{
	char cBase = 'N';
	unsigned long ulDp = 0;
		
	if(ulDp < ulA[Tid][nPos])	cBase = 'A';
	if(ulDp < ulA[Tid][nPos])	ulDp = ulA[Tid][nPos];

	if(ulDp < ulC[Tid][nPos])	cBase = 'C';
	if(ulDp < ulC[Tid][nPos])	ulDp = ulC[Tid][nPos];

	if(ulDp < ulG[Tid][nPos])	cBase = 'G';
	if(ulDp < ulG[Tid][nPos])	ulDp = ulG[Tid][nPos];

	if(ulDp < ulT[Tid][nPos])	cBase = 'T';
	if(ulDp < ulT[Tid][nPos])	ulDp = ulT[Tid][nPos];
	
	if(ulDp < ulD[Tid][nPos])	cBase = 'X';
	if(ulDp < ulD[Tid][nPos])	ulDp = ulD[Tid][nPos];

	return cBase;
}




















