#include "hla.h"


bool CHLA_SCAN::GetReadFromFastq(string sFastq, vector<string> &vsRead)
{
	ifstream fin;
	fin.open(sFastq.c_str());
	if(!fin.is_open())	throw std::logic_error("Fastq File does not exists");

	string sLine;
	unsigned long ulCnt = 0;
    
    // cout << "sFastq" << sFastq << endl;
    // cout << "vsRead" << vsRead.at(0) << endl;

    
	while(getline(fin, sLine) && sLine.size() > 0)
	{
		ulCnt++;
		if(ulCnt%4 == 2)	
		{
			vsRead.push_back(sLine);
//			cout << sLine << endl;
		}
	}



	return false;
}

// new function of GetPosition
// is in range db file
// 241105 jwkoo edit
bool CHLA_SCAN::GetPositionFromFile(string m_sRangeDb, vector<string> &vsContig, vector<unsigned long> &vulSPos, vector<unsigned long> &vulEPos){
	//test
	ifstream infile;
	infile.open(m_sRangeDb.c_str());

	if(infile.is_open()){
		while(!infile.eof()){
			// read file line
			string str;
			getline(infile,str);
			str.erase(std::remove(str.begin(), str.end(), '\n'), str.end());

			if (str.find(m_sGene) != string::npos){
				// split read line at tab seperated
				vector<string> sp_str = SplitString(str,'\t');
				vsContig.push_back(sp_str[1]);
				vulSPos.push_back(strtoul(sp_str[2].c_str(),NULL,10));
				vulEPos.push_back(strtoul(sp_str[3].c_str(),NULL,10));
			}
		}
		infile.close();
	}
	return false;
}


bool CHLA_SCAN::ExtractRead(string sBamFile, unsigned long ulVersion, vector<string> &vsRead)
{
	//open bam file
	bamFile finBam = bam_open(sBamFile.c_str(), "r");
	if(finBam == NULL)	throw std::logic_error("ERROR: Can not open .bam file");
		
	//read bam header & idx
	bam_header_t *header = bam_header_read(finBam);
	if(!header)		throw std::logic_error("ERROR: Fail to read the header of a bam file");
	bam_index_t *idx = bam_index_load(sBamFile.c_str());
	if(!idx)		throw std::logic_error("ERROR: Fail to read .bai file");
	
	//get position considering version
	vector<string> vsContig;
	vector<unsigned long> vulSPos;
	vector<unsigned long> vulEPos;
	GetPositionFromFile(m_sRangeDb,vsContig,vulSPos,vulEPos);
	// GetPosition(m_sSeqDb, ulVersion, vulSPos, vulEPos);

	for (unsigned long i=0; i < vsContig.size(); i++){
		string sContig = vsContig[i];
		string sChr = "";
		uint32_t nChr = 20000;

		string sChr_38 = sContig;
		uint32_t nChr_38 = ConvertChrToTid(sChr_38, header);

		string sChr_37 = sContig.replace(sContig.find("chr"),3,"");
		uint32_t nChr_37 = ConvertChrToTid(sChr_37, header);

		if (nChr_37 != 20000){
			sChr = sChr_37;
			nChr = nChr_37;
		}
		else if (nChr_38 != 20000){
			sChr = sChr_38;
			nChr = nChr_38;
		}

		GetRead(finBam, header, idx, sChr, vsRead, nChr, vulSPos[i], vulEPos[i]);
	}

	//get reads from bam file
	// string sChr = "19";
	// uint32_t nChr1 = ConvertChrToTid(sChr, header);
	// sChr = "chr19";
	// uint32_t nChr2 = ConvertChrToTid(sChr, header);
	// uint32_t nChr = 0;
    
    // cout << "nChr1 : " << unsigned(nChr1) << endl;
    // cout << "nChr2 : " << unsigned(nChr2) << endl;
    // cout << "header : " << header << endl;
    

	// if(nChr1 != 20000)		
	// {
	// 	nChr = nChr1;
	// 	m_sChr = "19";
	// }
	// else if(nChr2 != 20000)
	// {
	// 	nChr = nChr2;
	// 	m_sChr = "chr19";
	// }
	// else		throw std::logic_error("Not available chromosome (19 or chr19)");

	// for(unsigned long i=0; i<vulSPos.size(); i++)
	// {
	// 	// cout << nChr << "\t" << vulSPos[i] << "\t" << vulEPos[i] << endl;
    //     // cout << "vsRead" << vsRead.at(0)<< endl;
	// 	GetRead(finBam, header, idx, m_sChr, vsRead, nChr, vulSPos[i], vulEPos[i]);
	// }

	// if(ulVersion == 38)
	// {
        // // cout << "version :: " << ulVersion << endl;
		// //chr6_GL000250
		// vulSPos.clear();
		// vulEPos.clear();
		// sChr = "chr6_GL000250v2_alt";
		// nChr = ConvertChrToTid(sChr, header);

        
		// if(nChr != 20000)
		// {
		// 	GetEtcPosition(ulVersion, 28734408, vulSPos, vulEPos);
		// 	for(unsigned long i=0; i<vulSPos.size(); i++)
		// 	{
		// 		GetRead(finBam, header, idx, sChr, vsRead, nChr, vulSPos[i], vulEPos[i]);
		// 	}
		// }

		// //chr6_GL000251
		// vulSPos.clear();
		// vulEPos.clear();
		// sChr = "chr6_GL000251v2_alt";
		// nChr = ConvertChrToTid(sChr, header);
        

		// if(nChr != 20000)
		// {
		// 	GetEtcPosition(ulVersion, 28510120, vulSPos, vulEPos);
		// 	for(unsigned long i=0; i<vulSPos.size(); i++)
		// 	{
		// 		GetRead(finBam, header, idx, sChr, vsRead, nChr, vulSPos[i], vulEPos[i]);
		// 	}
		// }
		
		// //chr6_GL000252
		// vulSPos.clear();
		// vulEPos.clear();
		// sChr = "chr6_GL000252v2_alt";
		// nChr = ConvertChrToTid(sChr, header);


		// if(nChr != 20000)
		// {
		// 	GetEtcPosition(ulVersion, 28734408, vulSPos, vulEPos);
		// 	for(unsigned long i=0; i<vulSPos.size(); i++)
		// 	{
		// 		GetRead(finBam, header, idx, sChr, vsRead, nChr, vulSPos[i], vulEPos[i]);
		// 	}
		// }

		// //chr6_GL000253
		// vulSPos.clear();
		// vulEPos.clear();
		// sChr = "chr6_GL000253v2_alt";
		// nChr = ConvertChrToTid(sChr, header);


		// if(nChr != 20000)
		// {
		// 	GetEtcPosition(ulVersion, 28734408, vulSPos, vulEPos);
		// 	for(unsigned long i=0; i<vulSPos.size(); i++)
		// 	{
		// 		GetRead(finBam, header, idx, sChr, vsRead, nChr, vulSPos[i], vulEPos[i]);
		// 	}
		// }
		
		// //chr6_GL000254
		// vulSPos.clear();
		// vulEPos.clear();
		// sChr = "chr6_GL000254v2_alt";
		// nChr = ConvertChrToTid(sChr, header);
    

		// if(nChr != 20000)
		// {
		// 	GetEtcPosition(ulVersion, 28734408, vulSPos, vulEPos);
		// 	for(unsigned long i=0; i<vulSPos.size(); i++)
		// 	{
		// 		GetRead(finBam, header, idx, sChr, vsRead, nChr, vulSPos[i], vulEPos[i]);
		// 	}
		// }
		
		// //chr6_GL000255
		// vulSPos.clear();
		// vulEPos.clear();
		// sChr = "chr6_GL000255v2_alt";
		// nChr = ConvertChrToTid(sChr, header);


		// if(nChr != 20000)
		// {
		// 	GetEtcPosition(ulVersion, 28734408, vulSPos, vulEPos);
		// 	for(unsigned long i=0; i<vulSPos.size(); i++)
		// 	{
		// 		GetRead(finBam, header, idx, sChr, vsRead, nChr, vulSPos[i], vulEPos[i]);
		// 	}
		// }
		
		// //chr6_GL000256
		// vulSPos.clear();
		// vulEPos.clear();
		// sChr = "chr6_GL000256v2_alt";
		// nChr = ConvertChrToTid(sChr, header);
    

		// if(nChr != 20000)
		// {
		// 	GetEtcPosition(ulVersion, 28691466, vulSPos, vulEPos);
		// 	for(unsigned long i=0; i<vulSPos.size(); i++)
		// 	{
		// 		GetRead(finBam, header, idx, sChr, vsRead, nChr, vulSPos[i], vulEPos[i]);
		// 	}
		// }
		
		// //chr6_KI270758
		// vulSPos.clear();
		// vulEPos.clear();
		// sChr = "chr6_KI270758v1_alt";
		// nChr = ConvertChrToTid(sChr, header);


		// if(nChr != 20000)
		// {
		// 	vulSPos.push_back(32439951-32385054);		//DRA
		// 	vulEPos.push_back(32443910-32385054);		

		// 	for(unsigned long i=0; i<vulSPos.size(); i++)
		// 	{
		// 		GetRead(finBam, header, idx, sChr, vsRead, nChr, vulSPos[i], vulEPos[i]);
		// 	}
		// }

		// //chr19_GL949747v2_alt
		// vulSPos.clear();
		// vulEPos.clear();
		// sChr = "chr19_GL949747v2_alt";
		// nChr = ConvertChrToTid(sChr, header);


		// if(nChr != 20000)
		// {
		// 	GetEtcPosition(ulVersion, 434354, vulSPos, vulEPos);
		// 	for(unsigned long i=0; i<vulSPos.size(); i++)
		// 	{
		// 		GetRead(finBam, header, idx, sChr, vsRead, nChr, vulSPos[i], vulEPos[i]);
		// 	}
		// }
	// }
	

	// if(m_bIsDebug)	cout << "DONE: get reads from chr19 - " << vsRead.size() << endl;
	// unsigned long ul6Cnt = vsRead.size();
	
	// if(ulVersion == 38)
	// {
	// 	//if hla-related reference seq
	// 	unsigned long ulHlaRefId = 0;
	// 	string 	sHlaRefName = "HLA-A*01:01:01:01";
	// 	ulHlaRefId = ConvertChrToTid(sHlaRefName, header);

	// 	if(ulHlaRefId != 20000)	GetReadHla(finBam, header, idx, sHlaRefName, vsRead, ulHlaRefId);

	// 	if(m_bIsDebug)	cout << "DONE: get reads from hla-ref - " << vsRead.size() - ul6Cnt << endl;
	// }

	bam_close(finBam);

	return false;
}

bool CHLA_SCAN::GetReadHla(bamFile &finBam, bam_header_t *header, bam_index_t *idx, string sChr, vector<string> &vsRead, uint32_t nChr)
{

	// cout <<"getreadhla entered " << endl;
	//seek start position of aligned reads in the bound
	bam_iter_t iter;
	bam1_t *b;
	b = bam_init1();
	
	while(1)
	{
		iter = bam_iter_query(idx, nChr, 1, 99999999);
		uint32_t nRet;
		while(1)
		{
			nRet = bam_iter_read(finBam, iter, b);
			if(nRet >= 0)			break;
		}
		if(b->core.tid < 0 || (b->core.tid == 0 && b->core.pos == 0))		nChr++;	
		else									break;
	
		if(nChr >= (uint32_t)header->n_targets)		return -1;
	}

	uint32_t nBlockLen = 0;
	uint32_t nMetaData[8];
	uint8_t* pcName = NULL;
	uint32_t* pnCigar = NULL;
	uint8_t* pcSeq = NULL;
	uint8_t* pcQual = NULL;

	pcName = new uint8_t[1000];
	pnCigar = new uint32_t[1000];
	pcSeq = new uint8_t[1000];
	pcQual = new uint8_t[1000];

	int nFlag = -1;

	while(1)
	{
		string sDecodeSeq;
		string sDecodeQual;

		//extract aligned reads in the bound
		nFlag = ExtractReadInHlaBound(finBam, header, nBlockLen, nMetaData, pcName, pnCigar, pcSeq, pcQual);

		//if read is in the bound
		if(nFlag == 1)
		{
			DecodeSequence(sDecodeSeq, sDecodeQual, nMetaData[4], pcSeq, pcQual);
			//		cout << sDecodeSeq << endl;
			//		cout << sDecodeQual << endl;
			if(sDecodeSeq.size() >= m_ulLenReadCutoff)	
			{
				map<string, char>::iterator iter = m_hRead.find(sDecodeSeq);
				if(iter == m_hRead.end())	
				{
					vsRead.push_back(sDecodeSeq);
					m_hRead.insert(pair<string, char>(sDecodeSeq, 'N'));
				}
			}

			nFlag = -1;
		}
		else if(nFlag == 0)	continue;
		else if(nFlag < 0)	break;


		if(nBlockLen <= 0)	break;


	}
	delete [] pcName;
	delete [] pnCigar;
	delete [] pcSeq;
	delete [] pcQual;


	return false;
}
int CHLA_SCAN::ExtractReadInHlaBound(bamFile &finBam, bam_header_t *header, uint32_t &nBlockLen, uint32_t *nMetaData, 
		uint8_t *pcName, uint32_t *pnCigar, uint8_t *pcSeq, uint8_t *pcQual)
{
	uint32_t nRet;
	uint32_t nCigarLen, nNameLen, nSeqLen;
	int32_t nDataLen, nAuxLen;
	
	//read length of block
	if((nRet = bam_read(finBam, &nBlockLen, 4)) != 4)
	{
		if(nRet == 0)	return -1;	//normal end-of-file
		else		return -1;	//truncated
	}
	//read meta data
	if(bam_read(finBam, nMetaData, 32) != 32)	return -1;	//truncated
	nDataLen = nBlockLen -32;
	if(nMetaData[0] > (uint32_t)header->n_targets)	return -1;

	
	//if same chrosome
	string sChr = header->target_name[nMetaData[0]];
	string sHla1 = "===============";
	string sHla2 = "===============";
	string sHla3 = "===============";

	if(m_sGene == "HLA-A" || m_sGene == "HLA-B" || m_sGene == "HLA-C")
	{
		sHla1 = "HLA-A";
		sHla2 = "HLA-B";
		sHla3 = "HLA-C";
	}
	else if(m_sGene.find("HLA-D") != string::npos)		sHla1 = "HLA-D";
	else							sHla1 = "HLA";

	size_t found1 = sChr.find(sHla1);
	size_t found2 = sChr.find(sHla2);
	size_t found3 = sChr.find(sHla3);

	if(found1 != string::npos || found2 != string::npos || found3 != string::npos) 
	{
		nNameLen = nMetaData[2]&0xff;
		if(bam_read(finBam, pcName, nNameLen) != nNameLen)		return -1;

		nCigarLen = nMetaData[3]&0xffff;
		if(bam_read(finBam, pnCigar, nCigarLen*4) != nCigarLen*4)	return -1;

		nSeqLen = nMetaData[4];
		if(bam_read(finBam, pcSeq, (nSeqLen+1)/2) != (nSeqLen+1)/2)	return -1;
		if(bam_read(finBam, pcQual, nSeqLen) != nSeqLen)		return -1;

		nAuxLen = nDataLen - nNameLen - nCigarLen*4 - nSeqLen - (nSeqLen+1)/2;
		if(bam_read(finBam, NULL, nAuxLen) != nAuxLen)			return -1;

		return 1;
	}
	nAuxLen = nDataLen;
	if(bam_read(finBam, NULL, nAuxLen) != nAuxLen)	return -1;
	return 0;
}



bool CHLA_SCAN::GetRead(bamFile &finBam, bam_header_t *header, bam_index_t *idx, string sChr,
					vector<string> &vsRead, uint32_t nChr, unsigned long ulSPos, unsigned long ulEPos)
{
	ulSPos = ulSPos - 10;
	ulEPos = ulEPos + 10;
	//seek start position of aligned reads in the bound
	bam_iter_t iter;
	bam1_t *b;
	b = bam_init1();

	iter = bam_iter_query(idx, nChr, ulSPos, ulEPos);
	uint32_t nRet;
	while(1)
	{
		nRet = bam_iter_read(finBam, iter, b);
		if(nRet >= 0)			break;
		if(b->core.pos > (int)ulEPos)	break;
	}
	uint32_t nBlockLen = 0;
	uint32_t nMetaData[8];
	uint8_t* pcName = NULL;
	uint32_t* pnCigar = NULL;
	uint8_t* pcSeq = NULL;
	uint8_t* pcQual = NULL;

	pcName = new uint8_t[1000];
	pnCigar = new uint32_t[1000];
	pcSeq = new uint8_t[1000];
	pcQual = new uint8_t[1000];


	int nFlag = -1;

	if(b->core.tid < 0 || (b->core.tid == 0 && b->core.pos == 0)){}
	else
	{
		while(1)
		{
			string sDecodeSeq;
			string sDecodeQual;

			//extract aligned reads in the bound
			nFlag = ExtractReadInBound(finBam, header, nBlockLen, nMetaData, pcName, pnCigar, pcSeq, pcQual, 
					sChr, ulSPos, ulEPos);

			//if read is in the bound
			if(nFlag == 1)
			{
				DecodeSequence(sDecodeSeq, sDecodeQual, nMetaData[4], pcSeq, pcQual);
					//	cout << sDecodeSeq << endl;
					//	cout << sDecodeQual << endl;
				if(sDecodeSeq.size() >= m_ulLenReadCutoff)	
				{
					map<string, char>::iterator iter = m_hRead.find(sDecodeSeq);
					if(iter == m_hRead.end())
					{
						vsRead.push_back(sDecodeSeq);
                        // cout << "vsRead :: sDecodeSeq " << sDecodeSeq << endl;
						m_hRead.insert(pair<string,char>(sDecodeSeq, 'N'));
					}
				}

				nFlag = -1;
			}
			else if(nFlag == 0)	
			{	
				// cout << "nFlag == 0 " << endl;
				continue;
			}
			else if(nFlag < 0)
			{	
				// cout << "nFlag < 0 "<< endl;
				break;
			}

			if(nBlockLen <= 0)	break;


		}
	}

	delete [] pcName;
	delete [] pnCigar;
	delete [] pcSeq;
	delete [] pcQual;


	return false;
}


int CHLA_SCAN::ExtractReadInBound(bamFile &finBam, bam_header_t *header, uint32_t &nBlockLen, uint32_t *nMetaData, uint8_t *pcName,
		uint32_t *pnCigar, uint8_t *pcSeq, uint8_t *pcQual, string sChr, unsigned long ulSPos, unsigned long ulEPos)
{
	uint32_t nRet;
	uint32_t nCigarLen, nNameLen, nSeqLen;
	int32_t nDataLen, nAuxLen;
	
	//read length of block
	if((nRet = bam_read(finBam, &nBlockLen, 4)) != 4)
	{
		if(nRet == 0)	return -1;	//normal end-of-file
		else		return -1;	//truncated
	}
	//read meta data
	if(bam_read(finBam, nMetaData, 32) != 32)	return -1;	//truncated
	nDataLen = nBlockLen -32;
	if(nMetaData[0] > (uint32_t)header->n_targets)	return -1;

	
	//if same chrosome
	if(strcmp(header->target_name[nMetaData[0]], sChr.c_str()) == 0)
	{
		if(nMetaData[1] + nMetaData[4] < ulSPos){}
		else if(nMetaData[1] > ulEPos)						return -2;
		else
		{
			nNameLen = nMetaData[2]&0xff;
			if(bam_read(finBam, pcName, nNameLen) != nNameLen)		return -1;

			nCigarLen = nMetaData[3]&0xffff;
			if(bam_read(finBam, pnCigar, nCigarLen*4) != nCigarLen*4)	return -1;

			nSeqLen = nMetaData[4];
			if(bam_read(finBam, pcSeq, (nSeqLen+1)/2) != (nSeqLen+1)/2)	return -1;
			if(bam_read(finBam, pcQual, nSeqLen) != nSeqLen)		return -1;

			nAuxLen = nDataLen - nNameLen - nCigarLen*4 - nSeqLen - (nSeqLen+1)/2;
			if(bam_read(finBam, NULL, nAuxLen) != nAuxLen)			return -1;
		
			return 1;
		}
	}
	nAuxLen = nDataLen;
	if(bam_read(finBam, NULL, nAuxLen) != nAuxLen)	return -1;
	return false;
}


bool CHLA_SCAN::DecodeSequence(string &sDecodeSeq, string &sDecodeQual, uint32_t nSeqLen, uint8_t *pcSeq, uint8_t *pcQual)
{
	unsigned char ucBase;
	uint8_t cPlusScore = 33;
	sDecodeSeq.reserve(nSeqLen+10);
	sDecodeQual.reserve(nSeqLen+10);
	for(unsigned long i=0; i<(unsigned long)nSeqLen; i++)
	{
	//	if(pcQual[i] == '\0')		cout << "NULL" << endl;
		ucBase = bam1_seqi(pcSeq, i);
		if(ucBase == 0x01)		sDecodeSeq.push_back('A');
		else if(ucBase == 0x02)		sDecodeSeq.push_back('C');
		else if(ucBase == 0x04)		sDecodeSeq.push_back('G');
		else if(ucBase == 0x08)		sDecodeSeq.push_back('T');
		else if(ucBase == 0x0f)		sDecodeSeq.push_back('N');
		else				throw std::logic_error("ERROR: sequence error");
		sDecodeQual.push_back(pcQual[i]+cPlusScore);
	}

	return false;
}


uint32_t CHLA_SCAN::ConvertChrToTid(string sChr, bam_header_t *header)
{
	uint32_t nId=20000;
	for(unsigned long i=0; i<(unsigned long)header->n_targets; i++)
	{
		if(strcmp(sChr.c_str(), header->target_name[i]) == 0)
		{
			nId = i;
			break;
		}
	}
	return nId;
}


bool CHLA_SCAN::GetEtcPosition(unsigned long ulVersion, unsigned long ulSPos, vector<unsigned long> &vulSPos, vector<unsigned long> &vulEPos)
{
	if(ulVersion == 37){}
	else if(ulVersion == 38)
	{
		if(m_sGene == "HLA-A" || m_sGene == "HLA-B" || m_sGene == "HLA-C")
		{
			vulSPos.push_back(29942554-ulSPos);		//HLA-A
			vulEPos.push_back(29942626-ulSPos);
			vulSPos.push_back(29942757-ulSPos);
			vulEPos.push_back(29943026-ulSPos);
			vulSPos.push_back(29943268-ulSPos);
			vulEPos.push_back(29943543-ulSPos);
			vulSPos.push_back(29944122-ulSPos);
			vulEPos.push_back(29944397-ulSPos);
			vulSPos.push_back(29944500-ulSPos);
			vulEPos.push_back(29944616-ulSPos);
			vulSPos.push_back(29945059-ulSPos);
			vulEPos.push_back(29945091-ulSPos);
			vulSPos.push_back(29945234-ulSPos);
			vulEPos.push_back(29945281-ulSPos);
			vulSPos.push_back(29945451-ulSPos);
			vulEPos.push_back(29945455-ulSPos);		
			
			vulSPos.push_back(31269169-ulSPos);		//HLA-C
			vulEPos.push_back(31269173-ulSPos);
			vulSPos.push_back(31269338-ulSPos);
			vulEPos.push_back(31269385-ulSPos);
			vulSPos.push_back(31269493-ulSPos);
			vulEPos.push_back(31269525-ulSPos);
			vulSPos.push_back(31269966-ulSPos);
			vulEPos.push_back(31270085-ulSPos);
			vulSPos.push_back(31270210-ulSPos);
			vulEPos.push_back(31270485-ulSPos);
			vulSPos.push_back(31271073-ulSPos);
			vulEPos.push_back(31271348-ulSPos);
			vulSPos.push_back(31271599-ulSPos);
			vulEPos.push_back(31271868-ulSPos);
			vulSPos.push_back(31271999-ulSPos);
			vulEPos.push_back(31272071-ulSPos);		
			
			vulSPos.push_back(31354483-ulSPos);		//HLA-B
			vulEPos.push_back(31354526-ulSPos);
			vulSPos.push_back(31354633-ulSPos);
			vulEPos.push_back(31354665-ulSPos);
			vulSPos.push_back(31355107-ulSPos);
			vulEPos.push_back(31355223-ulSPos);
			vulSPos.push_back(31355317-ulSPos);
			vulEPos.push_back(31355592-ulSPos);
			vulSPos.push_back(31356167-ulSPos);
			vulEPos.push_back(31356442-ulSPos);
			vulSPos.push_back(31356688-ulSPos);
			vulEPos.push_back(31356957-ulSPos);
			vulSPos.push_back(31357086-ulSPos);
			vulEPos.push_back(31357158-ulSPos);		
		}
		else if(m_sGene == "HLA-DRB1" || m_sGene == "HLA-DQB1" || m_sGene == "HLA-DPB1" || m_sGene == "HLA-DRB5"
			|| m_sGene == "HLA-DRA" || m_sGene == "HLA-DQA1" || m_sGene == "HLA-DOB" || m_sGene == "HLA-DMB"
			|| m_sGene == "HLA-DMA" || m_sGene == "HLA-DOA" || m_sGene == "HLA-DPA1")
		{
			vulSPos.push_back(32439951-ulSPos);		//DRA
			vulEPos.push_back(32443910-ulSPos);		
			
			vulSPos.push_back(32517739-ulSPos);		//DRB5
			vulEPos.push_back(32530224-ulSPos);		
			vulSPos.push_back(32579091-ulSPos);		//DRB1
			vulEPos.push_back(32589742-ulSPos);		
			vulSPos.push_back(32637459-ulSPos);		//DQA1
			vulEPos.push_back(32642764-ulSPos);		
			vulSPos.push_back(32660236-ulSPos);		//DQB1
			vulEPos.push_back(32666607-ulSPos);		
			vulSPos.push_back(32813215-ulSPos);		//DOB
			vulEPos.push_back(32816951-ulSPos);		
			vulSPos.push_back(32934971-ulSPos);		//DMB
			vulEPos.push_back(32940807-ulSPos);		
			vulSPos.push_back(32948864-ulSPos);		//DMA
			vulEPos.push_back(32953036-ulSPos);		
			vulSPos.push_back(33006838-ulSPos);		//DOA
			vulEPos.push_back(33009536-ulSPos);		
			vulSPos.push_back(33068650-ulSPos);		//DPA1
			vulEPos.push_back(33073570-ulSPos);		
			vulSPos.push_back(33076042-ulSPos);		//DPB1
			vulEPos.push_back(33086238-ulSPos);		
		}
		// else if (m_sGene=="KIR3DS1"){
			// vulSPos.push_back(434354);		//KIR3DS1 - alt
			// vulEPos.push_back(448830);
			// vulSPos.push_back(434354);		
			// vulEPos.push_back(448830);
			// vulSPos.push_back(434354);		
			// vulEPos.push_back(448830);
			// vulSPos.push_back(434354);		
			// vulEPos.push_back(448830);
			// vulSPos.push_back(434354);		
			// vulEPos.push_back(448830);
			// vulSPos.push_back(434354);		
			// vulEPos.push_back(448830);
			// vulSPos.push_back(434354);		
			// vulEPos.push_back(448830);
			// vulSPos.push_back(434354);		
			// vulEPos.push_back(448830);
			// vulSPos.push_back(434354);		
			// vulEPos.push_back(448830);

			// vulSPos.push_back(54832765-ulSPos);		//KIR3DS1
			// vulEPos.push_back(54832798-ulSPos);
			// vulSPos.push_back(54835079-ulSPos);
			// vulEPos.push_back(54835114-ulSPos);
			// vulSPos.push_back(54804793-ulSPos);
			// vulEPos.push_back(54805077-ulSPos);
			// vulSPos.push_back(54837576-ulSPos);
			// vulEPos.push_back(54837875-ulSPos);
			// vulSPos.push_back(54839428-ulSPos);
			// vulEPos.push_back(54839699-ulSPos);
			// vulSPos.push_back(54842868-ulSPos);
			// vulEPos.push_back(54842918-ulSPos);
			// vulSPos.push_back(54847184-ulSPos);
			// vulEPos.push_back(54847288-ulSPos);
			// vulSPos.push_back(54847751-ulSPos);
			// vulEPos.push_back(54847803-ulSPos);
			// vulSPos.push_back(54847902-ulSPos);
			// vulEPos.push_back(54847909-ulSPos);

			// vulSPos.push_back(54832665-ulSPos);		//KIR3DS1 - expand
			// vulEPos.push_back(54832898-ulSPos);
			// vulSPos.push_back(54834979-ulSPos);
			// vulEPos.push_back(54835214-ulSPos);
			// vulSPos.push_back(54804693-ulSPos);
			// vulEPos.push_back(54805177-ulSPos);
			// vulSPos.push_back(54837476-ulSPos);
			// vulEPos.push_back(54837975-ulSPos);
			// vulSPos.push_back(54839328-ulSPos);
			// vulEPos.push_back(54839799-ulSPos);
			// vulSPos.push_back(54842768-ulSPos);
			// vulEPos.push_back(54843018-ulSPos);
			// vulSPos.push_back(54847084-ulSPos);
			// vulEPos.push_back(54847388-ulSPos);
			// vulSPos.push_back(54847651-ulSPos);
			// vulEPos.push_back(54847903-ulSPos);
			// vulSPos.push_back(54847802-ulSPos);
			// vulEPos.push_back(54848009-ulSPos);
		// }
		else
		{
			vulSPos.push_back(29723464-ulSPos);		//HLA-F
			vulEPos.push_back(29727174-ulSPos);		
			vulSPos.push_back(29827845-ulSPos);		//HLA-G
			vulEPos.push_back(29830382-ulSPos);		
			vulSPos.push_back(30489532-ulSPos);		//HLA-E
			vulEPos.push_back(30492581-ulSPos);		
			vulSPos.push_back(31403633-ulSPos);		//MICA
			vulEPos.push_back(31415139-ulSPos);		
			vulSPos.push_back(31498194-ulSPos);		//MICB
			vulEPos.push_back(31498263-ulSPos);		
			vulSPos.push_back(32828855-ulSPos);		//TAP2
			vulEPos.push_back(32838233-ulSPos);		
			vulSPos.push_back(32845579-ulSPos);		//TAP1
			vulEPos.push_back(32853636-ulSPos);		
		}
	}
	else		
	{
		throw std::logic_error("Reference version is not correct");
	}

	return false;
}



bool CHLA_SCAN::GetPosition(string sSeqDb, unsigned long ulVersion, vector<unsigned long> &vulSPos, vector<unsigned long> &vulEPos)
{
	if(ulVersion == 37)
	{		
		// if(m_sGene == "HLA-A" || m_sGene == "HLA-B" || m_sGene == "HLA-C")
		// {
		// 	vulSPos.push_back(29910331); //HLA-A
		// 	vulEPos.push_back(29910403);
		// 	vulSPos.push_back(29910534);
		// 	vulEPos.push_back(29910803);
		// 	vulSPos.push_back(29911045);
		// 	vulEPos.push_back(29911320);
		// 	vulSPos.push_back(29911899);		
		// 	vulEPos.push_back(29912174);
		// 	vulSPos.push_back(29912277);		
		// 	vulEPos.push_back(29912393);
		// 	vulSPos.push_back(29912836);		
		// 	vulEPos.push_back(29912868);
		// 	vulSPos.push_back(29913011);		
		// 	vulEPos.push_back(29913058);
		// 	vulSPos.push_back(29913228);
		// 	vulEPos.push_back(29913232);

		// 	vulSPos.push_back(31236946); //HLA-C
		// 	vulEPos.push_back(31236950);
		// 	vulSPos.push_back(31237115);
		// 	vulEPos.push_back(31237162);
		// 	vulSPos.push_back(31237270);
		// 	vulEPos.push_back(31237302);
		// 	vulSPos.push_back(31237743);		
		// 	vulEPos.push_back(31237862);
		// 	vulSPos.push_back(31237987);		
		// 	vulEPos.push_back(31238262);
		// 	vulSPos.push_back(31238850);		
		// 	vulEPos.push_back(31239125);
		// 	vulSPos.push_back(31239376);		
		// 	vulEPos.push_back(31239645);
		// 	vulSPos.push_back(31239776);		
		// 	vulEPos.push_back(31239848);	
			
		// 	vulSPos.push_back(31322260); //HLA-B
		// 	vulEPos.push_back(31322303);
		// 	vulSPos.push_back(31322410);
		// 	vulEPos.push_back(31322442);
		// 	vulSPos.push_back(31322884);
		// 	vulEPos.push_back(31323000);
		// 	vulSPos.push_back(31323094);		
		// 	vulEPos.push_back(31323369);
		// 	vulSPos.push_back(31323944);		
		// 	vulEPos.push_back(31324219);
		// 	vulSPos.push_back(31324465);		
		// 	vulEPos.push_back(31324734);
		// 	vulSPos.push_back(31324863);		
		// 	vulEPos.push_back(31324935);
		// }
		// else if(m_sGene == "HLA-DRB1" || m_sGene == "HLA-DQB1" || m_sGene == "HLA-DPB1" || m_sGene == "HLA-DRB5"
		// || m_sGene == "HLA-DRA" || m_sGene == "HLA-DQA1" || m_sGene == "HLA-DOB" || m_sGene == "HLA-DMB"
		// || m_sGene == "HLA-DMA" || m_sGene == "HLA-DOA" || m_sGene == "HLA-DPA1")
		// {
		// 	vulSPos.push_back(32407728);		//DRA
		// 	vulEPos.push_back(32407809);
		// 	vulSPos.push_back(32410225);	
		// 	vulEPos.push_back(32410470);
		// 	vulSPos.push_back(32410962);	
		// 	vulEPos.push_back(32411243);
		// 	vulSPos.push_back(32411533);	
		// 	vulEPos.push_back(32411687);

		// 	vulSPos.push_back(32485516);		//DRB5
		// 	vulEPos.push_back(32485529);
		// 	vulSPos.push_back(32485831);	
		// 	vulEPos.push_back(32485854);
		// 	vulSPos.push_back(32486333);	
		// 	vulEPos.push_back(32486443);
		// 	vulSPos.push_back(32487147);	
		// 	vulEPos.push_back(32487428);
		// 	vulSPos.push_back(32489682);	
		// 	vulEPos.push_back(32489951);
		// 	vulSPos.push_back(32497902);	
		// 	vulEPos.push_back(32498001);		

		// 	vulSPos.push_back(32546868);		//DRB1
		// 	vulEPos.push_back(32546881);
		// 	vulSPos.push_back(32548024);	
		// 	vulEPos.push_back(32548047);
		// 	vulSPos.push_back(32548523);	
		// 	vulEPos.push_back(32548633);
		// 	vulSPos.push_back(32549334);	
		// 	vulEPos.push_back(32549615);
		// 	vulSPos.push_back(32551886);	
		// 	vulEPos.push_back(32552155);
		// 	vulSPos.push_back(32557420);	
		// 	vulEPos.push_back(32557519);		

		// 	vulSPos.push_back(32605236);		//DQA1
		// 	vulEPos.push_back(32605317);
		// 	vulSPos.push_back(32609087);	
		// 	vulEPos.push_back(32609335);
		// 	vulSPos.push_back(32609749);	
		// 	vulEPos.push_back(32610030);
		// 	vulSPos.push_back(32610387);	
		// 	vulEPos.push_back(32610541);		

		// 	vulSPos.push_back(32628013);		//DQB1
		// 	vulEPos.push_back(32628026);
		// 	vulSPos.push_back(32628636);	
		// 	vulEPos.push_back(32628659);
		// 	vulSPos.push_back(32629124);	
		// 	vulEPos.push_back(32629234);
		// 	vulSPos.push_back(32629744);	
		// 	vulEPos.push_back(32630025);
		// 	vulSPos.push_back(32632575);	
		// 	vulEPos.push_back(32632844);
		// 	vulSPos.push_back(32634276);	
		// 	vulEPos.push_back(32634384);		

		// 	vulSPos.push_back(32780992);		//DOB
		// 	vulEPos.push_back(32781028);
		// 	vulSPos.push_back(32781217);	
		// 	vulEPos.push_back(32781248);
		// 	vulSPos.push_back(32781500);	
		// 	vulEPos.push_back(32781610);
		// 	vulSPos.push_back(32782097);	
		// 	vulEPos.push_back(32782378);
		// 	vulSPos.push_back(32782821);	
		// 	vulEPos.push_back(32783090);
		// 	vulSPos.push_back(32784638);	
		// 	vulEPos.push_back(32784728);		

		// 	vulSPos.push_back(32902748);		//DMB
		// 	vulEPos.push_back(32902764);
		// 	vulSPos.push_back(32903119);	
		// 	vulEPos.push_back(32903154);
		// 	vulSPos.push_back(32903313);	
		// 	vulEPos.push_back(32903429);
		// 	vulSPos.push_back(32904949);	
		// 	vulEPos.push_back(32905233);
		// 	vulSPos.push_back(32906461);	
		// 	vulEPos.push_back(32906742);
		// 	vulSPos.push_back(32908530);	
		// 	vulEPos.push_back(32908584);		

		// 	vulSPos.push_back(32916641);		//DMA
		// 	vulEPos.push_back(32916645);
		// 	vulSPos.push_back(32917048);	
		// 	vulEPos.push_back(32917176);
		// 	vulSPos.push_back(32917388);	
		// 	vulEPos.push_back(32917666);
		// 	vulSPos.push_back(32918296);	
		// 	vulEPos.push_back(32918580);
		// 	vulSPos.push_back(32920726);	
		// 	vulEPos.push_back(32920813);		

		// 	vulSPos.push_back(32974615);		//DOA
		// 	vulEPos.push_back(32974618);
		// 	vulSPos.push_back(32974857);	
		// 	vulEPos.push_back(32974992);
		// 	vulSPos.push_back(32975088);	
		// 	vulEPos.push_back(32975369);
		// 	vulSPos.push_back(32975790);	
		// 	vulEPos.push_back(32976038);
		// 	vulSPos.push_back(32977232);	
		// 	vulEPos.push_back(32977313);		

		// 	vulSPos.push_back(33036427);		//DPA1
		// 	vulEPos.push_back(33036581);
		// 	vulSPos.push_back(33036796);	
		// 	vulEPos.push_back(33037077);
		// 	vulSPos.push_back(33037418);	
		// 	vulEPos.push_back(33037663);
		// 	vulSPos.push_back(33041248);	
		// 	vulEPos.push_back(33041347);		

		// 	vulSPos.push_back(33043819);		//DPB1
		// 	vulEPos.push_back(33043918);
		// 	vulSPos.push_back(33048449);	
		// 	vulEPos.push_back(33048712);
		// 	vulSPos.push_back(33052727);	
		// 	vulEPos.push_back(33053008);
		// 	vulSPos.push_back(33053556);	
		// 	vulEPos.push_back(33053666);
		// 	vulSPos.push_back(33053996);	
		// 	vulEPos.push_back(33054015);		
		// }
		// else
		// {
		// 	vulSPos.push_back(29691241);		//HLA-F
		// 	vulEPos.push_back(29694184);		
		// 	vulSPos.push_back(29795622);		//HLA-G
		// 	vulEPos.push_back(29798159);		
		// 	vulSPos.push_back(30457309);		//HLA-E
		// 	vulEPos.push_back(30460358);		
		// 	vulSPos.push_back(31371410);		//MICA
		// 	vulEPos.push_back(31382916);		
		// 	vulSPos.push_back(31465971);		//MICB
		// 	vulEPos.push_back(31477686);		
		// 	vulSPos.push_back(32796632);		//TAP2
		// 	vulEPos.push_back(32806010);		
		// 	vulSPos.push_back(32813356);		//TAP1
		// 	vulEPos.push_back(32821413);		
		// }
	}
	else if(ulVersion == 38)
	{
		if(m_sGene == "KIR2DL1"){
			// vulSPos.push_back(54769851);		//KIR2DL1
			// vulEPos.push_back(54769884);
			// vulSPos.push_back(54770849);
			// vulEPos.push_back(54770884);
			// vulSPos.push_back(54773333);
			// vulEPos.push_back(54773632);
			// vulSPos.push_back(54775165);
			// vulEPos.push_back(54775458);
			// vulSPos.push_back(54778612);
			// vulEPos.push_back(54778662);
			// vulSPos.push_back(54782922);
			// vulEPos.push_back(54783023);
			// vulSPos.push_back(54783486);
			// vulEPos.push_back(54783538);
			// vulSPos.push_back(54783637);
			// vulEPos.push_back(54783813);
			vulSPos.push_back(54769751);		//KIR2DL1 - expand
			vulEPos.push_back(54769984);
			vulSPos.push_back(54770749);
			vulEPos.push_back(54770984);
			vulSPos.push_back(54773233);
			vulEPos.push_back(54773732);
			vulSPos.push_back(54775065);
			vulEPos.push_back(54775558);
			vulSPos.push_back(54778512);
			vulEPos.push_back(54778762);
			vulSPos.push_back(54782822);
			vulEPos.push_back(54783123);
			vulSPos.push_back(54783386);
			vulEPos.push_back(54783638);
			vulSPos.push_back(54783537);
			vulEPos.push_back(54783913);
		}
		else if(m_sGene == "KIR2DL2"){
			// vulSPos.push_back(54738546);		//KIR2DL2
			// vulEPos.push_back(54738579);
			// vulSPos.push_back(54739507);
			// vulEPos.push_back(54739542);
			// vulSPos.push_back(54741980);
			// vulEPos.push_back(54742279);
			// vulSPos.push_back(54743795);
			// vulEPos.push_back(54744088);
			// vulSPos.push_back(54747335);
			// vulEPos.push_back(54747385);
			// vulSPos.push_back(54751649);
			// vulEPos.push_back(54751750);
			// vulSPos.push_back(54752216);
			// vulEPos.push_back(54752268);
			// vulSPos.push_back(54752367);
			// vulEPos.push_back(54752543);

			vulSPos.push_back(54738446);		//KIR2DL2 - expand
			vulEPos.push_back(54738679);
			vulSPos.push_back(54739407);
			vulEPos.push_back(54739642);
			vulSPos.push_back(54741880);
			vulEPos.push_back(54742379);
			vulSPos.push_back(54743695);
			vulEPos.push_back(54744188);
			vulSPos.push_back(54747235);
			vulEPos.push_back(54747485);
			vulSPos.push_back(54751549);
			vulEPos.push_back(54751850);
			vulSPos.push_back(54752116);
			vulEPos.push_back(54752368);
			vulSPos.push_back(54752267);
			vulEPos.push_back(54752643);
		}
		else if(m_sGene == "KIR2DL3"){
			// vulSPos.push_back(54738546);		//KIR2DL3
			// vulEPos.push_back(54738579);
			// vulSPos.push_back(54739507);
			// vulEPos.push_back(54739542);
			// vulSPos.push_back(54741980);
			// vulEPos.push_back(54742279);
			// vulSPos.push_back(54743795);
			// vulEPos.push_back(54744088);
			// vulSPos.push_back(54747335);
			// vulEPos.push_back(54747385);
			// vulSPos.push_back(54751649);
			// vulEPos.push_back(54751750);
			// vulSPos.push_back(54752216);
			// vulEPos.push_back(54752268);
			// vulSPos.push_back(54752367);
			// vulEPos.push_back(54752519);

			vulSPos.push_back(54738446);		//KIR2DL3 - expand
			vulEPos.push_back(54738679);
			vulSPos.push_back(54739407);
			vulEPos.push_back(54739642);
			vulSPos.push_back(54741880);
			vulEPos.push_back(54742379);
			vulSPos.push_back(54743695);
			vulEPos.push_back(54744188);
			vulSPos.push_back(54747235);
			vulEPos.push_back(54747485);
			vulSPos.push_back(54751549);
			vulEPos.push_back(54751850);
			vulSPos.push_back(54752116);
			vulEPos.push_back(54752368);
			vulSPos.push_back(54752267);
			vulEPos.push_back(54752619);
		}
		else if(m_sGene == "KIR2DL4"){
			// vulSPos.push_back(54803652);		//KIR2DL4
			// vulEPos.push_back(54803691);
			// vulSPos.push_back(54803891);
			// vulEPos.push_back(54803926);
			// vulSPos.push_back(54804793);
			// vulEPos.push_back(54805077);
			// vulSPos.push_back(54805951);
			// vulEPos.push_back(54806244);
			// vulSPos.push_back(54808833);
			// vulEPos.push_back(54808883);
			// vulSPos.push_back(54813125);
			// vulEPos.push_back(54813229);
			// vulSPos.push_back(54813690);
			// vulEPos.push_back(54813742);
			// vulSPos.push_back(54813842);
			// vulEPos.push_back(54814111);

			vulSPos.push_back(54803552);		//KIR2DL4 - expanded
			vulEPos.push_back(54803791);
			vulSPos.push_back(54803791);
			vulEPos.push_back(54804026);
			vulSPos.push_back(54804693);
			vulEPos.push_back(54805177);
			vulSPos.push_back(54805851);
			vulEPos.push_back(54806344);
			vulSPos.push_back(54808733);
			vulEPos.push_back(54808983);
			vulSPos.push_back(54813025);
			vulEPos.push_back(54813329);
			vulSPos.push_back(54813590);
			vulEPos.push_back(54813842);
			vulSPos.push_back(54813742);
			vulEPos.push_back(54814211);
		}
		else if(m_sGene == "KIR2DL5A" || m_sGene == "KIR2DL5B"){
			// vulSPos.push_back(54803658);		//KIR2DL5A~B
			// vulEPos.push_back(54803691);
			// vulSPos.push_back(54803891);
			// vulEPos.push_back(54803926);
			// vulSPos.push_back(54804793);
			// vulEPos.push_back(54805077);
			// vulSPos.push_back(54805951);
			// vulEPos.push_back(54806244);
			// vulSPos.push_back(54808833);
			// vulEPos.push_back(54808883);
			// vulSPos.push_back(54813125);
			// vulEPos.push_back(54813229);
			// vulSPos.push_back(54813690);
			// vulEPos.push_back(54813742);
			// vulSPos.push_back(54813842);
			// vulEPos.push_back(54814111);

			vulSPos.push_back(54803558);		//KIR2DL5A~B - expand
			vulEPos.push_back(54803791);
			vulSPos.push_back(54803791);
			vulEPos.push_back(54804026);
			vulSPos.push_back(54804893);
			vulEPos.push_back(54805177);
			vulSPos.push_back(54805851);
			vulEPos.push_back(54806344);
			vulSPos.push_back(54808733);
			vulEPos.push_back(54808983);
			vulSPos.push_back(54813025);
			vulEPos.push_back(54813329);
			vulSPos.push_back(54813590);
			vulEPos.push_back(54813842);
			vulSPos.push_back(54813742);
			vulEPos.push_back(54814211);
		}
		else if(m_sGene == "KIR2DP1"){
			// vulSPos.push_back(54755023);		//KIR2DP1
			// vulEPos.push_back(54755056);
			// vulSPos.push_back(54756114);
			// vulEPos.push_back(54756149);
			// vulSPos.push_back(54758608);
			// vulEPos.push_back(54758906);
			// vulSPos.push_back(54760432);
			// vulEPos.push_back(54760725);
			// vulSPos.push_back(54763891);
			// vulEPos.push_back(54763941);
			// vulSPos.push_back(54766477);
			// vulEPos.push_back(54766581);
			// vulSPos.push_back(54767044);
			// vulEPos.push_back(54767096);
			// vulSPos.push_back(54767195);
			// vulEPos.push_back(54767371);

			vulSPos.push_back(54754923);		//KIR2DP1 - expand
			vulEPos.push_back(54755156);
			vulSPos.push_back(54756014);
			vulEPos.push_back(54756249);
			vulSPos.push_back(54758508);
			vulEPos.push_back(54759006);
			vulSPos.push_back(54760332);
			vulEPos.push_back(54760825);
			vulSPos.push_back(54763791);
			vulEPos.push_back(54764041);
			vulSPos.push_back(54766377);
			vulEPos.push_back(54766681);
			vulSPos.push_back(54766944);
			vulEPos.push_back(54767196);
			vulSPos.push_back(54767095);
			vulEPos.push_back(54767471);
		}
		else if(m_sGene == "KIR2DS1" || m_sGene == "KIR2DS2" || m_sGene == "KIR2DS3" || m_sGene == "KIR2DS4" || m_sGene == "KIR2DS5"){
			// vulSPos.push_back(54832765);		//KIR2DS1~5
			// vulEPos.push_back(54832798);
			// vulSPos.push_back(54835079);
			// vulEPos.push_back(54835114);
			// vulSPos.push_back(54837576);
			// vulEPos.push_back(54837875);
			// vulSPos.push_back(54839428);
			// vulEPos.push_back(54839699);
			// vulSPos.push_back(54842868);
			// vulEPos.push_back(54842918);
			// vulSPos.push_back(54847184);
			// vulEPos.push_back(54847288);
			// vulSPos.push_back(54847751);
			// vulEPos.push_back(54847803);
			// vulSPos.push_back(54847902);
			// vulEPos.push_back(54847943);

			vulSPos.push_back(54832665);		//KIR2DS1~5 - expand
			vulEPos.push_back(54832898);
			vulSPos.push_back(54834979);
			vulEPos.push_back(54835214);
			vulSPos.push_back(54837476);
			vulEPos.push_back(54837975);
			vulSPos.push_back(54839228);
			vulEPos.push_back(54839899);
			vulSPos.push_back(54842768);
			vulEPos.push_back(54843018);
			vulSPos.push_back(54847084);
			vulEPos.push_back(54847388);
			vulSPos.push_back(54847651);
			vulEPos.push_back(54847903);
			vulSPos.push_back(54847802);
			vulEPos.push_back(54848043);
		}
		else if(m_sGene == "KIR3DL1"){
			// vulSPos.push_back(54816501);		//KIR3DL1
			// vulEPos.push_back(54816534);
			// vulSPos.push_back(54817534);
			// vulEPos.push_back(54817569);
			// vulSPos.push_back(54818315);
			// vulEPos.push_back(54818599);
			// vulSPos.push_back(54819713);
			// vulEPos.push_back(54820012);
			// vulSPos.push_back(54821565);
			// vulEPos.push_back(54821858);
			// vulSPos.push_back(54825028);
			// vulEPos.push_back(54825078);
			// vulSPos.push_back(54829361);
			// vulEPos.push_back(54829465);
			// vulSPos.push_back(54829928);
			// vulEPos.push_back(54829980);
			// vulSPos.push_back(54830099);
			// vulEPos.push_back(54830275);

			vulSPos.push_back(54816401);		//KIR3DL1 - expand
			vulEPos.push_back(54816634);
			vulSPos.push_back(54817434);
			vulEPos.push_back(54817669);
			vulSPos.push_back(54818215);
			vulEPos.push_back(54818699);
			vulSPos.push_back(54819613);
			vulEPos.push_back(54820112);
			vulSPos.push_back(54821465);
			vulEPos.push_back(54821958);
			vulSPos.push_back(54824928);
			vulEPos.push_back(54825178);
			vulSPos.push_back(54829261);
			vulEPos.push_back(54829565);
			vulSPos.push_back(54829828);
			vulEPos.push_back(54823080);
			vulSPos.push_back(54839999);
			vulEPos.push_back(54830375);
		}
		else if(m_sGene == "KIR3DL2"){
			// vulSPos.push_back(54850476);		//KIR3DL2
			// vulEPos.push_back(54850509);
			// vulSPos.push_back(54851220);
			// vulEPos.push_back(54851255);
			// vulSPos.push_back(54851998);
			// vulEPos.push_back(54852282);
			// vulSPos.push_back(54853747);
			// vulEPos.push_back(54854046);
			// vulSPos.push_back(54855619);
			// vulEPos.push_back(54855912);
			// vulSPos.push_back(54859079);
			// vulEPos.push_back(54859129);
			// vulSPos.push_back(54865805);
			// vulEPos.push_back(54865909);
			// vulSPos.push_back(54866370);
			// vulEPos.push_back(54866422);
			// vulSPos.push_back(54866522);
			// vulEPos.push_back(54866731);

			vulSPos.push_back(54850376);		//KIR3DL2 - expand
			vulEPos.push_back(54850609);
			vulSPos.push_back(54851120);
			vulEPos.push_back(54851355);
			vulSPos.push_back(54851898);
			vulEPos.push_back(54852382);
			vulSPos.push_back(54853647);
			vulEPos.push_back(54854146);
			vulSPos.push_back(54855519);
			vulEPos.push_back(54856012);
			vulSPos.push_back(54858979);
			vulEPos.push_back(54859229);
			vulSPos.push_back(54865705);
			vulEPos.push_back(54866009);
			vulSPos.push_back(54866270);
			vulEPos.push_back(54866522);
			vulSPos.push_back(54866422);
			vulEPos.push_back(54866831);
		}
		else if(m_sGene == "KIR3DL3"){
			// vulSPos.push_back(54724497);		//KIR3DL3
			// vulEPos.push_back(54724530);
			// vulSPos.push_back(54725247);
			// vulEPos.push_back(54725282);
			// vulSPos.push_back(54726053);
			// vulEPos.push_back(54726337);
			// vulSPos.push_back(54727611);
			// vulEPos.push_back(54727910);
			// vulSPos.push_back(54729493);
			// vulEPos.push_back(54729786);
			// vulSPos.push_back(54735253);
			// vulEPos.push_back(54735357);
			// vulSPos.push_back(54735820);
			// vulEPos.push_back(54735872);
			// vulSPos.push_back(54735971);
			// vulEPos.push_back(54736096);

			vulSPos.push_back(54724397);		//KIR3DL3 - expand
			vulEPos.push_back(54724630);
			vulSPos.push_back(54725147);
			vulEPos.push_back(54725382);
			vulSPos.push_back(54725953);
			vulEPos.push_back(54726437);
			vulSPos.push_back(54727511);
			vulEPos.push_back(54728010);
			vulSPos.push_back(54729393);
			vulEPos.push_back(54729886);
			vulSPos.push_back(54735153);
			vulEPos.push_back(54735457);
			vulSPos.push_back(54735720);
			vulEPos.push_back(54735972);
			vulSPos.push_back(54736071);
			vulEPos.push_back(54736196);
		}
		else if(m_sGene == "KIR3DP1"){
			// vulSPos.push_back(54786355);		//KIR3DP1
			// vulEPos.push_back(54786388);
			// vulSPos.push_back(54770849);
			// vulEPos.push_back(54770884);
			// vulSPos.push_back(54786463);
			// vulEPos.push_back(54786747);
			// vulSPos.push_back(54788198);
			// vulEPos.push_back(54788497);
			// vulSPos.push_back(54790025);
			// vulEPos.push_back(54790318);

			vulSPos.push_back(54786255);		//KIR3DP1 - expand
			vulEPos.push_back(54786488);
			vulSPos.push_back(54770749);
			vulEPos.push_back(54770984);
			vulSPos.push_back(54786363);
			vulEPos.push_back(54786847);
			vulSPos.push_back(54788098);
			vulEPos.push_back(54788597);
			vulSPos.push_back(54789925);
			vulEPos.push_back(54790418);
		}
		else if(m_sGene == "KIR3DS1"){
			// vulSPos.push_back(54832765);		//KIR3DS1
			// vulEPos.push_back(54832798);
			// vulSPos.push_back(54835079);
			// vulEPos.push_back(54835114);
			// vulSPos.push_back(54804793);
			// vulEPos.push_back(54805077);
			// vulSPos.push_back(54837576);
			// vulEPos.push_back(54837875);
			// vulSPos.push_back(54839428);
			// vulEPos.push_back(54839699);
			// vulSPos.push_back(54842868);
			// vulEPos.push_back(54842918);
			// vulSPos.push_back(54847184);
			// vulEPos.push_back(54847288);
			// vulSPos.push_back(54847751);
			// vulEPos.push_back(54847803);
			// vulSPos.push_back(54847902);
			// vulEPos.push_back(54847909);

			vulSPos.push_back(54832665);		//KIR3DS1 - expand
			vulEPos.push_back(54832898);
			vulSPos.push_back(54834979);
			vulEPos.push_back(54835214);
			vulSPos.push_back(54804693);
			vulEPos.push_back(54805177);
			vulSPos.push_back(54837476);
			vulEPos.push_back(54837975);
			vulSPos.push_back(54839328);
			vulEPos.push_back(54839799);
			vulSPos.push_back(54842768);
			vulEPos.push_back(54843018);
			vulSPos.push_back(54847084);
			vulEPos.push_back(54847388);
			vulSPos.push_back(54847651);
			vulEPos.push_back(54847903);
			vulSPos.push_back(54847802);
			vulEPos.push_back(54848009);

			// vulSPos.push_back(50000000);		//KIR3DS1 - test
			// vulEPos.push_back(60000000);
		}
		// if(m_sGene == "HLA-A" || m_sGene == "HLA-B" || m_sGene == "HLA-C")
		// {
		// 	vulSPos.push_back(29942554);		//HLA-A
		// 	vulEPos.push_back(29942626);
		// 	vulSPos.push_back(29942757);
		// 	vulEPos.push_back(29943026);
		// 	vulSPos.push_back(29943268);
		// 	vulEPos.push_back(29943543);
		// 	vulSPos.push_back(29944122);
		// 	vulEPos.push_back(29944397);
		// 	vulSPos.push_back(29944500);
		// 	vulEPos.push_back(29944616);
		// 	vulSPos.push_back(29945059);
		// 	vulEPos.push_back(29945091);
		// 	vulSPos.push_back(29945234);
		// 	vulEPos.push_back(29945281);
		// 	vulSPos.push_back(29945451);
		// 	vulEPos.push_back(29945455);		
			
		// 	vulSPos.push_back(31269169);		//HLA-C
		// 	vulEPos.push_back(31269173);
		// 	vulSPos.push_back(31269338);
		// 	vulEPos.push_back(31269385);
		// 	vulSPos.push_back(31269493);
		// 	vulEPos.push_back(31269525);
		// 	vulSPos.push_back(31269966);
		// 	vulEPos.push_back(31270085);
		// 	vulSPos.push_back(31270210);
		// 	vulEPos.push_back(31270485);
		// 	vulSPos.push_back(31271073);
		// 	vulEPos.push_back(31271348);
		// 	vulSPos.push_back(31271599);
		// 	vulEPos.push_back(31271868);
		// 	vulSPos.push_back(31271999);
		// 	vulEPos.push_back(31272071);		
			
		// 	vulSPos.push_back(31354483);		//HLA-B
		// 	vulEPos.push_back(31354526);
		// 	vulSPos.push_back(31354633);
		// 	vulEPos.push_back(31354665);
		// 	vulSPos.push_back(31355107);
		// 	vulEPos.push_back(31355223);
		// 	vulSPos.push_back(31355317);
		// 	vulEPos.push_back(31355592);
		// 	vulSPos.push_back(31356167);
		// 	vulEPos.push_back(31356442);
		// 	vulSPos.push_back(31356688);
		// 	vulEPos.push_back(31356957);
		// 	vulSPos.push_back(31357086);
		// 	vulEPos.push_back(31357158);		
		// }
		// else if(m_sGene == "HLA-DRB1" || m_sGene == "HLA-DQB1" || m_sGene == "HLA-DPB1" || m_sGene == "HLA-DRB5"
		// 	|| m_sGene == "HLA-DRA" || m_sGene == "HLA-DQA1" || m_sGene == "HLA-DOB" || m_sGene == "HLA-DMB"
		// 	|| m_sGene == "HLA-DMA" || m_sGene == "HLA-DOA" || m_sGene == "HLA-DPA1")
		// {
		// 	vulSPos.push_back(32439951);		//DRA
		// 	vulEPos.push_back(32443910);		
		// 	vulSPos.push_back(32517739);		//DRB5
		// 	vulEPos.push_back(32530224);		
		// 	vulSPos.push_back(32579091);		//DRB1
		// 	vulEPos.push_back(32589742);		
		// 	vulSPos.push_back(32637459);		//DQA1
		// 	vulEPos.push_back(32642764);		
		// 	vulSPos.push_back(32660236);		//DQB1
		// 	vulEPos.push_back(32666607);		
		// 	vulSPos.push_back(32813215);		//DOB
		// 	vulEPos.push_back(32816951);		
		// 	vulSPos.push_back(32934971);		//DMB
		// 	vulEPos.push_back(32940807);		
		// 	vulSPos.push_back(32948864);		//DMA
		// 	vulEPos.push_back(32953036);		
		// 	vulSPos.push_back(33006838);		//DOA
		// 	vulEPos.push_back(33009536);		
		// 	vulSPos.push_back(33068650);		//DPA1
		// 	vulEPos.push_back(33073570);		
		// 	vulSPos.push_back(33076042);		//DPB1
		// 	vulEPos.push_back(33086238);		
		// }
		// else
		// {
		// 	vulSPos.push_back(29723464);		//HLA-F
		// 	vulEPos.push_back(29727174);		
		// 	vulSPos.push_back(29827845);		//HLA-G
		// 	vulEPos.push_back(29830382);		
		// 	vulSPos.push_back(30489532);		//HLA-E
		// 	vulEPos.push_back(30492581);		
		// 	vulSPos.push_back(31403633);		//MICA
		// 	vulEPos.push_back(31415139);		
		// 	vulSPos.push_back(31498194);		//MICB
		// 	vulEPos.push_back(31498263);		
		// 	vulSPos.push_back(32828855);		//TAP2
		// 	vulEPos.push_back(32838233);		
		// 	vulSPos.push_back(32845579);		//TAP1
		// 	vulEPos.push_back(32853636);		
		// }
	}
	else		
	{
		throw std::logic_error("Reference version is not correct");
	}

	return false;
}







