#include "hla.h"

pthread_mutex_t mutex_mapping = PTHREAD_MUTEX_INITIALIZER;


bool CHLA_SCAN::Mapping(vector<string> &vsRead, vector<IMGT> &vIMGT)
{

	if(m_bIsDebug == true)	cout << "\t- # of total reads:      " << vsRead.size() << endl;


	for(unsigned long i=0; i<vIMGT.size(); i++)
	{
		//make index per exon
		string sText = "#";
		for(unsigned long j=0; j<vIMGT[i].vsExonSeq.size(); j++)
		{
			sText += vIMGT[i].vsExonSeq[j] + "#";
		}
		//create sub region for parallel
		MAPPING_THREAD temp_thread;
		temp_thread.HLA_SCAN = this;
		temp_thread.sText = sText;
		temp_thread.ulTypeIdx = i;
        //cout << "sText" << sText << endl;

		vector<MAPPING_THREAD> vMAP_THREAD;
		for(int j=0; j<(int)m_ulCntThread; j++)
            vMAP_THREAD.push_back(temp_thread);
            //cout << "temp_thread : " << temp_thread.ulTypeIdx << endl; 
	
		//calc depth
		pthread_t* thread_handles;
		thread_handles = new pthread_t[m_ulCntThread];
		for(unsigned long k=0; k<m_ulCntThread; k++)
		{
			vMAP_THREAD[k].ulThreadIdx = k;
			pthread_create(&thread_handles[k], NULL, Mapping_helper, (void*)&vMAP_THREAD[k]);
		}
		for(unsigned long k=0; k<m_ulCntThread; k++)
		{
			pthread_join(thread_handles[k], NULL);
		}
		delete [] thread_handles;
	}
	return false;
}

void* CHLA_SCAN::AlignPattern(string sText, unsigned long ulTypeIdx, unsigned long ulThreadIdx)
{
    //cout << "Alignpattern in " << endl;
	//Init
	unsigned long ulSIdx = (m_vsRead.size()/m_ulCntThread)*ulThreadIdx;
	unsigned long ulEIdx = (m_vsRead.size()/m_ulCntThread)*(ulThreadIdx+1)-1;


	if(ulThreadIdx == m_ulCntThread-1)	ulEIdx = m_vsRead.size()-1;
	
	//make SA
	vector<string> vsSA;
	MakeSA(sText, vsSA);		

	//get exon S/E pos
	vector<unsigned long> vulSPos;
	vector<unsigned long> vulEPos;
	vulSPos.push_back(1);
    
    //cout << "vulSPos  :: "<< vulSPos.size() << endl;
    //cout << "vulEPos  :: "<< vulEPos.size() << endl;
	for(unsigned long i=1; i<sText.size(); i++)
	{
		if(sText[i] == '#' && i != sText.size()-1)	vulSPos.push_back(i+1);
		if(sText[i] == '#')				vulEPos.push_back(i-1);
	}

	
	//find pattern
	unsigned long ulPatternLen = 40;
	for(unsigned long i=ulSIdx; i<=ulEIdx; i++)
	{
        //cout << i << "th m_vsRead.size : " << m_vsRead[i].size() << endl;
		if(m_vsRead[i].size() < ulPatternLen)	continue;
		int nFound = SearchSA(m_vsRead[i], vsSA);		//find 100% matched pos
		int nExonIdx = -1;
		int nSPos = -1;
		int nEPos = -1;
		int nMPos = -1;
	
		bool bIsFound = false;
		if(nFound != -1)	//100% matched
		{
			//store read
			for(unsigned long j=0; j<vulSPos.size(); j++)
			{
				if((int)vulSPos[j] <= nFound && nFound <= (int)vulEPos[j])
				{
					nExonIdx = j;
					nSPos = nFound - (int)vulSPos[j];
					nEPos = nSPos + (int)m_vsRead[i].size() -1;
					nMPos = nSPos + (int)m_vsRead[i].size()/2;
					break;
				}
			}
			pthread_mutex_lock(&mutex_mapping);
        
            //cout << "Perfect match " << endl;
			m_vType[ulTypeIdx].CalcRead(i, nExonIdx, nSPos, nMPos, nEPos);
			pthread_mutex_unlock(&mutex_mapping);
			bIsFound = true;
		}
		else			//No 100% matched
		{
			string sPat1 = m_vsRead[i].substr(0,ulPatternLen);
			string sPat2 = m_vsRead[i].substr(m_vsRead[i].size()-ulPatternLen);

			int nFound1 = SearchSA(sPat1, vsSA);
			int nFound2 = SearchSA(sPat2, vsSA);
			if((size_t)nFound1 != std::string::npos)		//sub-read matched 
			{
				for(unsigned long j=ulPatternLen; j<m_vsRead[i].size(); j++)
				{
					if(sText[nFound1+j] == '#')		//soft clip(right)
					{
						for(unsigned long k=0; k<vulSPos.size(); k++)
						{
							if((int)vulSPos[k] <= nFound1 && nFound1 <= (int)vulEPos[k])
							{
								nExonIdx = k;
								nSPos = nFound1 - (int)vulSPos[k];
								nEPos = nSPos + j - 1;
								nMPos = nSPos + (int)m_vsRead[i].size()/2;
								break;
							}
						}

						//store
						pthread_mutex_lock(&mutex_mapping);
                        //cout << "not Perfect match " << endl;
						m_vType[ulTypeIdx].CalcRead(i, nExonIdx, nSPos, nMPos, nEPos);
						pthread_mutex_unlock(&mutex_mapping);
						bIsFound = true;
						break;
					}
					else if(m_vsRead[i][j] == sText[nFound1+j])	continue;
					else						break;
				}
			}	
			else if((size_t)nFound2 != std::string::npos)		//sub-read matched
			{
				for(int j=(int)m_vsRead[i].size()-ulPatternLen-1; j>=0; j--)
				{
					if(sText[nFound2+j-(m_vsRead[i].size()-ulPatternLen)] == '#')	//soft clip(right)
					{
						for(unsigned long k=0; k<vulSPos.size(); k++)
						{
							if((int)vulSPos[k] <= nFound2 && nFound2 <= (int)vulEPos[k])
							{
								nExonIdx = k;
								nSPos = 0;
								nEPos = nSPos + ((int)m_vsRead[i].size() - j - 1) - 1;
								nMPos = nEPos - (int)m_vsRead[i].size()/2;
								break;
							}
						}
						//store
						pthread_mutex_lock(&mutex_mapping);
                        //cout << "xmmmmmmmmm........ match " << endl;
						m_vType[ulTypeIdx].CalcRead(i, nExonIdx, nSPos, nMPos, nEPos);
						pthread_mutex_unlock(&mutex_mapping);
						bIsFound = true;
						break;
					}
					else if(m_vsRead[i][j] == sText[nFound2+j-(m_vsRead[i].size()-ulPatternLen)])	continue;
					else						break;
				}
			}
		}

		if(bIsFound == false)
		{

			string sRead = "";
			sRead.reserve(200);
			for(int j=(int)m_vsRead[i].size()-1; j>=0; j--)		
			{
				if(m_vsRead[i][j] == 'A')	sRead.push_back('T');
				else if(m_vsRead[i][j] == 'C')	sRead.push_back('G');
				else if(m_vsRead[i][j] == 'G')	sRead.push_back('C');
				else if(m_vsRead[i][j] == 'T')	sRead.push_back('A');
				else				sRead.push_back('N');
			}
			int nFound = SearchSA(sRead, vsSA);		//find 100% matched pos
			int nExonIdx = -1;
			int nSPos = -1;
			int nEPos = -1;
			int nMPos = -1;

			if(nFound != -1)	//100% matched
			{
				//store read
				for(unsigned long j=0; j<vulSPos.size(); j++)
				{
					if((int)vulSPos[j] <= nFound && nFound <= (int)vulEPos[j])
					{
						nExonIdx = j;
						nSPos = nFound - (int)vulSPos[j];
						nEPos = nSPos + (int)sRead.size() -1;
						nMPos = nSPos + (int)sRead.size()/2;
						break;
					}
				}
				pthread_mutex_lock(&mutex_mapping);
                //cout << "Perfect match " << endl;
				m_vType[ulTypeIdx].CalcRead(i, nExonIdx, nSPos, nMPos, nEPos);
				pthread_mutex_unlock(&mutex_mapping);
			}

			else			//No 100% matched
			{
				string sPat1 = sRead.substr(0,ulPatternLen);
				string sPat2 = sRead.substr(sRead.size()-ulPatternLen);
				
				int nFound1 = SearchSA(sPat1, vsSA);
				int nFound2 = SearchSA(sPat2, vsSA);
                //cout << " nFound 1 : " << nFound1 << endl;
                //cout << " nFound 2 : " << nFound2 << endl;

				if((size_t)nFound1 != std::string::npos)		//sub-read matched 
				{
					for(unsigned long j=ulPatternLen; j<sRead.size(); j++)
					{
						if(sText[nFound1+j] == '#')		//soft clip(right)
						{
							for(unsigned long k=0; k<vulSPos.size(); k++)
							{
								if((int)vulSPos[k] <= nFound1 && nFound1 <= (int)vulEPos[k])
								{
									nExonIdx = k;
									nSPos = nFound1 - (int)vulSPos[k];
									nEPos = nSPos + j - 1;
									nMPos = nSPos + (int)sRead.size()/2;
									break;
								}
							}
							//store
							pthread_mutex_lock(&mutex_mapping);
                            //cout << "not Perfect match " << endl;
							m_vType[ulTypeIdx].CalcRead(i, nExonIdx, nSPos, nMPos, nEPos);
							pthread_mutex_unlock(&mutex_mapping);
							break;
						}
						else if(sRead[j] == sText[nFound1+j])	continue;
						else						break;
					}
				}
				else if((size_t)nFound2 != std::string::npos)		//sub-read matched
				{
					for(int j=(int)sRead.size()-ulPatternLen-1; j>=0; j--)
					{
						if(sText[nFound2+j-(sRead.size()-ulPatternLen)] == '#')	//soft clip(right)
						{
							for(unsigned long k=0; k<vulSPos.size(); k++)
							{
								if((int)vulSPos[k] <= nFound2 && nFound2 <= (int)vulEPos[k])
								{
									nExonIdx = k;
									nSPos = 0;
									nEPos = nSPos + ((int)sRead.size() - j - 1) - 1;
									nMPos = nEPos - (int)sRead.size()/2;
									break;
								}
							}

							//store
							pthread_mutex_lock(&mutex_mapping);
							//cout << i << "\t" << nExonIdx << "\t" << nSPos << "\t" << nMPos << "\t" << nEPos << endl;
                            //cout << "xmmmmmm................... match " << endl;
							m_vType[ulTypeIdx].CalcRead(i, nExonIdx, nSPos, nMPos, nEPos);
							pthread_mutex_unlock(&mutex_mapping);
							break;
						}
						else if(sRead[j] == sText[nFound2+j-(sRead.size()-ulPatternLen)])	continue;
						else						break;
					}

				}
			}
		}
	}

	return (void*)0;
}




int CHLA_SCAN::SearchSA(string sPat, vector<string> &vsSA)
{
	if(vsSA.size() == 0)	throw std::logic_error("SA size = 0");

	int nSIdx = 0;
	int nEIdx = vsSA.size()-1;

	//binary search
	while(1)
	{
		int nKey = (nSIdx+nEIdx)/2;
	    //cout << "nKey : " << nKey << endl;	
    
		for(int i=0; i<(int)sPat.size(); i++)
		{
			
            //cout << "i : " << i << "  / sPat.size : " << sPat.size()-1 << endl;
            //cout << "sPat[i] : " << sPat[i] << endl;
		    //cout << "vsSA[i] : " << vsSA[nKey][i] << endl;	
            //cout << "vsSA[nKey].size : " << vsSA[nKey].size() << endl;
            //cout << "sPat : " << sPat << endl;
		    //cout << "vsSA : " << vsSA[nKey] << endl;	
			if(sPat[i] == vsSA[nKey][i] && i == (int)sPat.size()-1)			
			{
                //cout << "pass " << endl;
				return vsSA.size() - vsSA[nKey].size();
			}
			else if(sPat[i] == vsSA[nKey][i] && i == (int)vsSA[nKey].size()-1)	
			{
				nSIdx = nKey+1;
				break;
			}
			else if(sPat[i] < vsSA[nKey][i])
			{
				nEIdx = nKey-1;
				break;
			}
			else if(sPat[i] > vsSA[nKey][i])
			{
				nSIdx = nKey+1;
				break;
			}
		}
		if(nSIdx > nEIdx)	break;
	}
	return -1;
}

bool CHLA_SCAN::MakeSA(string sText, vector<string> &vsSA)
{
	//Create Suffix Array
	for(unsigned long i=0; i<sText.size(); i++)		vsSA.push_back(sText.substr(i));
	
	//for(unsigned long i=0; i<vsSA.size(); i++)	cout << "MakeSA:: before  " << i << " :: vsSA[i] : " << vsSA[i] << endl;
	sort(vsSA.begin(), vsSA.end());

	//for(unsigned long i=0; i<vsSA.size(); i++)	cout << "MakeSA:: sorted   "<< i << " :: vsSA[i] : " << vsSA[i] << endl;
    
    //cout << "----------------------------------------" << endl;
	return false;
}














bool CHLA_SCAN::ReadSeqDb(string sSeqDb, string sGene, vector<IMGT> &vIMGT)
{
	//read hlaDB
    
	ifstream fin;
	fin.open(sSeqDb.c_str());
	if(!fin.is_open())	throw std::logic_error("Seq DB does not exists");

	vIMGT.reserve(5000);
	string sLine;
	IMGT IMGTs;
	bool bIsGene = false;

    //sline is hlaDB
	while(getline(fin, sLine) && sLine.size() > 0)
	{
		string sTempGene = "";
		string sTempExon = "";
		string sTempId = "";
		if(sLine[0] == '#')
		{
			if(IMGTs.vsExonSeq.size() != 0)
			{
				vIMGT.push_back(IMGTs);
				IMGTs.sId = "";
				IMGTs.vsExonSeq.clear();
				IMGTs.vsExonName.clear();
			}
            
            //ulMarker is a allele id which characterized by *
			unsigned long ulMarker = sLine.find_first_of("*");
			sTempGene = sLine.substr(1,ulMarker-1);
			sTempId = sLine.substr(ulMarker+1);
            
            //cout << "sLine_1 : " << sLine << endl ;
            //cout << "sTempGene : " << sTempGene << endl ;
            //cout << "sTempId : " << sTempId << endl ;
             
			if(sTempGene == sGene)		
			{
				bIsGene = true;	
				IMGTs.sId = sTempId;	
			}
			else				bIsGene = false;

		}
		else if(sLine[0] == '>' && bIsGene == true)
		{
			IMGTs.vsExonName.push_back(sLine.substr(1));
			IMGTs.vsExonSeq.push_back("");
            //cout << "sLine_2 : " << sLine << endl ;
            //cout << "sLine_substr(1) : " << sLine.substr(1) << endl ;
		}
		else if(bIsGene == true)
		{
			IMGTs.vsExonSeq[IMGTs.vsExonSeq.size()-1] += sLine;	
            //cout << "sLine_3 : " << sLine << endl ;
            //cout << "vsExonSeq.size : " << IMGTs.vsExonSeq.size()-1 << endl ;
		}

	}
	// 250116 jwkoo add code. 
	// fix to last haplotype not push.
	if (IMGTs.vsExonSeq.size() != 0){
		vIMGT.push_back(IMGTs);
	}

	return false;
}





























