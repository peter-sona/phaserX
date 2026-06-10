### HAPLOscan 추가 인수인계 사항

#### 1. 개발 History(아는 부분 까지)

##### (1) HAPLOscan
- HLAscan - 이전에 개발된 레거시 버전
- NGS-ARS 서비스에서 쓰는 버전

```
이전 버전 릴리즈 노트
Developed by Sunho Lee in Syntekabio.corp

Version         Content Upgrades
-------         ----------------------------------------------------------------------------
v1.0            1. considering OTGC and depth
                2. best performance for Cha Hospital 0003.samples
                3. not good performance for 1000G(selected by HLAReporter) samples

v2.0            1. considering even distribution
                2. phasing issue

v2.1            1. more sophisticated algorithm for phasing issue
                2. filter out low score
                3. Data : using bwa-mem

v3.0            1. considering even distribution
                2. select dominant group

v4.0            Final version (paper)

v4.1            Add a visualization

v5.0            1. Availble reference_v38
                2. Optimization I/O (No use bwa-mem)
                3. Merge sub tools to one tool

r_v2.1.1        1. copy from v5.0
r_v2.1.2        1. modify program errors
r_v2.1.3        1. modify program errors (CalcRead())
r_v2.1.4        1. length of read cutoff = fixed value(90) -> make an option(-f)
```
---
- 2024년 1월 부터 HLAscan, KIRscan, ABOscan 관련 개발 시작
```
# HLAscan

### 2024.08.20 Updated
### Updated by Jiwan Koo in Syntekabio.corp

- HLAscan_r_v2.1.4 소스코드 기반
- HLAscan v2.2.0로 PaaS 서비스 버전 명명
- HLA 이전 버전 DB : IMGT/HLA 3.21.0 기반
- HLA 최신 버전 DB : IMGT/HLA 3.54.0 기반
- 결과 안정성 문제로 현재 이전 버전 DB 사용
```

```
# KIRscan

### Updated by Jiwan Koo in Syntekabio.corp
### Updated by Jaewoong Min in Syntekabio.corp

- HLAscan_r_v2.1.4 소스코드 기반
- KIRscan v2.2.0로 SaaS 서비스 버전 명명
- KIR 최신 버전 DB : IMGT/KIR 2.13.0 기반
```

```
# ABOscan

### Updated by Jiwan Koo in Syntekabio.corp
### Updated by Jaewoong Min in Syntekabio.corp


- HLAscan_r_v2.1.4 소스코드 기반
- ABOscan v2.2.0로 SaaS 서비스 버전 명명, ## 이전 버전 릴리즈 노트
- ABO 최신 버전 DB : ABO DB
```

##### (2) CYPscan
- 기존 개발자: 이슬기 전문연구원
- 기존 개발 버전으로 **논문화** 시도
- GetRM, Hapmap bam 파일 데이터를 정답 셋으로 하여 cyp 타입을 결정하는 다른 tools과 비교하는 형태로 논문 수행
- 기존 개발자의 최종 버전: /PTSCAN6/jwkoo/100.develop/102.haplotyping/cypscan_v0.9_sglee/240528_latest
- 해당 코드를 인계받은 후, 알고리즘 파트는 건드리지 않고, 실행 관련 내용만 수정
- 코드 내 하드코딩 되어있는 파일 경로들을 input 파라미터로 지정하는 작업
- 코드 컴파일러가 뱉는 경고 및 오류 코드 수정 작업 진행
- python 코드 실행을 위한 실행 환경 보수

```
- CYPscan_v0.9 소스코드 기반
- CYPscan v0.9.9로 SaaS 서비스 버전 명명, ## 이전 버전 릴리즈 노트
- 컴파일 할 경우, ubuntu에선 “libbiofiles.a” 라이브러리 파일로 인해 컴파일이 되지 않는 에러 확인
- centos에서 할 경우 이상 없음
- python 3.11 기준으로 CYPscan 컴파일 진행.

- 다음 python 라이브러리가 필요함
  - numpy==1.26.4
  - pandas==1.5.3

- 테스트 실행시 .bashrc 부분에 다음 명령어가 필요함
# export LD_LIBRARY_PATH={conda 환경경로}/lib:LD_LIBRARY_PATH
export LD_LIBRARY_PATH=/workspace/jwkoo/envs/haploscan/lib:$LD_LIBRARY_PATH
```

---

##### (3) 데이터베이스 reference
- DB는 특정 Gene의 Reference Sequence 형태로 저장된 파일
- HLA, KIR, CYP, ABO, DB 래퍼런스 사이트 존재.
- KIR, ABO/RH DB의 경우, 민재웅 책임연구원이 독자적으로 구축
  
1. [IPD-IMGT/hla](https://www.ebi.ac.uk/ipd/imgt/hla/)  
- HLAscan 에서 사용하는 DB의 래퍼런스 사이트
- 기존 HLAscan 논문의 버전은 IMGT/HLA 3.21.0 기반  
- 사이트 내 최신 버전은 25년 4월 기준 3.60.0

2. [IPD/kir](https://www.ebi.ac.uk/ipd/kir)
- KIRscan 에서 사용하는 DB의 래퍼런스 사이트
- 프로그램 내 사용된 DB 버전은 2.13.0 기반

3. [PharmVar](https://www.pharmvar.org/genes)
- CYPscan에서 사용하는 DB의 래퍼런스 사이트
- 프로그램 내 사용된 DB 버전은 6.0 기반

4. [BloodGroupDatabase](https://bloodgroupdatabase.org/groups/)
- ABOscan에서 사용하는 DB의 래퍼런스 사이트
- DB 버전의 대한 정보가 나오지 않음

---

##### (4) Input 정보
1. BAM 파일
```
# 정답 셋 BAM 파일
HLA 1000G 정답셋: /PTSCAN7/jwkoo/HLAscan/1000G_GRCh38_WGS_correctset
KIR Cellline 정답셋: /PTSCAN7/jwkoo/KIRscan/cellline
CYP GetRM 정답셋: /PTSCAN7/jwkoo/CYPscan/1000G_GRCh38_WGS_GetRM
CYP Trio 정답셋: /PTSCAN7/jwkoo/CYPscan/Trio_Bam_sorted

# 기타 BAM 파일 데이터셋
1000G(1kg): /PTSCAN8/1000G/RAW_DATA
1000K(1kk): /PTSCAN2/PTSCAN/1000K/RAW_DATA
ADNI: /PTSCAN2/PTSCAN/ADNI/RAW_DATA
MDD: /PTSCAN7/bk_MDD/RAW_DATA
```

---

2. HAPLOscan Input 파일 구조
- DB,Range,Exon 파일 위치
```
# 유전체팀 개발 서버
/PTSCAN6/jwkoo/300.toolbox/db/haploscan/1.0.0

# 1.140 개발 서버
/toolbox/db/haploscan/1.0.0
```

- DB 파일 구성은 유전자 단위로 구성되어 있음
- HLA,KIR,ABO 관련 유전자 파일 존재
- CYP DB는 따로 운영됨
```
# HLA DB
├── HLA-A.db
├── HLA-A.exon
├── HLA-A.range
...

# KIR DB
├── KIR2DL1.db
├── KIR2DL1.exon
├── KIR2DL1.range
...

# ABO/RH DB
├── ABO.db
├── ABO.exon
├── ABO.range
├── RHD.db
├── RHD.exon
├── RHD.range
```

- .db 파일: haplotype 명칭 및 read mapping을 위한 fasta sequence 존재
```
1 #HLA-A*02:202 => type 명칭
2 >EX1 => fasta sequence 존재하지 않을 경우 N으로 표현
3 NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN
4 NNNNNNNNNNNNN
5 >EX2 => fasta sequence 존재
6 GCTCTCACTCCATGAGGTATTTCTTCACATCCGTGTCCCGGCCCGGCCGCGGGGAGCCCC
7 GCTTCATCGCAGTGGGCTACGTGGACGACACGCAGTTCGTGCGGTTCGACAGCGACGCCG
8 CGAGCCAGAGGATGGAGCCGCGGGCGCCGTGGATAGAGCAGGAGGGTCCGGAGTATTGGG
9 ACGGGGAGACACGGAAAGTGAAGGCCCACTCACAGACTCACCGAGTGGACCTGGGGACCC
10 TGCGCGGCTACTACAACCAGAGCGAGGCCG
11 >EX3
12 GTTCTCACACCGTCCAGAGGATGTATGGCTGCGACGTGGGGTCGGACTGGCGCTTCCTCC
13 GCGGGTACCACCAGTACGCCTACGACGGCAAGGATTACATCGCCCTGAAAGAGGACCTGC
14 GCTCTTGGACCGCGGCGGACATGGCAGCTCAGACCACCAAGCACAAGTGGGAGGCGGCCC
15 ATGTGGCGGAGCAGTTGAGAGCCTACCTGGAGGGCACGTGCCTGGAGTGGCTCCGCAGAT
16 ACCTGGAGAACGGGAAGGAGACGCTGCAGCGCACGG
17 >EX4
18 NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN
19 NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN
20 NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN
21 NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN
22 NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN
23 >EX5
24 NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN
25 NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN
26 >EX6
27 NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN
28 >EX7
29 NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN
30 >EX8
31 NNNNN
```

- .range 파일: read mapping을 위한 range 파일
- header 밑으로 Exon1~N 순서 이며, sequence의 start, end position 표현
```
1 Gene    Contig  Start   End
2 HLA-A   chr6    29942554    29942626 => Exon1의 range
3 HLA-A   chr6    29942757    29943026
4 HLA-A   chr6    29943268    29943543
5 HLA-A   chr6    29944122    29944397
6 HLA-A   chr6    29944500    29944616
7 HLA-A   chr6    29945059    29945091
8 HLA-A   chr6    29945234    29945281
9 HLA-A   chr6    29945451    29945455 => Exon8의 range
```

- .exon 파일: Exon의 중요도 표현 파일
- HLAscan에서 존재하는 중요도 알고리즘 방식
- 코드 분석 결과, Major 영역에서 스코어를 x2 하여 더 중요한 Exon에 가산점 부과
- 0 or 1 Flag 방식으로 Major, Minor, Out 표현
```
1 Gene    Exon    Major   Minor   Out => Major가 해당 Gene에서 중요하게 작용하는 Exon번호 임을 표시
2 HLA-A   1   0   0   1
3 HLA-A   2   1   0   0
4 HLA-A   3   1   0   0
5 HLA-A   4   0   1   0
6 HLA-A   5   0   1   0
7 HLA-A   6   0   0   1
8 HLA-A   7   0   0   1
9 HLA-A   8   0   0   1
```

#### 2. HAPLOscan 코드 구조
##### (1) HAPLOscan 파일 구조
```
├── bin                => 실행 파일 생성 디렉토리
└── HAPLOscan          => 실행 파일
├── header             => 헤더 파일, lib 디렉토리 내 libbiofiles.a에 라이브러리 파일과 연동된 것으로 보임
│   ├── bam
│   │   ├── bam2bcf.h
│   │   ├── bam_endian.h
│   │   ├── bam_file.h
│   │   ├── bam.h
│   │   ├── bcftools
│   │   │   └── bcf.h
│   │   ├── bgzf.h
│   │   ├── errmod.h
│   │   ├── faidx.h
│   │   ├── kaln.h
│   │   ├── khash.h
│   │   ├── knetfile.h
│   │   ├── kprobaln.h
│   │   ├── kseq.h
│   │   ├── ksort.h
│   │   ├── kstring.h
│   │   ├── razf.h
│   │   ├── sam.h
│   │   ├── sam_header.h
│   │   └── sample.h
│   ├── bio_files.h
│   ├── synteka
│   │   ├── fa_file.h
│   │   ├── iupac_file.h
│   │   ├── key_dp_file.h
│   │   └── list_file.h
│   └── trace_syn.h
├── lib                => 라이브러리 파일, 출처 불분명, 해당 파일로 인해 컴파일 환경을 ubuntu는 되지 않고, centos에서만 가능한 점 확인
│   ├── libbiofiles.a
│   └── libtrace.a
└── src                => 소스 파일, hlascan 코드 기반
    ├── bamToFastq.cc
    ├── bamToFastq.o
    ├── determine_type.cc
    ├── determine_type.o
    ├── hla.h
    ├── hla_scan.cc
    ├── hla_scan.o
    ├── main.cc
    ├── main.o
    ├── makefile
    ├── mapping.cc
    ├── mapping.o
    ├── visual.cc
    └── visual.o
```

---

##### (2) 소스 파일 설명
```
# c코드 설명
main.cc: 실행부 코드, argument 설정 및 input 파라미터 설정, 존재
hla.h: haploscan이 실행 시 필요한 변수,구조체,클래스,메소드 정의 파일
hla_scan.cc: main.cc와 연계되어 코드 흐름에 따라 실행하는 소스 파일
1. bamtofastq.cc: fastq 및 bam 파일에서 range영역에 따라 read를 추출오고, 메모리에 담는 소스 파일
2. mapping.cc: db파일을 불러오고, db sequence와 read를 mapping 수행하는 소스 파일
3. determine.cc: align된 read를 exon 단위로 점수 및 커버리지 계산, 여러 알고리즘을 통해 db에 있는 type중 가장 가까운 결과를 2개 선정한 후, 해당 결과를 출력하는 소스 파일
visual.cc: 용도에 대해 정확히 알지 못하며, 사용하지 않음.

# python script 설명
haploscan_auto.py : haploscan 실행 파일 생성 후, 명령어 자동 수행을 위해 작성한 파이썬 스크립트 파일
```

##### (3) makefile 컴파일
```makefile
.SUFFIXS : .cc .o
GCC	= g++
CFLAGS	= -O2 -Wall -g

LIB	= -L../lib -lbiofiles -ltrace -pthread -L/usr/lib -L/usr/local/lib -lz
SRC 	= main.cc	hla_scan.cc	visual.cc	bamToFastq.cc	mapping.cc	determine_type.cc
OBJECT	= main.o 	hla_scan.o	visual.o	bamToFastq.o	mapping.o	determine_type.o
TARGET	= HAPLOscan

.cc.o :
	$(GCC) $(CFLAGS) -c $<

all : $(TARGET)

$(TARGET) : $(OBJECT)
	$(GCC) -o ../bin/$@ $(OBJECT) $(CFLAGS) $(LIB)

clean :
	rm -f *.o ../bin/$(TARGET)


# makefile 실행 시 명령어
make clean
make
```

##### (4) 명령어
```
-b: bam 파일 경로
-g: gene 명칭
-d: haploscan db 파일 경로
-a: haploscan range 파일 경로
-x: haploscan exon 파일 경로
-t: multi thread 실행 수(default 1)

--hg: human ref 버전 지정 ex) --hg 38
--score-cutoff: score가 해당 값 이상일 경우, 결과에서 제외(default 50)
--score-const: score에 상수로 더하는 값 (default 30)
--read-cutoff: read길이에 대한 제한값(default 90)
--debug: debug flag 옵션 ex) --debug
```

##### (5) 실행 예제
- 10.0.1.140 개발 서버 기준
```bash
./HAPLOscan \
-b /ptscan-6/jwkoo/000.data/002.haplotyping/inputs/bam/getrm_test/HG00276.final.bam \
-g HLA-A \
-d /toolbox/db/haploscan/1.0.0/HLA-A.db \
–a /toolbox/db/haploscan/1.0.0/HLA-A.range \ 
–x /toolbox/db/haploscan/1.0.0/HLA-A.exon \ 
--debug > HG00276_HLA-A.txt
```

##### (6) 결과 파일 내용
```
=====================================================
HAPLOscan v0.1.0
Report created
2024. 12. 16.   3:35:25
========================================================
HLA gene : HLA-A
# of considered types : 3181

----------- HLA-Types -----------
[Type 1]        03:01:01:03     EX2_27.64_100   EX3_21.52_100   EX4_28.18_100   EX5_24.44_100
[Type 2]        03:01:01:03     EX2_27.64_100   EX3_21.52_100   EX4_28.18_100   EX5_24.44_100
```
