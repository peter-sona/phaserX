# Haploscan v1.0.0
---

#### 1. HAPLOscan 소스 코드
- [HAPLOscan](http://code.syntekabio.co.kr/jwkoo/haploscan.git)
- HLAscan_r_v2.1.4 소스코드 기반
- HAPLOscan v1.0.0로 버전 정립
- 컴파일 할 경우, ubuntu에선 “libbiofiles.a” 라이브러리 파일로 인해 컴파일이 되지 않는 에러 확인
- centos에서 할 경우 이상 없음

#### 2. HAPLOscan conda 환경
- HAPLOscan은 conda 환경을 사용하지 않음
  
#### 3. Input BAM 데이터
1. test dataset
```
실행 테스트셋1: /PTSCAN6/jwkoo/000.data/002.haplotyping/inputs/bam/getrm_test
실행 테스트셋2: /PTSCAN6/jwkoo/000.data/002.haplotyping/inputs/bam/1kg_test
```
2. haplotyping 정답 dataset
```
HLA 1000G 정답셋: /PTSCAN7/jwkoo/HLAscan/1000G_GRCh38_WGS_correctset
KIR Cellline 정답셋: /PTSCAN7/jwkoo/KIRscan/cellline
CYP GetRM 정답셋: /PTSCAN7/jwkoo/CYPscan/1000G_GRCh38_WGS_GetRM
CYP Trio 정답셋: /PTSCAN7/jwkoo/CYPscan/Trio_Bam_sorted
```
3. 기타 bam파일 dataset
```
1000G(1kg): /PTSCAN8/1000G/RAW_DATA
1000K(1kk): /PTSCAN2/PTSCAN/1000K/RAW_DATA
ADNI: /PTSCAN2/PTSCAN/ADNI/RAW_DATA
MDD: /PTSCAN7/bk_MDD/RAW_DATA
```

#### 4. Input 구조
- DB 파일 위치: /toolbox/db/haploscan/1.0.0
```
# DB파일 구성은 Gene 단위로 구성
├── HLA-A.db
├── HLA-A.exon
├── HLA-A.range

# .db: type 명칭 및 read mapping을 위한 fasta sequence 존재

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

# .range: read mapping을 위한 range 파일
# header 밑으로 Exon1~N 순서 이며, sequence의 start, end position 표현

1 Gene    Contig  Start   End
2 HLA-A   chr6    29942554    29942626 => Exon1의 range
3 HLA-A   chr6    29942757    29943026
4 HLA-A   chr6    29943268    29943543
5 HLA-A   chr6    29944122    29944397
6 HLA-A   chr6    29944500    29944616
7 HLA-A   chr6    29945059    29945091
8 HLA-A   chr6    29945234    29945281
9 HLA-A   chr6    29945451    29945455 => Exon8의 range

# .exon: Exon의 중요도 표현 파일
# 0 or 1 Flag 방식으로 Major, Minor, Out 표현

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

#### 4. 명령어
```
-b: bam 파일 경로
-g: gene 명칭
-d: haploscan db 파일 경로
-a: haploscan range 파일 경로
-x haploscan exon 파일 경로
-t: thread수(default 1)
--hg: human reference 버전, --hg 38
--score-cutoff: score가 해당 값 이상일 경우, 결과에서 제외(default 50)
--score-const: score에 상수로 더하는 값 (default 30)
--read-cutoff: read길이에 대한 제한값(default 90)
--debug: debug flag 옵션
```

- ex) 10.0.1.140 개발 서버 기준  
```bash
./HAPLOscan \
-b  /PTSCAN6/jwkoo/000.data/002.haplotyping/inputs/bam/getrm_test/HG00276.final.bam \
-g HLA-A \
-d /toolbox/db/haploscan/1.0.0/HLA-A.db \
–a /toolbox/db/haploscan/1.0.0/HLA-A.range \ 
–x /toolbox/db/haploscan/1.0.0/HLA-A.exon \
--hg 38
--debug > HG00276_HLA-A.txt
```

### Updated by Koo Ji Wan in Syntekabio.corp
### Updated by Min Jae Woong in Syntekabio.corp

### developed by Lee Sun ho in Syntekabio,corp
