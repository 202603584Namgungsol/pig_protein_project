# 데이터 및 참고문헌

## 1. 단백질 서열

- Database: UniProt
- Accession: P16960
- Protein: Ryanodine receptor 1 (RYR1)
- Species: Sus scrofa (돼지)
- Sequence length: 5035 aa
- https://www.uniprot.org/uniprotkb/P16960/entry
- https://rest.uniprot.org/uniprotkb/P16960.fasta

## 2. 실제 돌연변이 출처

Fujii J. et al. (1991).
Identification of a mutation in porcine ryanodine
receptor associated with malignant hyperthermia.
Science, 253(5018), 448-451.
https://doi.org/10.1126/science.1862346

R615C는 615번째 아미노산인 아르기닌(R)이
시스테인(C)으로 치환되는 돌연변이이다.

나머지 10개의 돌연변이는 비교 분석을 위해
설정한 가상 돌연변이이다.

## 3. 분석 도구

- Biopython 1.85
  https://biopython.org/
- Pyteomics 4.7.5
  https://pyteomics.readthedocs.io/
- Matplotlib 3.9.4
  https://matplotlib.org/
- ExPASy PeptideCutter
  https://web.expasy.org/peptide_cutter/

## 4. 분석 조건 및 한계

- 이론적 단백질 절단 분석
- Missed cleavages = 0
- 단일동위원소 질량 사용 (Da)
- 번역 후 변형은 고려하지 않음
- 별도의 trypsin_exception 규칙은 적용하지 않음
- 실제 효소 활성, 온도, pH, 단백질 입체구조는 고려하지 않음
- 민감도는 선정한 가상 돌연변이 10개에 한정됨
