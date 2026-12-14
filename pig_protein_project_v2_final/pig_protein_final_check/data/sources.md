# 데이터 및 분석 도구 출처

## 1. 단백질 서열 및 변이 데이터

- 데이터베이스: Ensembl
- 대상 생물: Sus scrofa (돼지)
- 데이터 수집일: 2026년 12월 14일
- Ensembl: https://www.ensembl.org/
- REST API: https://rest.ensembl.org/
- Variant Effect Predictor (VEP):
  https://www.ensembl.org/info/docs/tools/vep/index.html

| 유전자 | 대표 전사체 ID | 단백질 ID |
|---|---|---|
| RYR1 | ENSSSCT00000102403 | ENSSSCP00000077900 |
| PRKAG3 | ENSSSCT00000017641 | ENSSSCP00000017163 |
| MSTN | ENSSSCT00000017472 | ENSSSCP00000017001 |
| CAPN1 | ENSSSCT00000014210 | ENSSSCP00000013824 |

## 2. 변이 선정 기준

미스센스 변이 후보 162개를 수집한 후 대표 전사체의 변이 정보를 확인하였다. 기준 단백질 서열과 변이 위치 및 아미노산이 일치하는지 확인하고 중복을 검사하여 최종 114개의 변이를 선정하였다.

각 변이의 등록 ID와 아미노산 치환 정보는 validated_mutations.csv에 기록하였다. 가상 돌연변이는 분석에 포함하지 않았다.

## 3. 분석 도구

- Biopython 1.85: https://biopython.org/
- Pyteomics 4.7.5: https://pyteomics.readthedocs.io/
- Matplotlib 3.9.4: https://matplotlib.org/
- NumPy 2.0.2: https://numpy.org/

효소별 절단 규칙은 Pyteomics의 parser를 사용하였으며 펩타이드 분자량은 mass 모듈을 이용하여 계산하였다.

## 4. 기존 함수 테스트용 데이터

- UniProt RYR1 (P16960)
- https://www.uniprot.org/uniprotkb/P16960/entry
- Fujii et al. (1991). Identification of a mutation in porcine ryanodine receptor associated with malignant hyperthermia. Science, 253, 448-451.
- https://doi.org/10.1126/science.1862346

위 UniProt 서열은 기존 R615C 함수 테스트에만 사용하였으며 확장 분석의 114개 변이에는 포함하지 않았다.
