# Long read 입력과 다운로드 정책

## 기본 입력

- 원래 공개된 입력이 FASTQ이면 해당 FASTQ를 사용함. 현재 동결 목록의 FASTQ는 36명·141개임.
- 원래부터 uBAM/BAM/CRAM인 입력은 그대로 사용함. 같은 donor의 여러 run은 모두 사용하며 임의로 파일 하나만 선택하지 않음.
- 같은 파일명·크기·공개 MD5로 확인된 직접 S3 주소를 우선함. 즉시 사용할 수 있는 동일 원본 S3 주소가 없으면 기존 공개 주소를 유지함.
- 같은 시퀀싱 run의 BAM도 추가 태그와 품질 선별 차이가 있을 수 있으므로 FASTQ를 자동으로 더 큰 BAM으로 대체하지 않음.

## FASTQ와 미정렬 BAM

- FASTQ는 read 이름·염기서열·염기별 품질을 보관함. PacBio uBAM에는 정확도·pass 수·run 정보와 경우에 따라 kinetics·메틸화 태그가 추가됨. 파일이 크다고 read 수가 반드시 더 많은 것은 아님.
- 현재 pileup36은 kinetics·메틸화 태그를 사용하지 않음. FASTQ는 minimap2로 정렬하고, uBAM은 samtools fastq 스트림 추출 뒤 minimap2로 정렬함. 미정렬 BAM은 reference 정렬을 건너뛸 수 있는 입력이 아님.
- 원래 Q20 FASTQ의 선별 정책을 유지하며 새 read 필터를 추가하지 않음. 같은 run이라는 사실만으로 다른 배포 파일의 모든 read 이름·개수·염기·품질이 동일하다고 확정하지 않음.
- 원래부터 uBAM인 HG02554는 4개·486.31GB로 그대로임. 이런 대형 입력의 로컬 작업공간은 중간파일을 포함해 별도로 확인해야 함.

## 실행과 검증

- 기존 Docker·conda·Slurm 실행 명령을 그대로 사용함. doctor/dry-run에서 실제 선택되는 파일과 해당 배포 커밋의 입력 목록을 확인할 수 있음.
- `manifests/handoff_read_files.tsv`가 원래 run별 형식·경로·크기·MD5를 기록함. 다운로드는 카탈로그와 해당 배포본의 주소 정책을 적용해 결정함.
- 새 동기화에서 window·좌표·개인 VCF·pileup 채널·정렬 및 read 필터는 변경하지 않음. 이미 처리한 결과를 임의로 재처리하거나 진행 중인 큐를 재시작하지 않음.
- jj_mfm에서 다음 명령으로 FASTQ 입력 보존·원래 uBAM 지원·Azure 입력 CSV와 실제 다운로드 선택의 일치를 확인할 수 있음.

```bash
PYTHONPATH="$PWD/src:$PWD" python -m unittest discover -s tests -p test_fastq_input_policy.py -v
```

## 용량과 속도 해석

- Azure 본처리 Long125명의 원래 read 입력 합계는 17.208TB임. 과거 로컬 전달본의 대체 BAM 선택19.214TB와 비교하면 약2.006TB 감소함. 이는 raw read 파일 합계이며 중간파일·공통자산·최종 결과와 구분함.
- 다운로드해야 할 바이트는 줄지만 실제 시간은 원격 서버·네트워크·재시도에 따라 달라짐. S3가 확인되지 않은 원본의 수신 속도까지 자동으로 빨라진다고 보장하지 않음.
- PacBio 형식 설명: https://www.pacb.com/wp-content/uploads/Sequel_II_and_IIe_Data_Files.pdf 및 https://pacbiofileformats.readthedocs.io/en/13.0/BAM.html 임.
