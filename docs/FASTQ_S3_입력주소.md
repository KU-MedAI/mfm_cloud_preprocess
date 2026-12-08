# 원본 FASTQ의 검증된 S3 수신 주소

원래 FASTQ 입력과 전처리 코드를 유지하면서, 익명 수신이 확인된 같은 파일의 S3 주소를 사용한다.

- 원본 FASTQ141개/36명(혼합 입력 포함)을 조사했고13명16개에서 공식 파일명·크기·MD5와익명64KiB Range206/전체크기/gzip매직이일치했다.
- 실제 수신은 기존 raw_resource_inventory.tsv의 source_url16개만 바꾸며, 자원ID·로컬경로·크기·MD5·입력형식과 샘플배정은 유지한다. 원래주소와검증근거는 fastq_s3_sources.tsv에 보존했다.
- Python/shell·정렬·Q20선택·Window/pileup·자원·정리정책은수정하지않는다. 이미FASTQ를지원하므로 uBAM추출훅을추가하지않는다.
- 다른125개는 기존주소를유지한다. 보관복원필요107개·동일원본메타데이터미확인15개·SRA accession미지정3개이며 유료복원을요청하지않았다.
- HG02769는Q20 FASTQ4개중 ERR13491865만S3로수신한다. 나머지3개는보관복원이필요하여기존EBI주소를유지한다. S3 원격파일명의 .gz.1은보관버전명이고 로컬 .Q20.fastq.gz 경로는유지한다.
- 전체파일의MD5는수신완료시기존다운로더가검증한다. 소형수신검사는전체본문/모델결과동등성검증을대신하지않는다.

NCBI 공식 API: https://www.ncbi.nlm.nih.gov/Traces/sdl/2/

보관복원 안내: https://trace.ncbi.nlm.nih.gov/sra/docs/data-delivery/
