# 원본 FASTQ의 검증된 S3 수신 주소

원래 FASTQ 입력과 전처리 코드를 유지하면서 같은 파일의 S3 주소를 사용한다.

- 원래 FASTQ141개/36명(혼합 포함)을 조사했다. NCBI 공식 원본명·크기·MD5와익명수신이일치하는16개와, 기존HPRC S3미러13개 및 원래S3인3개를확인했다. 현재32개FASTQ를S3로선택할수있다.
- 실제수신카탈로그 raw_resource_inventory.tsv의 source_url29개와연결된전달CSV만수정한다. 자원ID·로컬경로·형식·크기·MD5·master/read·샘플배정은유지한다. 원래URL/검증근거는fastq_s3_sources.tsv의29행에보존한다.
- 모든선택S3에서익명64KiB Range206/전체크기/gzip매직을확인했다. 이번운영정책기준추가S3전환은14개이며기존S3도유지한다. NCBI보관복원필요표시가있어도같은파일의기검증HPRC미러가있으면그미러를사용한다. 나머지109개는기존공개주소를유지한다. 유료복원은요청하지않았다.
- HG02769는원래Q20 FASTQ4개중 ERR13491865만S3로받고나머지3개는기존EBI주소를유지한다. 해당S3의4MiB수신과원본64KiB prefix 일치를확인했다. 원격.gz.1은보관버전명이며로컬.Q20.fastq.gz경로는유지한다.
- Python/shell·정렬·Q20선택·Window/pileup·자원·정리정책은변경하지않는다. 전체본문MD5는수신완료시기존다운로더가검증한다. 이번소형수신은전체모델결과동등성검증은아니다.

NCBI 공식 API: https://www.ncbi.nlm.nih.gov/Traces/sdl/2/

보관복원 안내: https://trace.ncbi.nlm.nih.gov/sra/docs/data-delivery/
