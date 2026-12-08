# 64GiB 저메모리 실행 검증

`MFM_MEMORY_PROFILE=low`는 제공된 phased Illumina panel과 이미 정렬된 BAM/CRAM 입력을 대상으로 검증하는 명시 프로파일이다. 기존 balanced/high 실행과 실행 중인 작업에는 적용하지 않는다. 사람 전장 DNA pileup·RNA full의 64GiB 완주는 개별 시험 결과로 판단한다.

일반 기본값은 `balanced`이며 RNA HAP 인덱스·정렬 기본 동시수는 2다. `low`에서는 인덱스·정렬·중복표시·coverage의 HAP 동시수를 1로 고정하고 RNA 단계 겹침을 끈다. CPU 풀16은 유지하고 단계의 RAM이 허용하는 작업을 배분한다.

RAM 운영 한도는 실제 할당과 설정 중 작은 값이며 예약에는 10% 여유를 둔다. 64GiB에서 예약 예산은 57.6GiB다. 큐 입장은 과거의 전과정 피크 대신 현재 시작 단계와 부모 예약을 사용한다. 일반 시작은 36GiB이며 후속 단계가 바뀔 때 실제 필요량을 재예약한다.

DNA haplotag는 염색체 작업당 24GiB를 보수적으로 예상해 동시수를 계산한다. 이전 4GiB 예상은 실제 개별 RSS가 6.8GB까지 증가한 표본을 설명하지 못했다. 64GiB에서는 샘플 부모4GiB·단계 부모4GiB·작업2개48GiB를 합쳐56GiB를 예약한다. 실행 중인 작업을 선점하거나 염색체 내부를 나누지 않으며 완료 뒤 다음 염색체를 투입한다. 단계별 실제 피크와 전과정 완료는 별도 실측으로 확인한다. CPU 풀16을 줄이지 않고 이 단계의 실제 동시수만 RAM에 맞춘다.

HAP 인덱스·정렬·RNA를 순차 처리하고 sort 버퍼는 스레드당 512MiB, STAR BAM sort는 2GiB, read 버퍼는 4MiB로 시작한다. HAP 순차화에서도 기존 고정16CPU Illumina의 BWA `-K 40000000`을 유지한다. 필터·read 선택·ASE/CNV·최종 QC는 생략하지 않는다. RNA의 입력 기반 예약은 기존 HAP 단일 관측을 보정한 모델이므로 새로운 입력의 최악 피크를 보장하는 값으로 해석하지 않는다.

## BWA 인덱스 생성기

기존 BWA-MEM2 2.3 정렬 실행 파일은 유지한다. 생성기만 같은 공식 소스 커밋 `7aa5ff6c3330490e5629ab9b7327683d2dce02d6`에서 별도로 빌드한다. 중복 서열 배열을 없애고 BWT 체크포인트와 압축 suffix array를 작은 버퍼로 기록한다. 생성 형식과 suffix array 알고리즘은 유지한다. 원본 소스의 MIT 저작권·라이선스는 보존한다.

```bash
git clone --branch v2.3 --depth 1 --recurse-submodules https://github.com/bwa-mem2/bwa-mem2.git bwa_source
bash tools/low_memory/build_bwa_index.sh bwa_source lowmem_bin 16
python tools/low_memory/verify_bwa_index.py \
  --builder "$(pwd)/lowmem_bin/bwa-mem2-lowmem" \
  --baseline /절대경로/jj_mfm/bin/bwa-mem2 \
  --work-dir lowmem_check --manifest lowmem_verified.json
```

빌드와 검증도 실제 공유 CPU/RAM 예산을 확보한 뒤 수행한다. `MFM_BWA_INDEX_BUILD_MANIFEST`에 검증 원장의 절대경로를 지정한다. 원장의 바이너리 서명과 인덱스 바이트 동등성이 확인되지 않으면 낮은 RAM 모델로 생성하지 않는다. 작은 경계 입력·5Mb·1,500개 read pair의 동등성은 사람 전장 메모리 실측과 구분한다.

## Docker에서 적용

이미지는 고정 소스에서 생성기를 빌드하고 경계9조건·5Mb 인덱스 바이트와 기존 매퍼의1,500 paired read 동등성을 확인한 뒤 포함한다. 원래 `bwa-mem2` 정렬 실행 파일은 유지한다. 생성기·검증 원장·라이선스는 `/opt/mfm-image/low-memory`에 있다.

64GiB 설정은 [docker/config.low64.example.json](../docker/config.low64.example.json)이다. 다음은 TGIL002에 배정된 공개 Illumina NA18502 한 명을 선택하는 예다. `/입력`, `/공통자산`, `/결과`, `/상태`는 실제 디스크 경로로 바꾼다.

```bash
docker build -f docker/Dockerfile -t mfm-preprocess:low64 .
docker run --rm --cpus 16 --memory 64g --memory-swap 64g \
  -v /입력:/data/input -v /공통자산:/data/assets \
  -v /결과:/data/output -v /상태:/data/state \
  mfm-preprocess:low64 run --lab tgil --batch 002 --sample NA18502 \
  --config /opt/mfm/docker/config.low64.example.json --executor local
```

이 예제는 최종 검증 후 중간 결과와 소유 개인 원본을 삭제하고 최종 결과·공통 자산을 보존하며 별도 로컬 NVMe나 swap을 요구하지 않는다. 최초 실행은 비어 있는 출력·상태 경로를 사용한다. 전체 전처리와 실제 Azure VM에서의 완주는 아직 별도 검증 대상이다.

## 확인된 실측

공개 NA18502 HAP1의 chr1–22 전체 2,874,791,566염기에서 저메모리 BWA 생성은813.772초에 종료코드0으로 완료했다. native MaxRSS는51.750GB, 독립 측정 트리 RSS피크는51.779GB(48.223GiB)이고swap0이다. FASTA 준비115.827초는 별도다. 기존 매퍼로356paired read/712primary가 모두 정렬됐고MAPQ20이상678개는 알려진 좌표와 불일치0이었다. [실측 요약](measurements/low64_NA18502.json)에 수치와 검증 범위를 기록했다.

이 시험은 서버에서 프로세스별 주소공간64GiB·0.1초 전체RSS57.6GiB 보호로 수행했다. 독립 커널 cgroup64GiB를 적용한 Azure VM 시험이나 RNA까지 포함한 전과정 완료를 뜻하지 않는다. 과거 다른 표본의 BWA 약69GB 기록과 엄밀한 동일입력 A/B비교로 해석하지 않는다.

## 설정 예

```json
{
  "memory_limit_bytes": 68719476736,
  "cpu_pool_limit": 16,
  "sample_cpus": 16,
  "local_jobs": 1,
  "cpu_allocation_mode": "fixed_sample",
  "pipeline_env": {
    "MFM_MEMORY_PROFILE": "low",
    "MFM_BWA_INDEX_BUILD_MANIFEST": "/검증원장/lowmem_verified.json"
  }
}
```

임시·출력 경로는 사용 가능한 저장소로 지정한다. swap이나 큰 로컬 scratch를 전제로 하지 않는다. 실제 cgroup/Docker 한도를 설정할 권한이 없다면 프로세스 주소공간 제한·전체 RSS 감시와 그 한계를 별도로 보고한다. 주소공간 제한은 프로세스별 한도이므로 샘플 전체 RAM의 커널 강제 한도와 같지 않다. 실패 이력과 기존 완료 결과는 보존한다. 중간 보존이 필요한 별도 재현 시험은 사용자 요청에 따라 두 cleanup 값을 0으로 명시한다.
