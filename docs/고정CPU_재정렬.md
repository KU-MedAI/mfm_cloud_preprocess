# 고정 16CPU의 HAP 재정렬 활용 개선

## 적용 내용

- 대상: CPU HiFi 또는 Illumina BWA-MEM2의 자동 자원 설정이며, 샘플이 실제 16개 CPU의 소유권과 동일한 affinity를 가진 경우임.
- 기존: HAP1·HAP2 순차 실행, 각 `minimap2 -t 10`, `samtools sort -@ 0`, 입력 해독 추가 스레드 1개임.
- 변경: HAP1·HAP2 동시 실행, 각 `minimap2 -t 8`, `samtools sort -@ 1`, 입력 해독 추가 스레드 1개임. 두 HAP이 같은 샘플 소유 CPU 16개를 공유함.
- Illumina 변경: 기존 HAP당 `bwa-mem2 mem -t 4`에서 `-t 8`로 변경함. HAP2개를 동시에 실행하며, 2026-11-30부터 자동 sort는 `-@ 3`을 사용함. 기존4스레드의 암묵적 배치 크기와 같은 `-K 40000000`을 명시해 paired-end insert-size 추정의 배치 경계를 보존함. 명시 스레드 설정과 다른 CPU 예산에는 이 변경을 적용하지 않음.
- 2026-12-01 Illumina FASTQ 공급: 고정16CPU·두HAP 자동계획에서 `samtools fastq -@ 2`로 BGZF를 해독함. 해독2개와 HTSlib I/O1개를 추가 논리 동시수와 RAM에 포함함. BWA `-t 8 -K 40000000`과 sort `-@ 3`은 유지함. 명시설정/다른CPU/HiFi/소유권 미확인 실행에는 적용하지 않음.
- 도구와 부가 프로세스의 논리 CPU 계획 합계는 HiFi30·Illumina34임. 유휴·입출력 대기 구간을 겹치기 위한 스레드 구성이고, 예약 CPU와 실제 실행 가능한 CPU는 16개임. OS 스레드 개수나 실제 평균 사용 코어와 다른 값임.
- 입력 read·routing·preset·MAPQ/FLAG 기준·태그·HAP 좌표·CNV 계산은 그대로임. 스레드 구성과 동시 실행 순서만 변경함.

## 자원 보호와 호환

- `sample_cpu.owner`의 토큰, 살아 있는 소유 프로세스, 소유 CPU ID 개수와 현재 affinity의 일치를 검사함. 검증되지 않으면 기존 스레드 합계 기반 계획을 사용함.
- RAM은 동시에 활성인 두 HAP의 reference index·스레드·sort 버퍼를 모두 합산하고 기존 여유분을 더함. Illumina는 늘어난 스레드가 RAM에 맞지 않으면 기존 두 HAP/각4스레드를 먼저 사용함. HiFi의 RAM 부족 시 순차 복귀는 유지함.
- HAP 하나의 정렬이 끝나도 다른 HAP의 CPU/RAM은 반환하지 않음. 기존 HAP별 index·QC·완료 반환을 사용하고, 샘플의 CPU 소유권은 샘플 종료까지 유지함.
- 동적 CPU 모드, GPU, 다른 CPU 예산과 ONT/Illumina-minimap2는 기존 계획을 유지함. 정렬·sort·HAP 수·입력 해독 스레드를 명시했거나 `MFM_WGS_CPU_BALANCE=legacy|mapping|mapping_more`로 설정하면 해당 설정을 우선함.
- 기본 고정 샘플 설정(`cpu_allocation_mode=fixed_sample`, `sample_cpus=16`)과 자동 스레드 설정이면 추가 인자 없이 적용함. 이미 생성한 정렬 script와 완료 결과는 자동으로 바꾸지 않음.
- RNA를 보류한 WGS 실행에서는 Stage01의 미사용 RNA 입력 검사를 제외함. RNA를 처리하는 실행과 `full` 모드에서는 기존 전체 해독·quickcheck를 유지함.

## 구현 위치

| 코드 | 역할 |
|---|---|
| `src/integrate_wgs_rna/realign/align_resources.py` | 소유권·affinity 확인 및 CPU/RAM 계획 결정함 |
| `src/integrate_wgs_rna/sample_cpu.py` | 샘플 CPU 소유권과 CPU ID를 유지하고 affinity를 상속함 |
| `src/integrate_wgs_rna/realign/align_memory.py` | 두 HAP의 최악 동시 RAM을 계산함 |
| `src/integrate_wgs_rna/realign/phases.py` | 실행 직전 계획을 장부에 예약함 |
| `src/integrate_wgs_rna/realign/hap_resources.py` | HAP별 후속 index/QC/반환을 관리함 |

`[REALIGN-PHASE]` 로그에서 `reserved_cpus=16`, `hap_jobs=2`, `threads=8`, `sort_threads`(HiFi1·Illumina3), `cpu_execution_policy=fixed_affinity_overlap`, `cpu_affinity_ids`를 확인함. `logical_pipeline_cpus`는 HiFi30·Illumina34임. Illumina에는 `bwa_batch_bases=40000000`도 기록함. 실제 CPU 사용량은 별도 계측값으로 판단함.

## 검증 범위와 시간 해석

- 2026-11-30 Illumina sort 배분: 실제 NA20826의 동일 paired FASTQ prefix 5,333,360개 read와 두 개인 HAP에서 1→3→3→1 순으로 반복함. 고정16CPU·BWA `-t 8 -K 40000000`을 유지했으며, 정렬/태그/sort/CRAM 구간 평균은 `-@ 1 -m 8G` 125.827초에서 `-@ 3 -m 2G` 115.437초로 8.26% 단축됨. 양HAP의 모든 정렬 레코드 SHA가 일치함. 전체 donor의 완료시간 배율은 아님.
- 새 기본3스레드에서도 sort 메모리를 스레드 수에 맞춰 합산함. 기존 balanced 자동 버퍼는 RAM이 허용할 때 스레드당8GiB이며, 부족하면 기존 자동 계획의 버퍼 축소/CPU·HAP fallback을 사용함. 8GiB일 때 두 HAP의 sort 버퍼는 총48GiB이며 실제 실행 전에 공유 풀에 예약함.
- 작은 sort 버퍼로 임시파일 분할과 재병합을 강제한 별도 CRAM 검사에서1/3스레드의 레코드 수·FLAG·서열·품질·태그·순서를 비교함. 실행 중인 기존 script는 유지하고 후속 정렬부터 새 기본을 사용함. 전량의 시간 개선율은 후속 완료본으로 확인해야 함.

- 2026-11-25의 동일 16CPU 부분 시험을 각 2회 수행한 결과임. 실행 순서를 뒤집어 반복했고, 평균 CPU는 CPU초 합계를 실행 경과시간 합계로 나눈 값임. RSS는 프로세스 트리의 관측 최댓값이며 GB는 10진 단위임.

| 구성 | 평균 경과시간 | 평균 실제 CPU | 관측 RSS 피크 |
|---|---:|---:|---:|
| HAP 순차, 각 `-t 10`, sort `-@ 0` | 90.00초 | 4.15코어 | 9.98GB |
| HAP 동시, 각 `-t 8`, sort `-@ 1` | 47.50초 | 8.10코어 | 19.03GB |
| HAP 동시, 각 `-t 10`, sort `-@ 1` | 47.85초 | 8.07코어 | 19.57GB |
| HAP 동시, 각 `-t 12`, sort `-@ 1` | 47.83초 | 8.08코어 | 19.43GB |

- 선택한 구성은 부분 입력에서 1.89배 빨랐음. HAP당 10/12스레드보다 메모리와 스레드가 적은 8스레드를 사용함. 이 표의 4.15/8.10코어는 부분 시험 값이며, 기존 HG00097 전량의 7.49코어와 구분함.
- 실제 HG00097 read의 부분 입력으로 BAM 해독부터 CRAM 출력까지 비교함. 두 작업 모두 같은 reference를 사용한 자원 배분 실험이며, 변이가 있는 실제 HAP 전량 재실측과 구분함.
- 충분한 batch가 생기도록 같은 실제 read를 반복 연결한 시험도 수행함. 반복 입력의 처리시간을 전체 donor의 완료시간으로 보고하지 않음.
- 같은 입력의 정렬 위치·FLAG·MAPQ·CIGAR·서열·품질·태그와 레코드 수를 정규화 SHA로 비교함. 공식 파이프라인의 소형 HAP 통합시험에서도 기존 출력과 QC 결과의 동등성을 확인함.
- HG00097의 기존 Stage10은 22,740초/CPU 170,315초로 평균 7.49CPU임. 같은 CPU 작업량을 유지한다고 가정하면 평균 12CPU일 때 3시간 57분, 14CPU일 때 3시간 23분, 16CPU일 때 2시간 57분임. 계산상 조건부 환산이며 개선 후 전량 실측값이 아님.
- 입력 읽기·단일 작업·압축 마무리는 항상 16CPU를 채울 수 없음. 전체 전처리의 다른 단계가 같은 비율로 빨라진다고 해석하지 않음.
- 동시 HAP은 순간 RAM과 I/O 요구량을 늘림. 샘플 4개 동시 실행의 처리량·RAM·I/O는 별도 전량 실측으로 판단해야 함. CPU affinity는 다른 프로젝트의 CPU 진입을 막는 독점 예약 기능을 제공하지 않음.

## 2026-11-27 Illumina 적용과 기존 실측의 구분

- 고정16CPU 소유권은 기존 Short pair에도 적용돼 있었으나, 정렬 파이프라인 겹침 최적화는 HiFi만 대상으로 했음. Illumina의 HAP당4스레드 배분이 남아 있어 이를 보완함.
- 장애 복구 뒤 시작한 HG00106/NA19119/NA11843은 전체 평균9시간32분, Stage10 평균7시간57분, Stage10 실제CPU7.54/배정16이었음. 이 값은 변경 전 실측임. 4명 동시 실행 때문에 정확히4배 느려진 값으로 해석하지 않음.
- 새로운 Illumina 경로는 소형 paired 입력의 전체 HAP 재정렬·CRAM·QC 결과와 별도 다중배치 BWA 정렬의 위치/FLAG/MAPQ/CIGAR/서열/품질/태그 동등성을 검사함. 전량 속도 개선율은 새 운영 단계 완료 후 판단함.
- 진행 중인 NA19116 저장 압축 대조는 `sample_pipeline_env`에 `MFM_WGS_CPU_BALANCE=legacy`를 명시해 CPU 배분 변경이 섞이지 않도록 함. 일반 운영과 비교용 설정을 구분함.
- 검토 중 기존 주소공간 제한 시험1건이 수정 전/후 모두 동일한 worker MemoryError로 실패함. 이 시험의 제한을 완화하거나 통과 처리하지 않았으며, 고정CPU/정렬 결과 검사와 구분해 기록함.

- RNA 보류 pair는 Stage01과02에서 미사용 RNA를 검사하지 않으며,02 계약에 `WGS_RNA_PAIR_RNA_DEFERRED`/`DEFERRED`를 기록함. 일반 RNA/full 입력 검증은 유지함. 실제22염색체 BAM/VCF 회귀로 검사함.


## 공유 저장소 지연과 자원 관측

- CPU/RAM 예약 원장과 pool.lock은 유지함. 한도, 샘플 affinity, 할당/반환 규칙과 생물학 계산은 변경하지 않음.
- 공유 저장소의 작은 상태 파일 쓰기에서 자원 풀 잠금을 장시간 점유할 수 있으므로 memory_guard/watchdog/queue 상태 같은 관측 값은 노드 로컬에 저장함. 필수 예약 원장과 최초 감시기 소유권은 그대로 직렬화함.
- watchdog 상태 공개는 예약 잠금 밖에서 수행함. 살아 있거나 부팅 중인 감시기는 관측 시각이 오래됐다는 이유로 중복 생성하지 않음. 재시도 장부는 내용이 바뀔 때만 저장함.
- 네트워크 파일시스템에서는 /tmp/mfm_pool_state_<uid>/<host+pool hash> 아래 관측 값을 사용함. 로컬 파일시스템의 기존 관측 경로는 유지함.
- 실제 관측 경로는 integrate_wgs_rna.pool_observations.observation_path(pool_root, 'watchdog.json')으로 확인함. queue 상태는 queue 디렉터리와 status.json을 전달함.
- 저장장치 장애 자체나 입력/출력 및 필수 예약 원장 I/O까지 코드만으로 복구하는 방식은 아님. 기존 실행 중 관리자는 새 코드를 자동으로 다시 불러오지 않으므로 계산을 보존한 제어기 교체와 실사용 재측정이 필요함.

## 2026-11-28 NUMA CPU 배정과 비교 실행 원본 보존

- 신규 고정 샘플은 허용 affinity와 기존 소유 CPU를 지킨 가용 집합 안에서 한 NUMA 노드에 들어가는 배정을 우선함. 노드별로 충분하지 않거나 topology를 읽지 못하면 기존 번호순 배정을 사용함. 기존 실행의 CPU ID·RAM·우선순위는 변경하지 않음.
- 샘플당16CPU/전역풀/Slurm 할당은 유지함. CPU 배치 개선의 시간 효과는 전체 실측으로 별도 확인하며 NUMA 거리값을 속도 배율로 해석하지 않음. 강제 메모리 membind는 적용하지 않음.
- `remove_owned_raw_inputs=false`는 내부 모델전용 외부정리에도 전달됨. `MFM_REMOVE_OWNED_RAW_INPUTS=0`일 때 원본 WGS/RNA와 개인 원본 VCF를 보존하며, 해당 실행의 파생 work VCF는 계속 정리함. 소유권·공용파일·열린파일·완료QC 검사는 유지함. 수동 실행에서 변수가 없으면 기존 원본 정리 정책을 유지함.
- HG00139 단독 비교본이23:09 완료된 뒤 원본 보존 config가 내부정리에 전달되지 않아 공유 RNA 입력까지 삭제된 결함을 확인한 보완임. 생산 기본 `remove_owned_raw_inputs=true`의 QC 후 원본/중간 정리는 유지함.

## 2026-11-28 단계별 RAM 모델 정정

- CPU Illumina/BWA-MEM2의 검증된 개인 인덱스를 만든 뒤에만 Mapping RAM을 실제 파일 총크기의2배+HAP당2GiB와 기존 스레드/pipe/sort 버퍼로 계산함.10%여유와GiB올림을 유지함. 인덱스 정보가 없거나 GPU/HiFi/legacy192면 기존 모델을 사용함.
- 이 경로는 출력 index·전수 QC·axis QC를 실행 전에 별도 예약함. 따라서 Mapping 예약에 후속 QC용24GiB/HAP를 중복 포함하지 않음. 출력 QC 자체의 작업 수/메모리 계산/검증은 유지함.
- 인덱스 생성 RAM은(28×reference염기수+2GiB)×1.2로 예측함. 같은 종류 HAP의 실제 RSS와 공식28N 요건을 대조한 값이며, 실효VM 예산에 따라 HAP 순차 생성을 선택함. 기존 가상주소 한도는 낮추지 않아 RAM과 VIRT를 혼동하지 않음.
-128GiB 모델 검사는 실제 Azure VM의 속도·메모리 검증이 아님. 기존 실행의 고정 자원은 종료까지 유지하고 신규 단계부터 적용함.

## 2026-11-30 출력 QC와 정렬 후 CPU 반환

- Illumina는 mapper와 duplicate 복원 프로세스가 모두 성공한 뒤 기존 stream_resources 처리를 호출함. sort 후반의 CPU 예약만 낮추며 실행 중 sort RAM·다른 HAP 예약·샘플의16CPU 소유권은 보존함. 파이프 중 하나라도 실패하면 최종 출력을 게시하지 않음.
- 출력 BAM/CRAM의 per-read 집계는 기존 HTSlib 빌드 경로의 output_stats를 우선 사용함. flagstat와 HP/XU/OD/NM·primary/secondary/supplementary 집계 항목 및 마지막 미배치 CRAM 컨테이너까지 검사하는 기준은 유지함.
- 컴파일/실행 환경이 지원되지 않으면 기존 Python 집계를 사용함. 비정수형 aux 태그는 기존 Python 변환 의미로 처리하며, 입력 손상과 잘못된 태그를 검증 없이 통과시키지 않음. 실제 사용 경로는 OUTPUT-QC backends에 기록함.
- 기존 CPU/RAM 예약과 contig 분할을 재사용하며 partition별 native 프로세스1개를 실행함. 중간 SAM이나 새 원본 파일을 저장하지 않음. 기존 source trace·axis QC·최종 패키지 검증은 유지함.
- 실제 NA19143 HAP1 CRAM의 chr22(9,839,841레코드)를 같은4CPU 집합에서 Python/native/native/Python 순으로 대조함. 평균51.03초→6.01초(8.49배)이며 모든 집계 통계의 SHA가 일치함. 이 수치는 해당 QC 집계의 개선율이며 전체 전처리 속도 개선율이 아님.
- 생물학적 필터·서열·pileup feature·ASE/CNV 판정·기존 완성 데이터는 변경하지 않음. 새 단계/worker부터 적용하며 기존 프로세스를 재시작하지 않음. Docker 소스 검사는 새 도구를 포함하며 기존 이미지는 별도 재빌드가 필요함.
- 같은 HAP1 전체 CRAM의 primary669,498,750개를 기존 기록과 대조해 저장된 모든 검증 지표와 flagstat 텍스트가 일치함. 같은5worker 기준 기존691.32초→새78.42초였으며, 실행 시점과 배경 부하는 다름. 전체 샘플 전처리 시간과 구분함.

## 2026-12-01 FASTQ 해독 후속 개선

- 실제 HG00252 collated BAM100만 레코드의 같은prefix·같은4CPU에서 `-@ 0→2→2→0` 순으로 비교함. FASTQ 전체345,399,316바이트 SHA·처리100만건·singleton 제외3,616건이 동일함. 변환 평균0.962→0.628초(약1.53배)이며 전체 정렬/전처리의 배율이 아님.
- `fastq_threads=2`, `fastq_native_thread_limit=4`를 계획에 남김. 논리 동시수34는 실행 코어수가 아니며 예약과실제affinity는16개임. 추가해독/I/O의 RAM을 보수적으로 합산하고 RAM부족시기존직렬해독 계획으로복귀함.
- 작은 실제 BWA/CRAM 실행에서 `-@ 0/2`의 전체 read/FLAG/SEQ/QUAL/보조태그 및 duplicate복원 count가 동일함을 검사함. 기존실행은재시작하지않고새정렬부터사용함.

## 2026-12-01 입력 준비와 index 생성 중첩

- 고정16CPU·실제소유권·CPU Illumina BWA/all_to_both·자동자원에서 입력BAM준비13CPU와 개인index각1CPU·제어1CPU를 동시에 배분함. 기존순차index와같은RSS/주소공간계산·잠금/지문을사용함.
- RAM/공간이부족하거나index가모두준비되어있으면기존순차경로를사용함. 입력변경·도구오류·중단은실패로기록하고소유자식만회수한뒤자원을반환함. 기존계산을재시작하지않고새단계부터적용함.
- 정렬실행은기존고정16CPU의BWA -t8/-K40000000·sort3·FASTQ해독2·논리34정책을그대로사용함. 생물학/필터/36채널/QC는유지함.
- 중첩구간시간은qc/<sample>.stage11_timing.json의steps_sec.cpu_bam_index_prepare에,개별시간/예약/실제CPU집합은cpu_prepare_overlap에기록함. 개별 index시간과중첩시간을중복합산하지않음.
- 자세한 검수 조건은 [전과정 성능 검수](전과정_성능검수.md)의 후속 개선 절에 기록함.

## 2026-12-01 두HAP FASTQ 공급 공유

- 신규두HAP·같은name-collated BAM·고정16CPU·자동CPU Illumina BWA/all_to_both에서한번해독해두FIFO로전달함. 각128MiB bounded queue를사용하며디스크에전체FASTQ를추가저장하지않음.
- 공급논리CPU7은기존두공급8이하임. 큐/부모여유512MiB는기존두번째해독기768MiB예약안에서보호함. 기존보수논리34·샘플16CPU·RAM/10%여유를유지함. 필터/태그/순서/BWA배치/CRAM/36채널/QC는동일함.
- 한쪽재개/기존CRAM/명시설정/HiFi/GPU는독립공급을사용함. 생산/소비오류·중단은소유그룹만회수하고성공입력확인전CRAM을게시하지않음.
- logs/personal_realign/<sample>.shared_fastq.json과stage11_timing.json에별도기록함. elapsed_seconds는두HAP정렬/QC를포함한컨텍스트시간이며변환연산시간이나추가합산항목이아님.
- 자세한 동일입력 부분 실측·검증 조건은 [전과정 성능 검수](전과정_성능검수.md)에 기록함.

## 2026-12-07 공유 FASTQ 버퍼 축소

- 새 공유 공급은 HAP별 큐32MiB·두 큐 합계64MiB를 사용한다. 전송 중 블록과 파이프 여유를 포함한 추가 버퍼 예산은128MiB이며, 이전 큐 합계256MiB/예산512MiB에서 축소했다.
- 두 큐와 전송 중 여유 블록을 합산한 2×(32+2)×1MiB=68MiB보다 큰 예산을 둔다. 한쪽 소비자가 느리면 생산자가 기다리는 기존 역압과 실패 시 미게시·중단 회수 계약을 유지한다.
- 적용 대상과16CPU·BWA배치·read/태그/순서·HAP별 정렬·최종QC는 유지한다. 이미 생성된 공유 객체의 큐를 실행 중 강제로 바꾸지 않는다.
- 위 수치는 공유 경로의 큐 용량/버퍼 예산이다. 전체 프로세스RSS·샘플 RAM예약·BWA인덱스 고유RAM과 다르며,160GiB 또는64GiB 전과정 완주를 뜻하지 않는다. 작은 큐로 인한 처리속도 영향은 데이터·동시부하에 따라 달라질 수 있다.
