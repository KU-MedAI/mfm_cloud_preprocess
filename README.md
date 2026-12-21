# MFM 전처리 · Docker / Conda / Slurm

Linux x86_64에서 Bash로 실행함. Docker 또는 Conda 환경의 로컬·Slurm 실행을 지원함. 기본 출력은 WGS pileup36채널과 RNA full(ASE/CNV 포함)임. 아래 HG00308은 WGS–RNA pair 한 명을 처리하는 예시임.

## Docker 실행

Docker 엔진이 설치된 VM에서 실행함.

**자원 설정:** 기존 `job.json`의 `sample_cpus`, `cpu_pool_limit`, `memory_limit_bytes`, `local_jobs`를 조정함. VM별 예제 파일을 추가하지 않으며 실제 할당 한도 안에서 처리함.

**자원 예약 기본 해제:** 큐·다운로드·샘플·하위 단계에서 CPU/RAM을 사전 예약하지 않음. 샘플 CPU 예산, 동시수, 도구 버퍼와 실제 할당 한도·RSS 보호는 유지함. [설정과 적용 범위](docs/자원예약_해제.md).

**64GiB 저메모리 검증 설정:** [적용 방법·실측 범위](docs/64GiB_저메모리.md)와 [전용 JSON](docker/config.low64.example.json)을 제공함. `low`에서 RNA HAP을 하나씩 처리하고 검증된 저메모리 BWA 생성기를 사용함. 일반 기본값은 `balanced`이며 전체 Azure64GiB 전처리 완주는 별도 검증 중임.

### 1. 이미지 빌드

```bash
git clone https://github.com/KU-MedAI/mfm_cloud_preprocess.git
cd mfm_cloud_preprocess
docker build --platform linux/amd64 -f docker/Dockerfile -t mfm-preprocess:261125-cpu .
```

### 2. 저장 경로·실행 설정

```bash
MFM_DOCKER_ROOT="$PWD/../mfm_docker_run"
mkdir -p "$MFM_DOCKER_ROOT"/data/{input,assets,output,state} "$MFM_DOCKER_ROOT"/{scratch,cache}
cp docker/config.pileup.example.json "$MFM_DOCKER_ROOT/config.json"
```

예제는 **샘플당 고정16CPU·384GiB·동시1명** 설정임. VM에 맞춰 RAM 예산과 아래 `--memory`를 함께 수정함. CPU 변경 시 JSON과 `--cpus`도 함께 맞춤.

```bash
MFM_DOCKER_ARGS=(
  --rm --user "$(id -u):$(id -g)"
  --cpus 16 --memory 384g --stop-timeout 120
  --mount "type=bind,src=$MFM_DOCKER_ROOT/data,dst=/data"
  --mount "type=bind,src=$MFM_DOCKER_ROOT/scratch,dst=/scratch"
  --mount "type=bind,src=$MFM_DOCKER_ROOT/cache,dst=/cache"
  --mount "type=bind,src=$MFM_DOCKER_ROOT/config.json,dst=/config/job.json,readonly"
)
```

### 3. 단일 샘플 전처리

```bash
# 사전 점검과 처리 계획 확인
docker run "${MFM_DOCKER_ARGS[@]}" mfm-preprocess:261125-cpu \
  doctor --config /config/job.json
docker run "${MFM_DOCKER_ARGS[@]}" mfm-preprocess:261125-cpu \
  dry-run --target azure_poc --sample HG00308 --config /config/job.json

# 실제 다운로드·전처리 실행
docker run "${MFM_DOCKER_ARGS[@]}" --name mfm-hg00308 mfm-preprocess:261125-cpu \
  run --target azure_poc --sample HG00308 --config /config/job.json
```

### 4. 대상 전체 전처리

```bash
docker run "${MFM_DOCKER_ARGS[@]}" mfm-preprocess:261125-cpu \
  run --target azure_poc --config /config/job.json
```

`--target`은 `azure_poc`, `azure_main`, `aws_main`, `b200`, `server` 중 선택함. `aws_main`은 사용자 분담표의 AWS700명(Short564·Long136), `b200`은 나머지 Short557명을 선택함. 기존 `server`470명과 구분함. [AWS·B200 실행 방법과 분담표](docs/AWS_B200_실행.md)를 먼저 확인함.

결과는 `$MFM_DOCKER_ROOT/data/output`, 실행 상태는 `$MFM_DOCKER_ROOT/data/state`에 저장함. 필요한 입력은 자동 수집하며 최종QC·정리 후 검증을 통과하면 중간파일과 해당 샘플의 소유 개인 입력 원본·인덱스를 정리하고 최종 결과 및 계속 사용하는 공통 자산은 보존함.

## Conda로 단일 샘플 실행

Conda/Miniforge가 설치된 Linux에서 실행함. 이미 저장소를 받았다면 해당 폴더로 이동함. `install-core`는 `environment.yml`·`requirements.txt`로 `jj_mfm`을 설치·보강하며 RNA 도구도 포함함.

```bash
git clone https://github.com/KU-MedAI/mfm_cloud_preprocess.git
cd mfm_cloud_preprocess
source "$(conda info --base)/etc/profile.d/conda.sh"
bash 00_environment.sh install-core
conda activate jj_mfm
bash 00_environment.sh verify-rna

# 고정16CPU·RAM 예산384GiB·동시1명 설정을 준비함.
cp cloud_config.pileup.example.json config.conda.json
python - <<'PY'
import json
from pathlib import Path

path = Path("config.conda.json")
config = json.loads(path.read_text())
config.update(sample_cpus=16, cpu_pool_limit=16, local_jobs=1,
              elastic_max_jobs=1, download_jobs=1,
              memory_limit_bytes=384 * 1024**3)
path.write_text(json.dumps(config, indent=2) + "\n")
PY

bash run_pipeline.sh doctor --config config.conda.json
bash run_pipeline.sh dry-run --target azure_poc --sample HG00308 \
  --config config.conda.json --executor local
bash run_pipeline.sh run --target azure_poc --sample HG00308 \
  --config config.conda.json --executor local
```

`config.conda.json`의 입력·공통 자산·출력·상태 경로는 설정 파일 위치를 기준으로 해석함. 예제 결과는 `./output/cloud_azure_poc_HG00308/`, 상태는 `./run_state/cloud_azure_poc_HG00308/`에 저장함. 원본과 필요한 공통 입력은 자동 수집함.

## Conda 환경에서 Slurm 제출

위 Conda 환경 설치를 마친 로그인 노드에서 실행함. **코드·Conda 환경·설정 파일과 입력/출력/상태 경로는 모든 계산 노드에서 같은 절대경로로 접근 가능한 공유 POSIX 디스크에 둠.**

```bash
# 실제 파티션과 허용 자원을 확인함.
sinfo -o "%P %c %m %l"
cp config.conda.json config.slurm.json
python - <<'PY'
import json
from pathlib import Path

path = Path("config.slurm.json")
config = json.loads(path.read_text())
config.update(output_root="./output_slurm", state_root="./run_state_slurm",
              run_id="slurm_pileup")
config["slurm"].update(partition="YOUR_PARTITION", cpus=16,
                       memory="384G", concurrency=1)
path.write_text(json.dumps(config, indent=2) + "\n")
PY
```

`config.slurm.json`의 `slurm.partition`을 실제 파티션으로 수정함. 필요한 경우 `slurm.account`·`slurm.qos`·`slurm.time`도 클러스터에 맞춤. 샘플 CPU는 `sample_cpus`·`cpu_pool_limit`·`slurm.cpus`, RAM은 `memory_limit_bytes`와 `slurm.memory`를 함께 맞춤.

```bash
# sbatch 명령·자원·의존관계만 확인함. 제출하지 않음.
bash run_pipeline.sh dry-run --target azure_poc --sample HG00308 \
  --config config.slurm.json --executor slurm

# 준비 → 샘플 array → 요약 작업을 자동 제출함.
bash run_pipeline.sh run --target azure_poc --sample HG00308 \
  --config config.slurm.json --executor slurm

# 제출한 작업과 로그를 확인함.
squeue -u "$USER"
cat run_state_slurm/cloud_azure_poc_HG00308/slurm_jobs.json
ls run_state_slurm/cloud_azure_poc_HG00308/slurm_logs/
```

실제 샘플 작업은 16CPU·384G로 제출함. 준비 작업은 1CPU·16G, 요약 작업은 1CPU·4G를 사용함. 결과는 `./output_slurm/cloud_azure_poc_HG00308/`에 저장하며 로컬 실행 결과·상태와 구분함. `--sample HG00308`을 빼면 해당 target 전체를 선택하며 Slurm 동시수는 `slurm.concurrency`를 따름.

## 상세 설명

- [Conda·클라우드 경로·입력·출력 설정](docs/클라우드_실행.md)
- [Docker 설정·중단/재개·이미지 전달](docs/Docker_실행.md)
- [환경·자원·출력 모드·전처리 정책](docs/전처리_상세.md)
- [완료 결과 NAS `final_pileup`으로 자동·수동 이관](docs/NAS_수동이관.md)

- [Pileup36채널·BAF·HP별 관측](docs/pileup_36채널.md)

로컬 NVMe 임시 작업의 설정·공간 예약·재개·정리 기준: [로컬 NVMe 사용](docs/로컬_NVMe_사용.md). 공식 worker의 신규 샘플부터 적용함.

입력 형식·다운로드 정책: [원래 FASTQ 유지와 uBAM 처리](docs/입력_FASTQ_정책.md).

## HTCondor 실행

제어VM1대·실행VM9대, VM당샘플1개로 제출하는 선택 모드: [설정·실행·로그·재개](condor/사용법.md). `condor/config.example.json`의 경로와 관리자 확인항목을 설정한 뒤 `--executor condor`를 사용합니다.

몬드리안 로컬1TB·공유3TB 전용 모드: [경로 확정 후 설정 생성·실행](condor/몬드리안_사용법.md). VM 준비 후 `tools/configure_mondrian.py`로 실제 경로를 넣고 `--executor condor`로 실행합니다.
