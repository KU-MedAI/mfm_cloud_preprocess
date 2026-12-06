# MFM 전처리 · Docker / Conda / Slurm

Linux x86_64에서 Bash로 실행함. Docker 또는 Conda 환경의 로컬·Slurm 실행을 지원함. 기본 출력은 WGS pileup36채널과 RNA full(ASE/CNV 포함)임. 아래 HG00308은 WGS–RNA pair 한 명을 처리하는 예시임.

## Azure VM 8대 배정 실행

**1–3번은 기존 F80의 80CPU·304GiB 설정을 유지함. 4–8번은 실행 VM의 실제 CPU·RAM을 감지함.** Short WGS-only pileup36을 VM당 동시 1명씩 처리함. 예비는 자동 실행하지 않음.

4–8번의 샘플 CPU는 affinity/cgroup/Slurm에서 허용한 전체 CPU임. 운영 RAM은 실제 할당에서 OS 여유 8GiB를 뺀 정수 GiB(최대512GiB), 예약 예산은 그90%임. 따라서 RAM251GiB VM은 약243GiB를 운영 상한으로 사용함. 전처리와 전송 버퍼 예약이 이 예산을 넘으면 큐 대기 대신 설치 전에 오류로 종료함. 64GiB 전체 전처리 검증을 의미하지 않음.

| VM 인자 | 자동 처리할 우선 샘플 | 예비 — 자동 실행 안 함 |
|---|---|---|
| `node_01` | NA18911, HG03687, HG02078 | HG03229 |
| `node_02` | HG01499, HG02054, HG01889 | NA19663 |
| `node_03` | NA19142, HG02776, HG02348 | NA18749 |
| `node_04` | HG01204, HG03296, NA19080 | NA19749 |
| `node_05` | HG01974, HG02019, HG02084 | HG03730 |
| `node_06` | HG01977, NA19649, HG02008 | NA19651 |
| `node_07` | NA07345, HG01051, HG03830 | HG01961 |
| `node_08` | HG01393, HG02789, HG02317 | NA10830 |

Linux x86_64의 `git`, `curl`, `python3`, `flock`을 사용함. **각 VM의 `/mnt/mfm`은 마운트되어 쓰기 가능한 작업 디스크 경로여야 함.** 전처리 실행기는 디스크를 포맷하지 않으며 여유가 500GB 미만이면 설치 전에 종료함. 440GiB 디스크 한 개는 약472GB이므로 여러 개를 묶어야 함.

새 VM에서는 먼저 코드를 받은 뒤 별도 초기화 도구를 사용함. 기존 clone이 있으면 그 폴더에서 `git pull --ff-only origin jungjin/azure-three-nodes-261207`로 최신 코드를 받음. 아래 `sudo` 명령은 **새 빈 Azure 임시 NVMe 전체를 초기화하는 명시적 실행**임. 모델·파티션·서명·마운트와 기존 경로를 검사하며, 기존 데이터/배열이 있으면 자동 재초기화하지 않음. 여러 장은 RAID0으로 묶고 `/mnt/mfm`에 마운트함. OS 디스크는 대상에 포함하지 않음.

```bash
if [[ -d "$HOME/mfm_azure/.git" ]]; then
  git -C "$HOME/mfm_azure" pull --ff-only origin jungjin/azure-three-nodes-261207
else
  git clone --depth 1 --branch jungjin/azure-three-nodes-261207 \
    https://github.com/KU-MedAI/mfm_cloud_preprocess.git "$HOME/mfm_azure"
fi
# 읽기 전용 계획만 확인함. 디스크 변경 없음.
bash "$HOME/mfm_azure/scripts/setup_azure_scratch.sh"
# 선택한 빈 임시 디스크를 초기화·마운트함. 기존 마운트는 재사용함.
sudo bash "$HOME/mfm_azure/scripts/setup_azure_scratch.sh" --initialize-empty
```

초기화 도구는 필요한 `parted`·`mdadm`이 없으면 apt로 설치함. 실패 후 기존 디스크 서명이 남으면 자동으로 지우지 않으므로 상태를 먼저 확인함. fstab 수정이나 VM 재부팅은 하지 않음. 임시 디스크 데이터는 VM 중지/할당 해제/유지보수 시 사라질 수 있으므로 결과를 외부 저장소로 옮겨야 함. [Microsoft 임시 NVMe 안내](https://learn.microsoft.com/en-us/azure/virtual-machines/enable-nvme-temp-faqs)

디스크 준비 후 해당 VM의 노드 번호로 실행함. `node_04`를 표의 `node_01`~`node_08` 중 해당 인자로 바꿈. **위에서 받은 코드 폴더를 재사용하며 다시 clone하지 않음.**

```bash
bash "$HOME/mfm_azure/scripts/run_azure_node.sh" node_04 /mnt/mfm
```

실행 순서: 실제 자원·배정 점검 → Miniforge/`jj_mfm` 자동 설치 → `environment.yml`·`requirements.txt` 확인 → `doctor`·`dry-run` → 공통 reference·VCF 준비 → 원본 다운로드·공식 내장 큐 전처리임. Conda가 이미 있으면 재사용하며, 별도 Python 제어기는 사용하지 않음. 처음 환경 설치와 공통 입력 수집에도 시간이 필요함.

결과는 `/mnt/mfm/data/output`, 상태는 `/mnt/mfm/data/state`, 전체 로그는 `/mnt/mfm/run.log`, 실제 설정은 `/mnt/mfm/job.json`, Python 패키지 기록은 `/mnt/mfm/environment.json`에 저장함. 최종 QC·source trace를 유지하며 중간 산출물은 성공 후 정리함. 이 PoC 설정에서는 다운로드 원본과 공통 자산은 보존함.

코드를 이미 받았다면 **다시 clone하지 않고** 아래 한 줄로 같은 배정·상태를 재사용함. 완료 샘플 재사용과 중단 작업 복구는 기존 내장 큐 규칙을 따름.

```bash
bash mfm_azure/scripts/run_azure_node.sh node_01 /mnt/mfm
```

SSH 종료 후에도 계속 실행하려면 위 명령을 `nohup bash mfm_azure/scripts/run_azure_node.sh node_01 /mnt/mfm > "$HOME/mfm-node_01.log" 2>&1 < /dev/null &`로 실행함. Azure Batch task에서는 기본 전면 실행을 사용하여 실제 큐 종료까지 기다리게 함.

배정/설정만 확인하려면 끝에 `--plan`을 붙임. 이 모드는 호스트 적합성을 검사하지 않고 설치·다운로드·전처리도 실행하지 않음. [배정 목록](examples/azure_three_nodes/samples.tsv)과 [공통 설정](examples/azure_three_nodes/config.json)을 함께 제공함. NAS 전송·VM 자동 종료/할당 해제는 이 명령의 범위에 포함하지 않음.

**NAS3 자동 수신:** 별도 NAS3 터미널에서 `bash scripts/setup_azure_nas.sh`로 전용 키·8대 접속을 준비한 뒤 안내되는 `NAS_azure_pull.sh`를 tmux에서 실행함. 한 명씩 최종QC 완료본만 수신·전파일 검증하며 Azure 결과는 보존함. [NAS3 실행 명령과 기존 B200 수신 병행 방법](docs/Azure_NAS자동수신.md)을 참조함.

공통 VCF 수신이 오래 걸리면 **기존 큐를 유지한 채 별도 Azure 터미널에서** `python3 tools/azure_common_prefetch.py --config /mnt/mfm/job.json --workers 16`으로 남은 공통 파일을 선행 수신 가능함. 기존 파일 잠금·부분 재개·SHA256을 재사용하고 약2.4GiB RAM을 공유풀에 예약함. 같은 파일에 동시 쓰지 않으며 개인 CRAM은 기존 큐가 계속 수신함. [적용 명령·확인 범위](docs/클라우드_실행.md#실행-중인-azure-vm의-공통-vcf-선행-수신)를 참조함.

2026-12-07 공통 `.tbi` 13개의 배포 검증 기준을 공식 파일 기준으로 교정함. 기존 수신분을 삭제하지 않으며, 오류 후 보류된 다운로드는 `--retry-failed-downloads`로 공식 재개 요청을 등록함. [업데이트·재개 명령](docs/클라우드_실행.md#공통-tbi-검증-오류-복구)을 사용함.

**개인 원본 수신도16범위로 전환:** 각 Azure VM에서 최신 코드로 `bash scripts/boost_azure_downloads.sh`를 실행함. 기존 `.part`에서 이어받으며, 현재 수신worker만 공식 큐에서 재개함. 계산 중/원본 검증 중인 샘플은 유지함. NAS에서8대 일괄 적용은 `bash scripts/boost_azure_all.sh`를 사용함. [실행 명령·확인 방법](docs/클라우드_실행.md#개인-원본-수신16범위-전환)을 참조함.

**로그 조회:** Azure1~8번에서 `watch -n 5 'tail -v -n 8 /mnt/mfm/data/state/*/samples/*.run.log 2>/dev/null'`로 샘플 이름 없이 전체 전처리 로그를 확인함. [다운로드·현재 단계·NAS8대 조회 명령](docs/클라우드_실행.md#전체-vm-로그-조회)을 참조함.

## Docker 실행

Docker 엔진이 설치된 VM에서 실행함.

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

`--target`은 `azure_poc`, `azure_main`, `aws_main`, `server` 중 선택함. 선택한 대상 전체를 내장 큐로 처리함.

결과는 `$MFM_DOCKER_ROOT/data/output`, 실행 상태는 `$MFM_DOCKER_ROOT/data/state`에 저장함. 필요한 입력은 자동 수집하며 최종QC 뒤 중간파일·소유 원본을 정리함.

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
