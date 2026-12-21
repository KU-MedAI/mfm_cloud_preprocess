# AWS 700명·B200 557명 실행

2026-12-21 사용자가 정한 분담표를 실행 선택 기준으로 사용한다.
원래 AWS 대상 1,257명은 아래처럼 나누며 기관 구분(MedAI/TGIL)은 보존한다.

| 실행 대상 | 인원 | 구성 |
|---|---:|---|
| `--target aws_main` | 700명 | Short564명·Long136명 |
| `--target b200` | 557명 | Short557명 |
| 합계 | 1,257명 | 교집합·누락 0명 |

분담 원장은 [`aws_b200_allocation.csv`](../manifests/클라우드_분담/aws_b200_allocation.csv)다.
사용자 `전체_분담표.csv`를 그대로 포함했다. `처리환경=AWS`는 `aws_main`,
`처리환경=현재서버`는 `b200`으로 연결한다.
원래 [`aws_main.tsv`](../manifests/클라우드_분담/aws_main.tsv)는 전체 1,257명의 원본 계약으로 보존한다.
실제 실행 인원은 TSV 행 수 대신 `dry-run`의 `selected`로 확인한다.
기존 Azure 대상과 `server`470명 대상은 각자의 기존 선택을 유지한다.

## AWS에서 선택 확인 후 실행

설치된 `jj_mfm` 환경을 활성화하고 저장소 루트에서 실행한다.
기존 실행 코드의 `--target aws_main`도 자동으로 700명만 선택한다.

```bash
conda activate jj_mfm
bash run_pipeline.sh dry-run --target aws_main

# 위 결과가 selected=700인지 확인한 뒤 실행
bash run_pipeline.sh run --target aws_main
```

기본 AWS 설정은 `manifests/클라우드_분담/설정/aws_main_pileup.json`이다.
16CPU/샘플·동시1명으로 내장 큐를 사용한다. 결과·상태는 `runtime/aws700` 아래에 둔다.
실제 EC2의 작업 디스크·RAM·입력 위치를 지정한 설정은 `--config 설정.json`으로 전달한다.
`--config`를 바꾸어도 샘플 분담 제한은 동일하다.

한 VM에서 일부만 처리하려면 `--sample ID`를 반복한다. 다른 VM에도 배포할 때는
서로 다른 샘플 목록을 전달해야 한다. 이 선택 기능이 여러 VM의 작업 배분까지 자동으로 수행하는 것은 아니다.

```bash
bash run_pipeline.sh dry-run --target aws_main --sample HG01094
bash run_pipeline.sh run --target aws_main --sample HG01094
```

## B200에서 나머지 557명 실행

```bash
conda activate jj_mfm
bash run_pipeline.sh dry-run --target b200

# selected=557인지 확인한 뒤 실행
bash run_pipeline.sh run --target b200
```

`b200_pileup.json`은 기존 CPU 파이프라인을 사용하며 샘플당16CPU·동시최대4명,
공용68CPU·RAM1.65TB 상한과 실제 할당에 맞춰 실행한다. 자원 예약은 기존 정책대로 비활성화한다.
여기서 `b200`은 처리 서버의 구분이며 GPU 전처리 활성화 옵션은 아니다.
입력·결과·상태는 `runtime/b200` 아래에 저장한다.
기존 `server`470명 실행과의 CPU 풀 경로는 기존 `runtime/server/shared_cpu_pool`을 공유한다.
현재 실행 중인 큐를 재시작하지 않고 다음 신규 실행부터 이 대상을 사용한다.

## 원본·검증·재개

- 분담 CSV는 샘플 선택에 사용한다. 원본 경로와 검증된 S3 우선 수신 주소는 기존 master와 다운로드 주소표를 사용한다. 원래 FASTQ 형식도 유지한다.
- CSV의 중복·누락·미상 환경·원본 식별정보 불일치와 다른 환경의 `--sample` 지정은 수신·처리 전에 거부한다.
- 실행 설정 `execution_allocation`에 분담표 SHA256과 인원수를 저장한다. 상태 배치 키도 분담 버전을 포함한다.
- 같은 명령을 다시 실행하면 기존 내장 큐의 완료 확인·재개 방식을 사용한다. 내부 worker에는 저장된 `effective_config.json`과 `selected_samples.tsv`를 함께 전달한다.
- 분담표가 바뀌면 저장된 실행과 버전이 다른 worker는 중단한다. 이전 1,257명 AWS 실행의 상태를 새 700명 실행으로 재사용하지 않고 새 상태 경로에서 확인한다. 기존 데이터·장부는 보존한다.
- 두 신규 기본 설정은 최종QC 후 개인 소유 원본·중간파일을 정리하고 최종 결과·공통 자산을 보존한다. 기존 설정을 명시한 실행은 해당 설정의 정리 정책을 따른다.

`dry-run`은 인프라 생성·데이터 수신·전처리를 수행하지 않는다.
분담표의 700명은 실행 대상이며 예산 상한 보장이나 비용 자동중단 설정을 뜻하지 않는다.
