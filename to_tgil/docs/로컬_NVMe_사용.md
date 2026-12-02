# 로컬 NVMe 임시 작업 사용

- 목적: 준비 BAM·FASTQ·개인 index·sort/collate 임시파일의 Lustre 왕복을 줄임. 생물학적 계산·필터·최종 저장 정책은 유지함.
- 적용 진입점: `run_pipeline.sh run/resume`의 공식 sample worker임. 실행 중인 worker는 그대로 두고 다음 신규 worker부터 적용함.
- 원본 입력과 최종 Zarr·QC·메타데이터·보존 로그는 기존 저장소에 유지함. 생성된 HAP FASTA·haplotag BAM·개인 HAP CRAM·RNA BAM 등 샘플 결과 경로도 이동하지 않음.

## 실행 설정

`--config`로 전달하는 JSON의 기존 `pipeline_env`에 다음 값을 추가함. 서버에 실제로 마운트된 로컬 디스크 아래, 현재 사용자가 소유한 전용 폴더를 지정함.

```json
{
  "pipeline_env": {
    "MFM_SCRATCH_ROOT": "/local_nvme/mfm",
    "MFM_SCRATCH_MIN_FREE_BYTES": "500000000000"
  }
}
```

- `pipeline_env`의 나머지 기존 설정은 유지함. root를 지정하지 않으면 기존 작업 경로를 사용함.
- tmpfs·RAM disk·Lustre·NFS는 scratch로 허용하지 않음. Docker는 호스트 로컬 디스크를 컨테이너의 `/local_nvme` 등에 bind mount한 뒤 그 내부 경로를 지정해야 함.
- 현재 연구실 서버의 운영 root: `/NHNHOME/mfm_scratch`임. `/NHNHOME/korea`는 별도 Lustre 마운트이므로 로컬 NVMe가 아님.
- 실행 중인 로컬 큐는 CPU pool의 `policy.json`에 별도 `local_scratch` 항목을 지정할 수 있음. CPU·RAM 정책과 분리되며 새 worker만 읽음. Slurm worker에는 이 로컬 운영 정책을 전달하지 않음.

```json
{
  "local_scratch": {
    "root": "/NHNHOME/mfm_scratch",
    "min_free_bytes": 500000000000
  }
}
```

## 이동되는 작업과 유지되는 경로

| 구분 | 실제 저장 위치 |
|---|---|
| 신규 샘플의 기존 `output/_work/<run>/<group>/<project>/<sample>` | NVMe의 샘플별 `work`에 연결함. 호출부의 논리 경로는 유지함. |
| 준비 BAM·RNA FASTQ·STAR index·RNA 작업 JSON/로그·Picard work | 위 `_work` 아래에서 생성되는 자료를 NVMe에 저장함. |
| WGS 개인 재정렬용 routing/collated BAM·개인 BWA index·sort 임시파일 | 기존 `MFM_STAGE11_SCRATCH_ROOT` 기능으로 해당 샘플의 NVMe `stage11`에 저장함. |
| readset 모드의 compact/독립 trace 임시파일 | 기존 `MFM_STAGE12_SCRATCH_ROOT` 기능으로 NVMe `stage12`에 저장함. pileup의 최종 tensor 저장 위치는 유지함. |
| Python 임시 버퍼·ASE 임시파일 | 해당 worker 자식의 `TMPDIR`을 NVMe의 샘플별 `tmp`로 지정함. |
| 개인 VCF 공용 준비·HAP FASTA·haplotag/개인 HAP CRAM·RNA BAM·최종 Zarr | 기존 경로를 유지함. 모든 중간파일을 NVMe로 옮기는 방식은 아님. |

## 공간 예약

- 동시 샘플의 예상 피크를 저장소 잠금 안에서 합산함. 실제 디스크 여유에서 이미 차지한 용량과 아직 필요한 예약량을 중복 차감하지 않음.
- 보수적인 초기 피크: `WGS × 16(CRAM) 또는 × 4(BAM/FASTQ) + RNA × 8 + 96GiB`임. 압축 입력의 팽창, 임시 복사본, 두 HAP의 index 여유를 포함한 운영 추정이며 실측 최대치가 아님.
- DNA sequence-only이면 WGS read 항을 제외하고 RNA 보류이면 RNA 항을 제외함. 입력 크기를 알 수 없으면 기존 경로를 사용함.
- 예상 잔여 예약량을 뺀 뒤에도 기본 500GB가 남을 때만 신규 NVMe 작업을 허용함. 부족하면 CPU를 잡고 대기하지 않고 기존 Lustre 작업 경로로 실행함.
- 실패한 작업은 실제 디스크 점유량으로 남음. 죽은 worker의 미래 예약은 합산하지 않지만 실제 파일은 지우지 않음.
- 디스크 hard quota는 아님. 이례적으로 많은 임시파일이 생기면 예상 피크를 보정해야 함. 기존 CPU16/동시4/전체68·RAM1.65TB/예약1.485TB를 변경하지 않음.

## 보존·재개·정리

- 이미 `_work`나 개인 결과가 있는 샘플은 기존 경로에서 재개함. 실행 중 파일을 이동하거나 덮어쓰지 않음.
- 샘플/출력 경로 지문·호스트·UID·PID 시작 시각·소유 토큰을 기록하고 샘플별 파일 잠금을 유지함. 기록 위치는 최종 샘플의 `metadata/local_scratch.json`임.
- 실패/중단 또는 cleanup 비활성 실행은 NVMe 자료와 작업 연결을 보존함. 같은 호스트의 공식 worker로 재개하면 소유권을 다시 확인함.
- 노드 교체 등으로 로컬 자료가 사라지면 다른 자료로 조용히 바꾸지 않고 복구 필요 오류를 냄. 로컬 디스크는 영구 체크포인트가 아님.
- 원래 full QC·독립 source trace·삭제 직전 검사에 통과한 cleanup에서만 외부 NVMe 자료 삭제를 허용함. work 로그는 기존 `logs/work`로 복사함.
- cleanup 도중 실패해도 로컬 owner 표식은 마지막까지 남김. 최종 정리 후 연결과 임시파일을 제거하고 상태를 `cleaned`로 기록함. 실패 시 `retained`, 기존 경로 사용 시 `fallback`으로 기록함.

## 관련 코드와 검사

- `handoff/local_scratch.py`: 경로 연결·공간 예약·소유권·재개·정리 허용 경계를 구현함.
- `handoff/cli.py`: 신규 공식 worker의 실행 환경에만 연결함.
- `handoff/cleanup.py`: 기존 QC 이후 증명된 샘플 scratch만 정리함.
- `tests/test_local_scratch.py`: 동시 예약, 실패/재개, 외부 경로 거부, QC 실패 보존, 정리, 실제 BAM 내용 동일성을 검사함.
- 전체 샘플의 단축 시간은 후속 운영 완료 로그에서 확인해야 함. 이번 변경만으로 특정 가속률을 확정하지 않음.
