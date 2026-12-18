# 207에서 직접 시작하는 trial10 개인 입력 선행수신

공통 PREPARE를 기다리는 동안 10명의 개인 입력을 각각 고정된 몬드리안 VM의 로컬 디스크로 직접 받는다. 입력은 원래 bundle의 공개 URL·크기·제공된 checksum을 그대로 사용한다. Korea 서버가 개인 입력을 대신 받지 않는다. 현재 NAS3→207 공통 panel 복사는 기존 공통 캐시를 재사용하는 이번 한 번의 준비 작업으로 유지한다.

## 설치와 실행

207의 기존 /data/mfm/code/mfm_cloud_preprocess에서 이 도구가 포함된 GitHub 검증 커밋을 fetch한다. git archive로 tools/mondrian_trial10만 별도 임시 폴더에 추출하고 install.sh를 실행한다. 실행 중인 checkout에 git pull/checkout하지 않는다. 설치 후 실체는 /data/mfm/control/trial10_261218/prefetch10/tools에 남는다.

설치기는 자체 SHA256을 확인하며 기존의 다른 파일을 덮어쓰지 않는다. 제출 영수증이 있으면 현재 큐를 보여주고 종료한다. 새 제출은 기존 DAG11/12와 PREPARE가 실행 중이며 개인 작업이 아직 제출되지 않은 경우에만 진행한다. 준비가 먼저 끝났거나 계산이 시작됐다면 보류하고 현재 배정을 확인한다.

## 고정 배정과 데이터 위치

| VM | 샘플 | 유형 |
|---|---|---|
| 207 | NA12336 | Short |
| 214 | HG01150 | Long HPRC_R2 |
| 223 | HG03452 | Long HGSVC3 |
| 224 | HG03007 | Short |
| 225 | NA10865 | Short |
| 226 | NA20908 | Short |
| 227 | NA19068 | Short |
| 228 | HG02380 | Short |
| 229 | NA18606 | Short |
| 230 | NA19729 | Short |

공통 파일은 /data의 기존 캐시, 개인 입력과 계산 중간은 /home/ubuntu/mfm_local의 기존 local_paths 작업소에 둔다. 개인 VCF 등도 원래 shared 표시에 따라 분리한다. 선행수신과 본처리의 로컬 소유권/입력 경로가 같아 다운로드를 재사용한다. 생성 인덱스는 본처리에 맡긴다. 원본·부분파일·중간·공통 파일은 이 도구가 삭제하지 않는다.

기존 sample submit을 pin_*에 백업하고 requirements에 Machine만 추가한다. 기존 전체 노드 CPU 요청, 원래 config/selection SHA, 공통 수신과 본처리 DAG를 보존한다. 본처리 DAG를 새로 제출하지 않는다.

## 자원과 상태 확인

선행수신 10task는 VM당2CPU/4096MiB/로컬800GiB를 요청한다. HTTP범위4개의 메모리 예상은 약1.13GB이며 내부 CPU/RAM 사전예약은 꺼져 있다. 동적 슬롯에 원래 노드의 TotalSlotCpus를 강제하지 않고 Machine으로만 고정한다. 본처리는 기존 Short24CPU·Long26CPU와 RAM 보호 설정을 유지하고 공통 준비 및 같은 VM의 선행수신이 끝나면 시작한다.

운영 폴더의 assignment.json은 배정, submission.json은 선행수신 제출 영수증, logs/<샘플>.<cluster>.<proc>.out/.err는 진행·오류다. 각 원래 배치 state/condor/prefetch/<샘플>.json에도 파일별 결과가 남는다. 실패 task는 Hold로 남겨 확인하며 자동 무한재시도하지 않는다. 제출 결과 불명확/중복/배정 변화는 보류한다.

```bash
condor_q -nobatch -af ClusterId ProcId MFMPrefetchSample DAGNodeName JobStatus RemoteHost
```

상태1은 대기,2는 실행,5는 Hold다. 총 대역폭은 실제 로그로 확인해야 하며10대 동시수신이10배 속도를 보장하지 않는다. 본처리가 먼저 시작한 샘플은 추가 수신 없이 종료한다.

## 검증

기능시험15건: 고정 배정/원래 바인딩 유지/백업, 큐 변동·중복·불명확 제출 차단, 정식 worker의 같은 로컬 입력 재사용, 잘못된 VM/소유권/디스크 부족 차단, 원래 인덱스 생성 정책, 실패 부분파일 보존, 중복 worker 차단, 실제 Condor ad와 고정 submit 진입 검사다. 설치기는 별도로 checksum/파일 보존/중복 제출을 검사한다. 실제 몬드리안 전송과 계산 완주는 별도 사용자 터미널에서 확인한다.
