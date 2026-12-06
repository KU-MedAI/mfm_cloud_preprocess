# Azure VM 8대 → NAS3 자동 수신

- 실행 위치: `/NFS_DATA3`가 마운트된 NAS 수신 서버임. Azure VM 안에서 실행하는 명령이 아님.
- 동작: 각 VM의 새 완료본을 순차 조회함. **최종 QC와 중간 정리까지 성공한 한 명부터 수신**함. 10명을 기다리지 않음.
- 검증: 기존 `nas_transfer.py`와 `pull_completed.py`의 파일 목록·크기·전파일 SHA256 검증과 서버 확인 영수증을 재사용함. 부분 전송은 같은 명령으로 재개 가능함.
- 수신 중에는 다른 VM 조회가 순서를 기다림. 새 완료본이 없는 순회 뒤 60초 대기함. 8대 동시 전송이나 고정 60초 이내 수신 완료를 의미하지 않음.
- NAS 수신은 전처리와 별도로 실행됨. source 결과·raw·VM은 자동 삭제/중지하지 않음. 전처리 파이프라인의 중간 정리 정책은 그대로임.

## 1. NAS3에서 코드 받기

```bash
mkdir -p /NFS_DATA3/mfm_data/_transfer_lists/261207_azure
git clone --depth 1 --branch jungjin/azure-three-nodes-261207 \
  https://github.com/KU-MedAI/mfm_cloud_preprocess.git \
  /NFS_DATA3/mfm_data/_transfer_lists/261207_azure/code
```

이미 같은 폴더에 받은 경우 clone 대신 해당 `code` 폴더에서 `git pull --ff-only origin jungjin/azure-three-nodes-261207`을 실행함. NAS3는 Python3 표준 라이브러리·OpenSSH·rsync·tmux를 사용하며 전처리 Conda 환경을 설치하지 않음.

## 2. 최초 한 번, 비밀번호로 공개키 등록

```bash
bash /NFS_DATA3/mfm_data/_transfer_lists/261207_azure/code/scripts/setup_azure_nas.sh
```

- **전용 개인키는 NAS3의 `$HOME/.ssh/mfm_azure_nas`에만 생성됨.** `.pub` 공개키만 Azure VM에 등록함. 기존 VM 비밀번호나 개인키 내용을 코드/설정에 저장하지 않음.
- 4번 VM의 공인 IP를 질문함. 모르면 Enter로 4번만 보류하고 나머지 7대부터 구성 가능함.
- 각 Azure VM 접속 시 호스트 지문을 확인하고 기존 비밀번호를 입력함. 등록 이후 자동 수신은 키 인증으로 진행함.
- `Source of key(s)`·`attempting to log in`은 연결/키 확인 단계임. **실제 `azureuser@주소's password:` 요청이 나타난 뒤에만 비밀번호를 입력함.** 정상 입력은 글자가 화면에 표시되지 않음. 연결 전에 입력한 문자열은 그대로 표시될 수 있음. `Connection timed out`은 인증 전 연결 실패이며 비밀번호 입력으로 해결되지 않음.
- 각 SSH 연결/초기 handshake 제한은10초이며 연결 시도는총1회, 인증 후 무응답은15초 간격으로2회 확인함. 비밀번호 입력 자체에는 강제 종료 시간을 두지 않음. 접속 실패·호스트 불일치·rsync 준비 실패 노드는 보류 표시하고 다음 서버로 진행함. 마지막 보류 목록을 확인함.
- 실제 호스트가 `mfm-wgsonly1`~`mfm-wgsonly8`인지 대조함. VM에 rsync가 없으면 해당 VM에만 apt로 설치함.
- 서버 목록은 `261207_azure/sources.tsv`에 최초 생성하며 재실행 시 덮어쓰지 않음. IP가 바뀌거나 4번 IP가 확인되면 이 NAS 복사본을 수정함. 수정 뒤 수신기를 재시작함.
- 2026-12-07 사용자 포털 확인값: 1번 `72.155.72.111`, 2번 `40.82.144.69`, 3번 `40.82.144.127`임. 4번은 `4.190.162.16`을 입력함. 5~8번은 동봉 목록과 같음. 9번은 사용자 지시로 배정·수신 대상에서 제외함.

원본 코드는 `/home/azureuser/mfm_azure`, jj_mfm Python은 `/mnt/mfm/conda/envs/jj_mfm/bin/python`을 기본으로 사용함. 별도 기존 Conda를 재사용한 VM은 생성된 `NAS_azure_pull.sh`의 명령에 `--source-python 실제절대경로`를 추가함. 전처리 실행 중이라는 이유만으로 Conda를 재설치하지 않음.

접속 검사만 다시 실행 가능함. 아직 전처리 상태가 생성되지 않았다면 대기를 표시하며, 자동 수신 시작 후 재조회함.

```bash
bash /NFS_DATA3/mfm_data/_transfer_lists/261207_azure/NAS_azure_pull.sh --check
```

구형 setup이 특정 노드의 `Source of key(s)` 화면에서 멈추면 해당 NAS 설정 창만 Ctrl+C로 중단하고 `code` 폴더의 Git을 최신화한 뒤 setup을 다시 실행함. 이미 등록한 키·서버 목록은 재사용하며 Azure 전처리는 중단하지 않음. 실패 노드의 포털 공인IP가 목록과 같은지와 NAS에서의 SSH22 접근성을 확인함.

기존 NAS 목록에 2번 `4.230.8.106`, 3번 `72.155.72.105`가 남아 있으면 NAS에서 다음 명령으로 백업 후 두 주소만 교정함. Git 최신화만으로 사용자가 만든 `sources.tsv`를 덮어쓰지 않으므로 이 수정이 별도로 필요함.

```bash
(
set -e
MFM_NAS=/NFS_DATA3/mfm_data/_transfer_lists/261207_azure
cp -p "$MFM_NAS/sources.tsv" "$MFM_NAS/sources.tsv.backup_$(date +%Y%m%d_%H%M%S_%N)"
sed -i -e 's/4\.230\.8\.106/40.82.144.69/g' \
       -e 's/72\.155\.72\.105/40.82.144.127/g' "$MFM_NAS/sources.tsv"
bash "$MFM_NAS/code/scripts/setup_azure_nas.sh"
)
```

## 3. 자동 수신 시작·화면 확인

```bash
tmux new-session -s mfm_azure_pull \
  'bash /NFS_DATA3/mfm_data/_transfer_lists/261207_azure/NAS_azure_pull.sh'
```

로그가 tmux 화면과 `261207_azure/pull.log`에 함께 표시됨. `Ctrl+b`를 누른 뒤 `d`로 화면만 분리함. SSH 연결이 끊겨도 tmux 안의 수신은 유지됨. 같은 세션이 있으면 새로 만들지 않고 다시 연결함.

```bash
tmux attach -t mfm_azure_pull
tail -n 50 -F /NFS_DATA3/mfm_data/_transfer_lists/261207_azure/pull.log
```

Ctrl+C로 수신을 중단해도 원본·부분 파일·영수증을 보존함. 같은 실행 명령으로 미완료 전송을 이어받음. checksum/기존 내용 충돌은 자동 덮어쓰기하지 않고 중단함. SSH/rsync 실패는 다른 VM을 계속 조회하며 다음 순회에서 재시도함.

## 4. 기존 B200 자동 수신과 함께 사용

구형 `pull_completed.py --watch`는 대기 중에도 NAS 전체 잠금을 유지함. 이 경우 Azure 수신 로그가 `다른 송신원의 NAS 수신 중`을 표시하며 기다림. **잠금 파일을 삭제하거나 수신 도구를 중복 실행하지 않음.** 기존 수신기에 협력 잠금 옵션을 적용하면 기존 B200 수신과 Azure 수신이 한 명씩 번갈아 실행 가능함.

1. NAS3에서 기존 `tmux attach -t mfm_nas_pull` 화면을 열고 Ctrl+C로 수신만 중단함. 부분 전송은 보존됨. 전처리는 중단하지 않음.
2. 별도 NAS3 터미널에서 구형 수신 코드 한 파일을 백업한 뒤 교체함. 기존 송신원 주소·키·설정과 `--remove-source` 정책은 해당 wrapper 그대로 유지함.

```bash
MFM_OLD_PULL=/NFS_DATA3/mfm_data/_transfer_lists/261126_autopull
MFM_NEW_CODE=/NFS_DATA3/mfm_data/_transfer_lists/261207_azure/code
cp -p "$MFM_OLD_PULL/pull_completed.py" \
  "$MFM_OLD_PULL/pull_completed.py.before_azure_$(date +%Y%m%d_%H%M%S)"
cp "$MFM_NEW_CODE/tools/pull_completed.py" "$MFM_OLD_PULL/pull_completed.py"
```

3. 기존 `mfm_nas_pull` tmux 화면에서 다음 명령으로 B200 수신을 재개함. 파일 잠금은 실제 복사·검증·서버 확인 동안만 보유함. Azure 수신은 별도 `mfm_azure_pull` 세션에서 실행함.

```bash
bash /NFS_DATA3/mfm_data/_transfer_lists/261126_autopull/NAS_auto_pull.sh --cooperative-lock
```

기존 수신기를 사용하지 않는 경우 이 전환 절차는 필요 없음. 두 수신기의 저장 루트와 전파일 검증 계약은 동일함.

## 5. 결과·이관 기록

```text
/NFS_DATA3/mfm_data/
├── preprocessed_data/final_pileup/
│   ├── short_read_pileup/wgs_only/1KGP_ILLUMINA/<sample>/
│   ├── short_read_pileup/pair/<project>/<sample>/
│   ├── long_read_pileup/{wgs_only,pair}/<project>/<sample>/
│   ├── .incoming/<batch>/<sample>/       # 수신·검증 중 자료
│   └── _transfer_records/<batch>/       # 전파일 목록·검증 영수증
└── _transfer_lists/261207_azure/
    ├── code/
    ├── sources.tsv
    ├── NAS_azure_pull.sh
    └── pull.log
```

확인 영수증이 있는 샘플은 다음 조회에서 제외함. 최종 폴더만 있고 확인이 끊긴 경우 재검증 후 확인만 재개함. 기존 최종 폴더의 내용이 다르면 덮어쓰지 않음. `.incoming` 폴더는 완료본으로 취급하지 않음. 이관 영수증에는 확인용 토큰이 있으므로 NAS 기록 폴더는 임의 공개하지 않음.

Azure VM 상태는 `/mnt/mfm/data/state/*/effective_config.json` 중 node/run_id/출력 루트가 일치하는 하나만 사용함. 기본 `/mnt/mfm/job.json`을 완료 상태 파일로 잘못 사용하지 않음. 상태가 없으면 설치/준비가 끝날 때까지 조회를 계속함. VM 임시 디스크의 데이터는 외부 수신·검증 완료 전 VM을 중지/할당 해제하면 유실될 수 있음.
