# 몬드리안 trial10 NAS3 자동 수신 시작

korea-1에서 tools/mondrian_trial10/start_nas_receiver.sh를 한 번 실행한다. 이 스크립트는 기존 NAS 공유 수신 도구의 다중 설정·병렬·rsync_copy_v1 지원 여부를 확인하고, 전용 폴더에 같은 두 파일만 복제해 nohup으로 시작한다. 다른 버전의 기존 파일은 덮어쓰지 않는다.

- 대상: ubuntu@188.241.6.18:22의 workers/control 두 trial10 실행 설정
- 수신 도구 원본: /NFS_DATA3/mfm_data/_transfer_lists/261126_autopull의 pull_completed.py와 nas_verification.py
- 전용 운영 폴더: /NFS_DATA3/mfm_data/_transfer_lists/mondrian_261218
- 목적지: /NFS_DATA3/mfm_data/_mondrian_trial10/final_pileup
- 최대 배치·동시 수신: 각각10. 완료된 샘플 수와 source별 배치 구성에 따라 실제 동시수가 달라진다. 현재9명/1명 설정은 순차 조회한다.
- 새 완료본이 없으면60초 뒤 재조회한다. watch에서는 완료본이 최대 배치 수보다 적어도 받을 수 있다.
- 복사 성공·목록/크기 확인·영수증 저장 뒤 몬드리안의 소유 완료 payload만 회수한다. 추가 본문 전수 SHA 재검사는 하지 않으며, 기존 원본 무결성·최종 QC·trace·공통 자료 보존은 유지한다.
- 기존 korea-7 연구실 수신기와 Korea-1→207 공통 VCF 복사는 변경하지 않는다.

실제 NAS 마운트와 쓰기, SSH 키·BatchMode 접속,207의Python/설정/rsync를 선행 확인한다. 시작 잠금과 기존 프로세스·목적지 잠금으로 중복 기동을 막는다. 백그라운드 자식은 시작 잠금 FD를 상속하지 않으며 실제 수신기의 목적지 잠금을 사용한다.

시작 후 pull.log와 receiver.pid를 확인한다. 명령이 시작됐어도 접속 오류나 준비 대기일 수 있으므로 로그에서 실제 복사·완료 영수증을 구분한다. 터미널을 닫아도 nohup 수신기는 계속 실행한다. 실패를 무시해 다시 여러 개 기동하지 않는다.

수신이 끊겼다면 같은 목적지/도구/설정으로 재개한다. 기존 .incoming, .rsync-partial, _transfer_records를 삭제하거나 초기화하지 않는다. 목적지 경로를 바꾸면 이전 이관 기록을 자동으로 같은 결과로 취급하지 않는다.

검증: 시작기 실제 셸 시험3건(최대10·반복 기동, 목적지 잠금, 구버전 도구 차단)과 기존 다중 수신기 시험8건 통과. 실제 NAS3에서의 기동·전송속도는 사용자 로그로 확인한다.
