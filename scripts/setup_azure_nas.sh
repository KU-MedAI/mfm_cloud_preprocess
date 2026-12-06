#!/usr/bin/env bash
# NAS3에서 전용 키·서버 목록을 준비하고 기존 비밀번호로 공개키만 등록함.
set -euo pipefail
umask 077
CODE_ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
NAS_DIR=/NFS_DATA3/mfm_data/_transfer_lists/261207_azure
NAS_KEY="$HOME/.ssh/mfm_azure_nas"
[[ $# -le 1 ]] || { echo '사용법: bash scripts/setup_azure_nas.sh [4번VM공인IP]' >&2; exit 2; }
[[ -d /NFS_DATA3/mfm_data/preprocessed_data ]] || {
  echo '[오류] NAS3가 마운트된 수신 서버에서 실행하세요.' >&2; exit 1;
}
for tool in python3 ssh ssh-keygen ssh-copy-id rsync tee; do
  command -v "$tool" >/dev/null || { echo "[오류] NAS3에 $tool 설치가 필요합니다." >&2; exit 1; }
done
mkdir -p "$NAS_DIR" "$HOME/.ssh"
chmod 700 "$HOME/.ssh"
if [[ ! -e "$NAS_KEY" && ! -e "$NAS_KEY.pub" ]]; then
  ssh-keygen -t ed25519 -f "$NAS_KEY" -N '' -C mfm-nas3-azure
fi
[[ -f "$NAS_KEY" && -f "$NAS_KEY.pub" ]] || {
  echo '[오류] 기존 개인키/공개키 중 하나가 없습니다. 기존 키를 덮어쓰지 않습니다.' >&2; exit 1;
}
chmod 600 "$NAS_KEY"
MFM_VM4_IP=${1:-}
if [[ ! -e "$NAS_DIR/sources.tsv" && -z "$MFM_VM4_IP" ]]; then
  read -r -p '4번 VM 공인 IP (모르면 Enter, 4번만 조회 보류): ' MFM_VM4_IP
fi
python3 - "$CODE_ROOT" "$NAS_DIR" "$NAS_KEY" "$MFM_VM4_IP" <<'PY'
import csv, ipaddress, shlex, sys
from pathlib import Path
code, directory, key = map(Path, sys.argv[1:4])
ip4 = sys.argv[4]
table = directory/'sources.tsv'
if ip4:
    ipaddress.IPv4Address(ip4)
if not table.exists():
    with (code/'examples/azure_nas/sources.tsv').open() as stream:
        rows = list(csv.DictReader(stream, delimiter='\t'))
    if ip4:
        next(row for row in rows if row['node']=='node_04')['host'] = ip4
    with table.open('x') as stream:
        writer = csv.DictWriter(stream, fieldnames=['node','host','user','port'], delimiter='\t')
        writer.writeheader(); writer.writerows(rows)
elif ip4:
    raise SystemExit('기존 sources.tsv를 보존함. IP는 해당 파일에서 직접 수정한 후 재실행하세요.')
sys.path.insert(0, str(code/'tools'))
from pull_azure_completed import load_sources
rows = load_sources(table)
wrapper = directory/'NAS_azure_pull.sh'
if not wrapper.exists():
    command = ['python3', str(code/'tools/pull_azure_completed.py'), '--sources', str(table),
               '--identity', str(key), '--poll-interval', '60']
    with wrapper.open('x') as stream:
        stream.write('#!/usr/bin/env bash\nset -euo pipefail\n')
        stream.write('exec > >(tee -a '+shlex.quote(str(directory/'pull.log'))+') 2>&1\n')
        stream.write('exec '+shlex.join(command)+' "$@"\n')
    wrapper.chmod(0o700)
with table.open() as stream:
    print(stream.read(), end='')
PY
# SSH 명령이 입력 목록을 소비하지 않도록 별도 FD를 사용함.
while IFS=$'\t' read -r node host user port <&3; do
  printf '\n[%s] %s@%s에 공개키 등록. 요청 시 기존 VM 비밀번호를 입력하세요.\n' "$node" "$user" "$host"
  ssh-copy-id -i "$NAS_KEY.pub" -p "$port" "$user@$host"
  ACTUAL_HOST=$(ssh -i "$NAS_KEY" -p "$port" -o IdentitiesOnly=yes -o BatchMode=yes "$user@$host" 'hostname -s')
  EXPECTED_HOST="mfm-wgsonly$((10#${node#node_}))"
  [[ "$ACTUAL_HOST" == "$EXPECTED_HOST" ]] || {
    echo "[오류] $node의 실제 호스트가 다릅니다: $ACTUAL_HOST" >&2; exit 1;
  }
  ssh -t -i "$NAS_KEY" -p "$port" -o IdentitiesOnly=yes -o BatchMode=yes "$user@$host" \
    'if ! command -v rsync >/dev/null; then sudo apt-get update && sudo apt-get install -y rsync; fi'
done 3< <(python3 - "$NAS_DIR/sources.tsv" <<'PY'
import csv, sys
with open(sys.argv[1]) as stream:
    for row in csv.DictReader(stream, delimiter='\t'):
        if row['host']:
            print('\t'.join(row[key] for key in ['node','host','user','port']))
PY
)
bash "$NAS_DIR/NAS_azure_pull.sh" --check
printf '\n준비 완료. NAS3에서 다음 명령으로 자동 수신을 시작하세요.\n'
printf 'tmux new-session -s mfm_azure_pull "bash %s/NAS_azure_pull.sh"\n' "$NAS_DIR"
