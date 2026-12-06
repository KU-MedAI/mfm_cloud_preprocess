#!/usr/bin/env bash
# 대화형 비밀번호 입력은 유지하고 각 SSH 연결·무응답 대기만 제한함.
register_azure_nas_node() {
  local node=$1 host=$2 user=$3 port=$4 key=$5 actual expected
  local connection=(-o ConnectTimeout=10 -o ConnectionAttempts=1
    -o ServerAliveInterval=15 -o ServerAliveCountMax=2 -o IdentitiesOnly=yes)
  printf '\n[%s] %s@%s에 공개키 등록. password: 표시 후 기존 비밀번호를 입력하세요.\n' "$node" "$user" "$host"
  if ! ssh-copy-id "${connection[@]}" -i "$key.pub" -p "$port" "$user@$host"; then
    echo "[보류] $node 공개키 등록 실패. IP·SSH22 연결을 확인하세요." >&2
    return 1
  fi
  if ! actual=$(ssh "${connection[@]}" -i "$key" -p "$port" -o BatchMode=yes "$user@$host" 'hostname -s'); then
    echo "[보류] $node 키 인증 확인 실패." >&2
    return 1
  fi
  expected="mfm-wgsonly$((10#${node#node_}))"
  if [[ "$actual" != "$expected" ]]; then
    echo "[보류] $node의 실제 호스트가 다릅니다: $actual (예상 $expected)" >&2
    return 1
  fi
  if ! ssh -t "${connection[@]}" -i "$key" -p "$port" -o BatchMode=yes "$user@$host" \
    'if ! command -v rsync >/dev/null; then sudo apt-get update && sudo apt-get install -y rsync; fi'; then
    echo "[보류] $node rsync 준비 실패." >&2
    return 1
  fi
  echo "[확인] $node 공개키·호스트·rsync 준비 완료."
}
