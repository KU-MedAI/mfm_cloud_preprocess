#!/usr/bin/env bash
# 명시된 초기화 옵션에서만 새 빈 Azure 임시 디스크를 묶음. 기존 데이터는 재초기화하지 않음.
set -euo pipefail
CODE_ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
TARGET=/mnt/mfm
if [[ $# -gt 1 || ( $# -eq 1 && $1 != --initialize-empty ) ]]; then
  echo '사용법: bash scripts/setup_azure_scratch.sh [--initialize-empty]' >&2
  exit 2
fi
if mountpoint -q "$TARGET"; then
  findmnt --target "$TARGET"
  df -hT "$TARGET"
  exit 0
fi
if [[ $# -eq 0 ]]; then
  exec python3 "$CODE_ROOT/tools/azure_scratch.py"
fi
die() { echo "[중단] $*" >&2; exit 1; }
[[ $EUID -eq 0 && ${SUDO_UID:-0} -gt 0 ]] || die '일반 사용자 터미널에서 sudo bash로 실행하세요.'
exec 9>/run/lock/mfm-azure-scratch.lock
flock -n 9 || die '디스크 준비가 이미 실행 중입니다.'
mountpoint -q "$TARGET" && { df -hT "$TARGET"; exit 0; }
[[ ! -L "$TARGET" ]] || die '마운트 경로가 심볼릭 링크입니다.'
if [[ -e "$TARGET" ]]; then
  [[ -d "$TARGET" ]] || die '마운트 경로가 디렉토리가 아닙니다.'
  [[ -z "$(find "$TARGET" -mindepth 1 -maxdepth 1 -print -quit)" ]] || die '마운트 경로에 기존 파일이 있습니다.'
fi
PLAN=$(python3 "$CODE_ROOT/tools/azure_scratch.py")
printf '%s\n' "$PLAN"
mapfile -t DISKS < <(python3 -c 'import json,sys; print("\n".join(json.load(sys.stdin)["devices"]))' <<< "$PLAN")
[[ ${#DISKS[@]} -gt 0 ]] || die '초기화할 디스크가 없습니다.'
for disk in "${DISKS[@]}"; do
  [[ -b "$disk" ]] || die "블록 장치가 아닙니다: $disk"
  signatures=$(wipefs -n --noheadings --output TYPE "$disk")
  [[ -z "$signatures" ]] || die "기존 서명이 있습니다: $disk"
done
if [[ ${#DISKS[@]} -gt 1 && ( -e /dev/md0 || -L /dev/md0 ) ]]; then
  die '기존 /dev/md0이 있어 새 배열을 만들지 않습니다.'
fi
if ! command -v parted >/dev/null || { [[ ${#DISKS[@]} -gt 1 ]] && ! command -v mdadm >/dev/null; }; then
  apt-get update
  DEBIAN_FRONTEND=noninteractive apt-get install -y parted mdadm
fi
ARRAY=${DISKS[0]}
if [[ ${#DISKS[@]} -gt 1 ]]; then
  ARRAY=/dev/md0
  mdadm --create "$ARRAY" --metadata=1.2 --level=0 --raid-devices="${#DISKS[@]}" --run "${DISKS[@]}"
fi
parted --script "$ARRAY" mklabel gpt mkpart primary ext4 1MiB 100%
partprobe "$ARRAY"
udevadm settle
[[ -b "${ARRAY}p1" ]] || die '새 파티션 장치가 아직 없습니다. 상태를 확인하세요.'
mkfs.ext4 -m 0 -L mfm_work "${ARRAY}p1"
mkdir -p "$TARGET"
mount -o noatime "${ARRAY}p1" "$TARGET"
chown "$SUDO_UID:$SUDO_GID" "$TARGET"
df -hT "$TARGET"
