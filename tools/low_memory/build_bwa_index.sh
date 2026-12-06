#!/usr/bin/env bash
# BWA2.3의 인덱스 생성 메모리만 변경한다. 기존 정렬 실행 파일은 교체하지 않는다.
set -euo pipefail
MFM_PATCH_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
MFM_SOURCE=${1:?사용법: build_bwa_index.sh BWA2.3소스폴더 출력폴더 CPU수}
MFM_BUILD_OUT=${2:?출력폴더가 필요함}
MFM_BUILD_JOBS=${3:?예약한 CPU수가 필요함}
[[ "$MFM_BUILD_JOBS" =~ ^[1-9][0-9]*$ ]] || exit 2
[[ $(git -C "$MFM_SOURCE" rev-parse HEAD) == 7aa5ff6c3330490e5629ab9b7327683d2dce02d6 ]] || {
  echo 'BWA2.3 소스 커밋 불일치' >&2; exit 2;
}
if git -C "$MFM_SOURCE" apply --check "$MFM_PATCH_DIR/bwa_mem2_23.patch"; then
  git -C "$MFM_SOURCE" apply "$MFM_PATCH_DIR/bwa_mem2_23.patch"
else
  git -C "$MFM_SOURCE" apply --reverse --check "$MFM_PATCH_DIR/bwa_mem2_23.patch"
fi
mkdir -p "$MFM_BUILD_OUT"
[[ ! -e "$MFM_BUILD_OUT/bwa-mem2-lowmem" ]] || { echo '기존 출력 보존: 새 출력폴더를 지정하세요' >&2; exit 2; }
make -C "$MFM_SOURCE" -j"$MFM_BUILD_JOBS" CXX=g++ arch=avx2 EXE=bwa-mem2-lowmem all
cp -p "$MFM_SOURCE/bwa-mem2-lowmem" "$MFM_BUILD_OUT/bwa-mem2-lowmem"
cp -p "$MFM_SOURCE/LICENSE" "$MFM_BUILD_OUT/LICENSE.bwa-mem2"
cp -p "$MFM_SOURCE/ext/safestringlib/LICENSE&COPYING.txt" "$MFM_BUILD_OUT/LICENSE.safestringlib"
